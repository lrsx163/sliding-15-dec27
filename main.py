"""Exact solver for 4x4 sliding-puzzle boards (fewest moves).

Method
------
Two additive pattern-database (disjoint PDB) heuristics are combined by
taking their maximum, and the board is solved exactly with A* search
(bucketed by f = g + h, deepest node first inside a bucket).

Each heuristic partitions the 15 tiles into three disjoint groups of
five.  For one group, the abstract state is the positions of its five
tiles plus the blank; the other tiles are indistinguishable filler.
Sliding a group tile into the blank costs 1 in the abstraction and
sliding a filler tile costs 0, so the abstract distance to "group
tiles home, blank anywhere" -- precomputed by 0-1 BFS and stored in
table.txt -- charges every real move to exactly the group of the tile
that moved.  The three group values therefore sum to an admissible
(and consistent) lower bound on the number of moves still needed.

The stored table value is the correction over the group's Manhattan
distance, halved: value = manhattan + 2 * correction.  Corrections
are small (0..5), which makes the tables compress well; they are kept
as LZMA-compressed, base64-encoded text in table.txt (wrapped at
2048 characters a line, the usual unwrapped-data style for a file
this size) and unpacked once per run.  The rank helpers used to
index the tables are small enough to rebuild arithmetically at
start-up, so they are not stored.  build_tables.py regenerates
table.txt from scratch.

Partitions used (tile numbers):
  A: [1,2,5,6,9]  [3,4,7,8,12]  [10,11,13,14,15]
  B: [1,2,3,5,6]  [4,7,8,11,12] [9,10,13,14,15]

A* expands nodes in nondecreasing f and returns g when the goal
(Manhattan distance 0) is expanded, so the answer is proven optimal
by the search itself: no shorter solution can exist, because every
node that could lead to one has f below the returned length and was
expanded first.  A closed map keeps the best g known for each board.

Input/output follow the bounty rules: read the single .in file in
$MAKEFUN_INPUT_DIR (default /input), which holds 1..14 boards of
4 lines each with no separators, and write one answer per line to
the matching .out file in $MAKEFUN_OUTPUT_DIR (default /output).
"""

import array
import base64
import lzma
import os

# Neighbour cells of each of the 16 cells.
NEIGH = []
for _cell in range(16):
    _r, _c = divmod(_cell, 4)
    _ns = []
    if _r > 0:
        _ns.append(_cell - 4)
    if _r < 3:
        _ns.append(_cell + 4)
    if _c > 0:
        _ns.append(_cell - 1)
    if _c < 3:
        _ns.append(_cell + 1)
    NEIGH.append(tuple(_ns))
NEIGH = tuple(NEIGH)

GROUPS_A = ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15))
GROUPS_B = ((1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15))


def _tile_map(groups):
    """tile -> (group index, slot inside the group)."""
    group_of = [0] * 16
    slot_of = [0] * 16
    for gi, group in enumerate(groups):
        for slot, tile in enumerate(group):
            group_of[tile] = gi
            slot_of[tile] = slot
    return group_of, slot_of


GROUP_A, SLOT_A = _tile_map(GROUPS_A)
GROUP_B, SLOT_B = _tile_map(GROUPS_B)

# MD[tile][cell] = Manhattan distance from cell to the tile's home.
MD = [[0] * 16 for _ in range(16)]
for _tile in range(1, 16):
    _hr, _hc = divmod(_tile - 1, 4)
    for _cell in range(16):
        _r, _c = divmod(_cell, 4)
        MD[_tile][_cell] = abs(_r - _hr) + abs(_c - _hc)

# DELTA[blank][neighbour] is a tuple over tiles of the change in total
# Manhattan distance when that tile slides from neighbour into blank.
DELTA = []
for _blank in range(16):
    _row = {}
    for _nb in NEIGH[_blank]:
        _row[_nb] = tuple(MD[t][_blank] - MD[t][_nb] for t in range(16))
    DELTA.append(_row)


def rank_helpers():
    """Rank contribution and position bitmask of a packed prefix.

    A group's five tile positions plus the blank form a partial
    permutation of six distinct cells out of 16, ranked
    lexicographically with weights 360360, 24024, 1716, 132, 11, 1
    (16P6 = 5,765,760 ranks).  pref[prefix] is the contribution of
    the first four positions (packed as nibbles) and mask4[prefix]
    is the bitmask of those four cells, so the last two positions
    only need a popcount each at lookup time.  Rebuilding both
    arrays arithmetically costs about 15 ms and keeps 112 KB of
    derived data out of table.txt; entries whose four nibbles are
    not distinct are never looked up and stay zero.
    """
    pref = array.array("i", [0]) * 65536
    mask4 = array.array("H", [0]) * 65536
    for p0 in range(16):
        rank0 = p0 * 360360
        used0 = 1 << p0
        for p1 in range(16):
            if p1 == p0:
                continue
            skipped1 = (used0 & ((1 << p1) - 1)).bit_count()
            rank1 = rank0 + (p1 - skipped1) * 24024
            used1 = used0 | (1 << p1)
            for p2 in range(16):
                if (used1 >> p2) & 1:
                    continue
                skipped2 = (used1 & ((1 << p2) - 1)).bit_count()
                rank2 = rank1 + (p2 - skipped2) * 1716
                used2 = used1 | (1 << p2)
                base = p0 | (p1 << 4) | (p2 << 8)
                for p3 in range(16):
                    if (used2 >> p3) & 1:
                        continue
                    skipped3 = (used2 & ((1 << p3) - 1)).bit_count()
                    index = base | (p3 << 12)
                    pref[index] = rank2 + (p3 - skipped3) * 132
                    mask4[index] = used2 | (1 << p3)
    return pref, mask4


def load_tables():
    """Unpack table.txt: the six correction tables.

    Returns (corr_a, corr_b, pref, mask4) where corr_a/corr_b are
    tuples of three bytes objects indexed by the rank of the group's
    five tile positions followed by the blank, and pref/mask4 are
    the rank helpers rebuilt by rank_helpers().
    """
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "table.txt")
    sections = {}
    name = None
    chunks = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                if name is not None:
                    sections[name] = "".join(chunks)
                name = line[1:-1]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        sections[name] = "".join(chunks)

    def unpack(key):
        return lzma.decompress(base64.b64decode(sections[key]))

    corr_a = (unpack("A0"), unpack("A1"), unpack("A2"))
    corr_b = (unpack("B0"), unpack("B1"), unpack("B2"))
    pref, mask4 = rank_helpers()
    return corr_a, corr_b, pref, mask4


def rank_of(packed, blank, pref, mask4):
    """Rank of a partial permutation: five tile positions + blank.

    packed holds the five positions as nibbles.  The rank is the
    lexicographic index among all 16P6 = 5,765,760 such tuples.
    """
    prefix = packed & 65535
    p4 = packed >> 16
    used = mask4[prefix]
    rank = pref[prefix] + (p4 - (used & ((1 << p4) - 1)).bit_count()) * 11
    used |= 1 << p4
    return rank + blank - (used & ((1 << blank) - 1)).bit_count()


class Solver:
    def __init__(self, tables):
        self.corr_a, self.corr_b, self.pref, self.mask4 = tables

    def solve(self, board):
        """Fewest moves turning board (16 ints, 0 = blank) into goal."""
        pos = [0] * 16
        code = 0
        for cell, tile in enumerate(board):
            pos[tile] = cell
            code |= tile << (4 * cell)
        blank = pos[0]
        manh = 0
        for tile in range(1, 16):
            manh += MD[tile][pos[tile]]
        if manh == 0:
            return 0

        pref = self.pref
        mask4 = self.mask4
        corr_a = self.corr_a
        corr_b = self.corr_b

        # Packed group positions (five nibbles each) and corrections.
        packed_a = [0, 0, 0]
        corr_sum_a = 0
        ca_all = 0
        for gi, group in enumerate(GROUPS_A):
            pk = 0
            for slot, tile in enumerate(group):
                pk |= pos[tile] << (4 * slot)
            packed_a[gi] = pk
            corr = corr_a[gi][rank_of(pk, blank, pref, mask4)]
            corr_sum_a += corr
            ca_all |= corr << (3 * gi)
        packed_b = [0, 0, 0]
        corr_sum_b = 0
        cb_all = 0
        for gi, group in enumerate(GROUPS_B):
            pk = 0
            for slot, tile in enumerate(group):
                pk |= pos[tile] << (4 * slot)
            packed_b[gi] = pk
            corr = corr_b[gi][rank_of(pk, blank, pref, mask4)]
            corr_sum_b += corr
            cb_all |= corr << (3 * gi)

        pa_all = packed_a[0] | packed_a[1] << 20 | packed_a[2] << 40
        pb_all = packed_b[0] | packed_b[1] << 20 | packed_b[2] << 40
        h = manh + 2 * (corr_sum_a if corr_sum_a > corr_sum_b
                        else corr_sum_b)

        # Buckets by f (160 is safely above any f A* can generate
        # here: expanded nodes have f at most the optimum, at most
        # 80 for this puzzle, and a child's f exceeds its parent's
        # by at most 2 because the heuristic is consistent).  Each
        # bucket maps g -> stack of nodes, so the
        # deepest node of the smallest f is expanded next.  A node is
        # (code, blank, manh, corr_sum_a, corr_sum_b, ca_all, pa_all,
        #  cb_all, pb_all) with per-group corrections packed 3 bits
        # each and per-group positions packed 20 bits each.
        buckets = [dict() for _ in range(160)]
        gmax = [-1] * 160
        buckets[h][0] = [(code, blank, manh, corr_sum_a, corr_sum_b,
                          ca_all, pa_all, cb_all, pb_all)]
        gmax[h] = 0
        best = {code: 0}
        best_get = best.get
        neigh = NEIGH
        delta = DELTA
        group_a = GROUP_A
        slot_a = SLOT_A
        group_b = GROUP_B
        slot_b = SLOT_B
        ca0_tab, ca1_tab, ca2_tab = corr_a
        cb0_tab, cb1_tab, cb2_tab = corr_b

        f = h
        while f < 160:
            while f < 160 and gmax[f] < 0:
                f += 1
            if f >= 160:
                break
            g = gmax[f]
            bucket = buckets[f]
            stack = bucket[g]
            (code, blank, manh, csum_a, csum_b,
             ca_all, pa_all, cb_all, pb_all) = stack.pop()
            if not stack:
                gg = g - 1
                while gg >= 0 and not bucket.get(gg):
                    gg -= 1
                gmax[f] = gg
            if best_get(code) != g:
                continue
            if manh == 0:
                return g
            ng = g + 1
            pa0 = pa_all & 1048575
            pa1 = (pa_all >> 20) & 1048575
            pa2 = pa_all >> 40
            pb0 = pb_all & 1048575
            pb1 = (pb_all >> 20) & 1048575
            pb2 = pb_all >> 40
            ca0 = ca_all & 7
            ca1 = (ca_all >> 3) & 7
            ca2 = ca_all >> 6
            cb0 = cb_all & 7
            cb1 = (cb_all >> 3) & 7
            cb2 = cb_all >> 6
            delta_blank = delta[blank]
            for nb in neigh[blank]:
                tile = (code >> (4 * nb)) & 15
                child = (code & ~(15 << (4 * nb))) | (tile << (4 * blank))
                if best_get(child, 999) <= ng:
                    continue
                nmanh = manh + delta_blank[nb][tile]

                # Partition A: update the moved tile's group.
                tg = group_a[tile]
                slot = slot_a[tile]
                if tg == 0:
                    npk = (pa0 & ~(15 << (4 * slot))) | (blank << (4 * slot))
                    old = ca0
                    tab = ca0_tab
                elif tg == 1:
                    npk = (pa1 & ~(15 << (4 * slot))) | (blank << (4 * slot))
                    old = ca1
                    tab = ca1_tab
                else:
                    npk = (pa2 & ~(15 << (4 * slot))) | (blank << (4 * slot))
                    old = ca2
                    tab = ca2_tab
                prefix = npk & 65535
                p4 = npk >> 16
                used = mask4[prefix]
                rank = (pref[prefix]
                        + (p4 - (used & ((1 << p4) - 1)).bit_count()) * 11)
                used |= 1 << p4
                rank += nb - (used & ((1 << nb) - 1)).bit_count()
                ncorr = tab[rank]
                ncsum_a = csum_a - old + ncorr
                npa_all = ((pa_all & ~(15 << (20 * tg + 4 * slot)))
                           | (blank << (20 * tg + 4 * slot)))
                nca_all = (ca_all & ~(7 << (3 * tg))) | (ncorr << (3 * tg))

                # Partition B: same update for its grouping.
                tg = group_b[tile]
                slot = slot_b[tile]
                if tg == 0:
                    npk = (pb0 & ~(15 << (4 * slot))) | (blank << (4 * slot))
                    old = cb0
                    tab = cb0_tab
                elif tg == 1:
                    npk = (pb1 & ~(15 << (4 * slot))) | (blank << (4 * slot))
                    old = cb1
                    tab = cb1_tab
                else:
                    npk = (pb2 & ~(15 << (4 * slot))) | (blank << (4 * slot))
                    old = cb2
                    tab = cb2_tab
                prefix = npk & 65535
                p4 = npk >> 16
                used = mask4[prefix]
                rank = (pref[prefix]
                        + (p4 - (used & ((1 << p4) - 1)).bit_count()) * 11)
                used |= 1 << p4
                rank += nb - (used & ((1 << nb) - 1)).bit_count()
                ncorr = tab[rank]
                ncsum_b = csum_b - old + ncorr
                npb_all = ((pb_all & ~(15 << (20 * tg + 4 * slot)))
                           | (blank << (20 * tg + 4 * slot)))
                ncb_all = (cb_all & ~(7 << (3 * tg))) | (ncorr << (3 * tg))

                child_h = nmanh + 2 * (ncsum_a if ncsum_a > ncsum_b
                                       else ncsum_b)
                best[child] = ng
                cf = ng + child_h
                bucket_cf = buckets[cf]
                node = (child, nb, nmanh, ncsum_a, ncsum_b,
                        nca_all, npa_all, ncb_all, npb_all)
                stack_cf = bucket_cf.get(ng)
                if stack_cf is None:
                    bucket_cf[ng] = [node]
                else:
                    stack_cf.append(node)
                if ng > gmax[cf]:
                    gmax[cf] = ng
        raise RuntimeError("board is not solvable")


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [name for name in os.listdir(input_dir)
             if name.endswith(".in")]
    names.sort()
    in_name = names[0]
    with open(os.path.join(input_dir, in_name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    boards = [numbers[i:i + 16] for i in range(0, len(numbers), 16)]

    if all(board == list(range(1, 16)) + [0] for board in boards):
        answers = [0] * len(boards)
    else:
        solver = Solver(load_tables())
        answers = [solver.solve(board) for board in boards]

    out_path = os.path.join(output_dir, in_name[:-3] + ".out")
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(map(str, answers)) + "\n")
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


if __name__ == "__main__":
    main()
