"""Regenerate table.txt for main.py (not run during grading).

For each group of five tiles in the two partitions, this builds the
additive pattern-database table by 0-1 BFS over abstract states
(positions of the five group tiles plus the blank, other tiles
indistinguishable; sliding a group tile costs 1, sliding a filler
tile costs 0), then stores, in lexicographic rank order of
(tile positions..., blank), the correction over the group's
Manhattan distance divided by two.  The correction is always a
nonnegative even number, so the halved value fits in a byte.

Sections A0..A2 and B0..B2 hold those correction tables, each
LZMA-compressed and base64-encoded as text wrapped at 2048
characters a line.  The rank helpers main.py indexes them with are
rebuilt arithmetically at start-up, so they are not stored.

Usage: python3 build_tables.py [output-path]
"""

import base64
import itertools
import lzma
import sys
import time
from collections import deque

NEIGH = []
for cell in range(16):
    r, c = divmod(cell, 4)
    ns = []
    if r > 0:
        ns.append(cell - 4)
    if r < 3:
        ns.append(cell + 4)
    if c > 0:
        ns.append(cell - 1)
    if c < 3:
        ns.append(cell + 1)
    NEIGH.append(tuple(ns))

GROUPS = {
    "A": ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)),
    "B": ((1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15)),
}


def build_group_table(tiles):
    """Exact abstract distances, indexed by packed nibble code.

    Code layout: tile i position in bits 4*i, blank in bits 20..23.
    Only codes with six distinct nibbles are reachable; the rest keep
    the sentinel 255 and are never stored.
    """
    dist = bytearray(b"\xff") * (1 << 24)
    homes = [tile - 1 for tile in tiles]
    base = 0
    for i, home in enumerate(homes):
        base |= home << (4 * i)
    queue = deque()
    for blank in range(16):
        if blank in homes:
            continue
        code = base | (blank << 20)
        dist[code] = 0
        queue.append(code)
    while queue:
        code = queue.popleft()
        d = dist[code]
        blank = code >> 20
        positions = (code & 15, (code >> 4) & 15, (code >> 8) & 15,
                     (code >> 12) & 15, (code >> 16) & 15)
        cleared = code & 0x0FFFFF
        for nb in NEIGH[blank]:
            if nb in positions:
                slot = positions.index(nb)
                new = ((cleared & ~(15 << (4 * slot)))
                       | (blank << (4 * slot)) | (nb << 20))
                if d + 1 < dist[new]:
                    dist[new] = d + 1
                    queue.append(new)
            else:
                new = cleared | (nb << 20)
                if d < dist[new]:
                    dist[new] = d
                    queue.appendleft(new)
    return dist


def correction_bytes(tiles, dist):
    """(abstract distance - group Manhattan) / 2 in rank order."""
    homes = [tile - 1 for tile in tiles]
    manh = [[abs(p // 4 - h // 4) + abs(p % 4 - h % 4)
             for p in range(16)] for h in homes]
    out = bytearray()
    append = out.append
    for perm in itertools.permutations(range(16), 6):
        code = (perm[0] | perm[1] << 4 | perm[2] << 8 | perm[3] << 12
                | perm[4] << 16 | perm[5] << 20)
        group_manh = (manh[0][perm[0]] + manh[1][perm[1]]
                      + manh[2][perm[2]] + manh[3][perm[3]]
                      + manh[4][perm[4]])
        correction = dist[code] - group_manh
        assert correction >= 0 and correction % 2 == 0
        append(correction // 2)
    return bytes(out)


def section(name, raw):
    encoded = base64.b64encode(
        lzma.compress(raw, preset=9 | lzma.PRESET_EXTREME)).decode("ascii")
    lines = [f"[{name}]"]
    lines.extend(encoded[i:i + 2048]
                 for i in range(0, len(encoded), 2048))
    return "\n".join(lines) + "\n"


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "table.txt"
    parts = []
    for partition in ("A", "B"):
        for gi, tiles in enumerate(GROUPS[partition]):
            start = time.time()
            dist = build_group_table(tiles)
            corr = correction_bytes(tiles, dist)
            name = f"{partition}{gi}"
            parts.append(section(name, corr))
            print(name, tiles, "max correction", max(corr),
                  f"{time.time() - start:.1f}s", flush=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("".join(parts))
    print("wrote", out_path)


if __name__ == "__main__":
    main()
