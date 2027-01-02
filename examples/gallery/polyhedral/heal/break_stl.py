"""Break a good binary STL: cut a hole, turn triangles round, double some.

    python3 break_stl.py good.stl broken.stl
"""

import struct
import sys

data = open(sys.argv[1], "rb").read()
count = struct.unpack("<I", data[80:84])[0]
facets = [data[84 + 50 * k : 134 + 50 * k] for k in range(count)]
corners = [struct.unpack("<12f", f[:48])[3:] for f in facets]


def centre(c):
    return [sum(c[i::3]) / 3 for i in range(3)]


middle = centre(corners[count // 2])
size = max(max(c) for c in corners) - min(min(c) for c in corners)
near = [sum((a - b) ** 2 for a, b in zip(centre(c), middle)) ** 0.5 < 0.04 * size for c in corners]
kept = [f for f, n in zip(facets, near) if not n]
turned = [f[:12] + f[24:36] + f[12:24] + f[36:] if k % 40 == 0 else f for k, f in enumerate(kept)]
out = turned + kept[:25]
open(sys.argv[2], "wb").write(data[:80] + struct.pack("<I", len(out)) + b"".join(out))
print(f"{sum(near)} triangles taken out, {len(turned[::40])} turned round, 25 doubled")
