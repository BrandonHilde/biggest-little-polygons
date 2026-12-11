"""Store a polynomial's integer coefficients in a compact binary file, split into parts under GitHub's 100 MB limit,
and read them back.

  python coeffs_bin.py pack   area18.txt area18.bin [part_MB]   -> area18.bin.part1, area18.bin.part2, ...
  python coeffs_bin.py unpack area18.bin area18.txt             -> rebuilds the text file (one coefficient per line,
                                                                   constant term first) from the parts
Format of the joined parts: b"POLYCOEF2\\n", the number of coefficients (8 bytes, big-endian), then for each
coefficient c (constant term first), written as c = (-1)^s * 2^e * m with m odd (or c = 0: e = 0, m = 0):
one sign byte s, e (4 bytes, big-endian), the length L of m (4 bytes, big-endian) and m (L bytes, big-endian).
Storing the power of 2 separately saves about 15%: the coefficients carry up to 2^47546. The SHA-256 of the text file is printed by both commands.
"""
import hashlib
import sys
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)
MAGIC = b"POLYCOEF2\n"


def text_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def pack(txt, out, part_mb=95):
    coeffs = [int(line) for line in open(txt) if line.strip()]
    data = bytearray(MAGIC + len(coeffs).to_bytes(8, "big"))
    for c in coeffs:
        a = abs(c)
        e = (a & -a).bit_length() - 1 if a else 0
        m = (a >> e).to_bytes(((a >> e).bit_length() + 7) // 8, "big")
        data += bytes([c < 0]) + e.to_bytes(4, "big") + len(m).to_bytes(4, "big") + m
    size = part_mb * 10 ** 6
    parts = [data[i:i + size] for i in range(0, len(data), size)]
    for k, p in enumerate(parts, 1):
        Path(f"{out}.part{k}").write_bytes(p)
    print(f"{len(coeffs)} coefficients, {len(data) / 1e6:.1f} MB in {len(parts)} parts; text SHA-256 {text_sha256(txt)}")


def unpack(stem, txt):
    parts = sorted(Path(stem).parent.glob(Path(stem).name + ".part*"), key=lambda p: int(p.name.rsplit("part", 1)[1]))
    data = b"".join(p.read_bytes() for p in parts)
    assert data.startswith(MAGIC), "not a POLYCOEF2 file"
    pos = len(MAGIC)
    n = int.from_bytes(data[pos:pos + 8], "big"); pos += 8
    with open(txt, "w") as f:
        for _ in range(n):
            neg = data[pos]; e = int.from_bytes(data[pos + 1:pos + 5], "big"); L = int.from_bytes(data[pos + 5:pos + 9], "big")
            pos += 9
            c = int.from_bytes(data[pos:pos + L], "big") << e; pos += L
            f.write(f"{-c if neg else c}\n")
    assert pos == len(data), "trailing bytes"
    print(f"{n} coefficients from {len(parts)} parts; text SHA-256 {text_sha256(txt)}")


if __name__ == "__main__":
    if sys.argv[1] == "pack":
        pack(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 95)
    else:
        unpack(sys.argv[2], sys.argv[3])
