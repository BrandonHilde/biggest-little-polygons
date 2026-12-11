"""Isolate the real roots of the stored polynomial with msolve (fast for large degrees).

Usage:  python real_roots_msolve.py n
"""
import re, subprocess, sys, time
if hasattr(sys, "set_int_max_str_digits"): sys.set_int_max_str_digits(0)   # coefficients of up to 8,048 digits (16 sides); older Pythons have no limit
from fractions import Fraction

n = int(sys.argv[1])
c = [int(x) for x in open(f"area{n}.txt").read().split()]
terms = [f"{v}*A^{k}" if k else str(v) for k, v in enumerate(c) if v]
open(f"uni_{n}.ms", "w").write("A\n0\n" + "+".join(terms).replace("+-", "-") + "\n")
t = time.time()
subprocess.run(["msolve", "-f", f"uni_{n}.ms", "-o", f"uni_{n}.out", "-t", "4", "-p", "128"], check=True)
text = open(f"uni_{n}.out").read()


def frac(s):
    s = s.strip()
    if "/" in s:
        a, b = s.split("/")
        return Fraction(int(a), 2 ** int(b.strip()[2:]))
    return Fraction(int(s))


boxes = [(frac(a), frac(b)) for a, b in re.findall(r"\[\[([^\[\]]+),([^\[\]]+)\]\]", text)]
mids = sorted(float((a + b) / 2) for a, b in boxes)
print(f"n = {n}: {len(mids)} real roots [{time.time() - t:.1f} s]")
print("  between 0.5 and 1:", [f"{x:.12f}" for x in mids if 0.5 < x < 1])
print("  largest:", max(mids), " smallest:", min(mids))
