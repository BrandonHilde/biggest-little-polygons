"""Write the best area to many decimal places.   Usage:  python digits.py n 1000"""
import sys
import mpmath as mp
import optimum

n, k = int(sys.argv[1]), int(sys.argv[2])
A, _, _ = optimum.solve(n, k + 20)
mp.mp.dps = k + 20
s = mp.nstr(A, k + 15, strip_zeros=False)
text = s[: 2 + k]                                   # "0." and k digits, truncated
open(f"area{n}_digits.txt", "w").write(text + "\n")
print(n, text[:62] + "…")
