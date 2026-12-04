"""Write the local critical-point equations as a Julia file for HomotopyContinuation.jl.
usage: python count_hc_gen.py h out.jl"""
import sys
from count_local import build
h, out = int(sys.argv[1]), sys.argv[2]
vs, eqs = build(h)
with open(out, "w") as f:
    f.write("@var " + " ".join(map(str, vs)) + "\n")
    f.write("F = System([\n  " + ",\n  ".join(str(e).replace("**", "^") for e in eqs) + "\n]; variables = [" + ", ".join(map(str, vs)) + "])\n")
