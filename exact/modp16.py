"""Run msolve's elimination of the original system (system.py) for n = 16 over a prime field and save
the eliminant in the area, for comparison with the reconstructed polynomial.  usage: python modp16.py prime"""
import ast, subprocess, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from system import build
prime = int(sys.argv[1])
vs, eqs, F = build(7)
with open(f"m16_{prime}.ms", "w") as f:
    f.write(",".join(str(v) for v in vs) + f"\n{prime}\n" + ",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
subprocess.run(["msolve", "-f", f"m16_{prime}.ms", "-o", f"m16_{prime}.out", "-t", "4"], check=True, stderr=subprocess.DEVNULL)
d = ast.literal_eval(open(f"m16_{prime}.out").read().strip().rstrip(":"))
par = d[1] if isinstance(d[1], list) and len(d) == 2 else d
assert par[4][-1] == 1 and not any(par[4][:-1]), "the area was not the eliminated variable"
deg, w = par[5][1][0]
open(f"w16_{prime}.txt", "w").write("\n".join(map(str, w)) + "\n")
print(prime, "degree", deg)
