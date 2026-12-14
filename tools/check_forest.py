"""Checks Remark 6.5 on data/profundidades_T3.json.

Usage: python3 tools/check_forest.py data/profundidades_T3.json

  (1) decomposition: n_g = (roots) + E_g + sum_r t_{g,r} for every g;
  (2) t_{g,r} <= t_{g+1,r} for all r, and E_g <= E_{g+1}, for 5 <= g < 32.
"""
import json, sys
d = json.load(open(sys.argv[1]))
gs = sorted(int(g) for g in d["N"])
bad = 0
for g in gs:
    k = str(g)
    if d["N"][k] != d["R"][k] + d["E"][k] + sum(d["T"][k]):
        bad += 1; print("decomposition fails at g =", g)
for g in gs[:-1]:
    a, b = str(g), str(g + 1)
    for r, t in enumerate(d["T"][a]):
        if t > d["T"][b][r]:
            bad += 1; print("t_{g,r} > t_{g+1,r} at g =", g, "r =", r)
    if d["E"][a] > d["E"][b]:
        bad += 1; print("E_g > E_{g+1} at g =", g)
print("genus %d..%d: %s" % (gs[0], gs[-1], "all checks passed" if bad == 0 else "%d failures" % bad))
