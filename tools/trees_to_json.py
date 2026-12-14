"""Build profundidades_T3.json from the output of arboles_T3 (one block per genus).

Usage: python3 tools/trees_to_json.py data/arboles_T3_g5-32.txt > data/profundidades_T3.json

Keys (each a dict indexed by the genus g as a string):
  N : n_g, number of numerical semigroups of genus g
  R : number of semigroups with m >= g-1 (roots of the T3-forest, Prop. 6.1)
  E : E_g, number of semigroups with m <= g-2 for which T3(S) is not a
      numerical semigroup
  T : list t_{g,r}, r = 0..g: number of semigroups of depth r (Sec. 6)
"""
import json, re, sys
out = {"T": {}, "E": {}, "R": {}, "N": {}}
g = None
for line in open(sys.argv[1]):
    m = re.match(r"g=(\d+) n_g=(\d+)\s+m>=g-1:(\d+)\s+fail\(m<=g-2\):(\d+)", line)
    if m:
        g, n, r, e = m.groups()
        out["N"][g], out["R"][g], out["E"][g] = int(n), int(r), int(e)
    elif line.startswith("depth:"):
        out["T"][g] = [int(x) for x in line.split()[1:]]
json.dump(out, sys.stdout)
