#!/bin/sh
# Rebuild every file in data/ from the C programs and compare it with the
# stored copy. Run from the repository root:  sh tools/reproduce_data.sh
# Takes about one minute. Needs a C compiler (cc) and python3.
set -e
OUT=${OUT:-/tmp/tercer_gap_check}
mkdir -p "$OUT"
for p in arboles_T3 revision2_check revision_final_check; do
  cc -O2 -o "$OUT/$p" "c/$p.c"
done
: > "$OUT/arboles_T3_g5-32.txt"
for g in $(seq 5 32); do
  "$OUT/arboles_T3" "$g" >> "$OUT/arboles_T3_g5-32.txt"
  echo >> "$OUT/arboles_T3_g5-32.txt"
done
python3 tools/trees_to_json.py "$OUT/arboles_T3_g5-32.txt" > "$OUT/profundidades_T3.json"
"$OUT/revision2_check" 32 22 > "$OUT/revision2_check_g1-32.txt"
"$OUT/revision_final_check" 27 > "$OUT/revision_final_check_g1-27.txt"
for f in arboles_T3_g5-32.txt profundidades_T3.json revision2_check_g1-32.txt revision_final_check_g1-27.txt; do
  if cmp -s "$OUT/$f" "data/$f"; then echo "OK        data/$f"; else echo "DIFFERENT data/$f"; fi
done
