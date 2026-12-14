# verifica_T3.g  --  Checks of T_3(S) = (S \ {m}) U {F_3} with GAP + numericalsgps
# Usage:  gap -q verifica_T3.g      (change GMAX below for another maximum genus)
# Requires the package numericalsgps (LoadPackage("numericalsgps")).
#
# For every numerical semigroup S of genus 3 <= g <= GMAX it checks
#  - Theorem 4.3 (equivalent form): T_3(S) is a numerical semigroup
#    iff 2F_3 in S\{m} and F-F_3 not in S\{m};
#  - Corollary 5.4: if m <= g-2 and T_3(S) is a numerical semigroup, every
#    iterate is a numerical semigroup and the chain ends at the semigroup
#    with gaps {1,...,g-2} U {F_2, F}.
# It stops with an error if a counterexample is found.
LoadPackage("numericalsgps");

# A finite set L of positive integers is the set of gaps of a numerical
# semigroup if and only if: x in L and 0<a<x with a not in L  =>  x-a in L.
IsGapSet := function(L)
  local x, a;
  for x in L do
    for a in [1..x-1] do
      if not a in L and not (x-a) in L then return false; fi;
    od;
  od;
  return true;
end;

# Gaps of T_k(S) (which need not be a numerical semigroup)
GapsTk := function(S, k)
  local G, m;
  G := Reversed(GapsOfNumericalSemigroup(S));        # F_1 > F_2 > ...
  m := MultiplicityOfNumericalSemigroup(S);
  return Set(Concatenation(Difference(G, [G[k]]), [m]));
end;

# Theorem 4.3: T_3(S) is a semigroup <=> 2F_3 in S\{m} and F-F_3 not in S\{m}
TheoremCondition := function(S)
  local G, m;
  G := Reversed(GapsOfNumericalSemigroup(S));
  m := MultiplicityOfNumericalSemigroup(S);
  return (2*G[3] in S and 2*G[3] <> m) and not (G[1]-G[3] in S and G[1]-G[3] <> m);
end;

# Corollary 5.4: if m <= g-2 and T_3(S) is a semigroup, the whole chain works
# and ends at the semigroup with gaps {1..g-2} U {F_2, F}.
CheckChain := function(S)
  local g, G, F, F2, H, mm;
  g := GenusOfNumericalSemigroup(S);
  G := Reversed(GapsOfNumericalSemigroup(S)); F := G[1]; F2 := G[2];
  H := Set(G);
  if MultiplicityOfNumericalSemigroup(S) > g-2 then return "outside"; fi;
  if not IsGapSet(GapsTk(S,3)) then return "fails"; fi;
  while true do
    mm := First([1..F+1], x -> not x in H);
    if mm > g-2 then break; fi;
    H := Reversed(H);
    H := Set(Concatenation(Difference(H, [H[3]]), [mm]));
    if not IsGapSet(H) then Error("chain broken: counterexample to Corollary 5.4"); fi;
  od;
  if H <> Set(Concatenation([1..g-2], [F2, F])) then Error("unexpected end point"); fi;
  return "complete";
end;

GMAX := 16;
for g in [3..GMAX] do
  L := NumericalSemigroupsWithGenus(g);
  ok := 0; complete := 0;
  for S in L do
    t := IsGapSet(GapsTk(S,3));
    if t <> TheoremCondition(S) then Error("counterexample to Theorem 4.3"); fi;
    if t then ok := ok + 1; fi;
    if CheckChain(S) = "complete" then complete := complete + 1; fi;
  od;
  Print("g=", g, "  n_g=", Length(L), "  T3 semigroup: ", ok,
        "  (m<=g-2 and complete chain: ", complete, ")\n");
od;
QUIT;
