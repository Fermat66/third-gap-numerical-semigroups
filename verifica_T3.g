# verifica_T3.g  --  Comprobaciones de T_3(S) = (S \ {m}) U {F_3} con GAP + numericalsgps
# Uso:  gap -q verifica_T3.g      (cambia GMAX al final si quieres otro género máximo)
# Requiere el paquete numericalsgps (LoadPackage("numericalsgps")).
LoadPackage("numericalsgps");

# Un conjunto finito L de enteros positivos es el conjunto de huecos de un
# semigrupo numérico si y solo si: x en L y 0<a<x con a fuera de L  =>  x-a en L.
EsConjuntoDeHuecos := function(L)
  local x, a;
  for x in L do
    for a in [1..x-1] do
      if not a in L and not (x-a) in L then return false; fi;
    od;
  od;
  return true;
end;

# Huecos de T_k(S) (puede no ser semigrupo)
HuecosTk := function(S, k)
  local G, m;
  G := Reversed(GapsOfNumericalSemigroup(S));        # F_1 > F_2 > ...
  m := MultiplicityOfNumericalSemigroup(S);
  return Set(Concatenation(Difference(G, [G[k]]), [m]));
end;

# Teorema 4.3: T_3(S) semigrupo <=> 2F_3 en S\{m} y F-F_3 no en S\{m}
CondicionTeorema := function(S)
  local G, m;
  G := Reversed(GapsOfNumericalSemigroup(S));
  m := MultiplicityOfNumericalSemigroup(S);
  return (2*G[3] in S and 2*G[3] <> m) and not (G[1]-G[3] in S and G[1]-G[3] <> m);
end;

# Corolario 5.4: si m <= g-2 y T_3(S) es semigrupo, toda la cadena funciona
# y termina en el semigrupo de huecos {1..g-2} U {F_2, F}.
CompruebaCadena := function(S)
  local g, G, F, F2, H, mm;
  g := GenusOfNumericalSemigroup(S);
  G := Reversed(GapsOfNumericalSemigroup(S)); F := G[1]; F2 := G[2];
  H := Set(G);
  if MultiplicityOfNumericalSemigroup(S) > g-2 then return "fuera"; fi;
  if not EsConjuntoDeHuecos(HuecosTk(S,3)) then return "falla"; fi;
  while true do
    mm := First([1..F+1], x -> not x in H);
    if mm > g-2 then break; fi;
    H := Reversed(H);
    H := Set(Concatenation(Difference(H, [H[3]]), [mm]));
    if not EsConjuntoDeHuecos(H) then Error("cadena rota: contraejemplo"); fi;
  od;
  if H <> Set(Concatenation([1..g-2], [F2, F])) then Error("punto final distinto"); fi;
  return "completa";
end;

GMAX := 16;
for g in [3..GMAX] do
  L := NumericalSemigroupsWithGenus(g);
  ok := 0; completas := 0;
  for S in L do
    t := EsConjuntoDeHuecos(HuecosTk(S,3));
    if t <> CondicionTeorema(S) then Error("contraejemplo al Teorema 4.3"); fi;
    if t then ok := ok + 1; fi;
    if CompruebaCadena(S) = "completa" then completas := completas + 1; fi;
  od;
  Print("g=", g, "  n_g=", Length(L), "  T3 semigrupo: ", ok,
        "  (m<=g-2 y cadena completa: ", completas, ")\n");
od;
QUIT;
