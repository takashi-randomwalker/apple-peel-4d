(* ================================================================
   check_equivariance_4d.wls
   ================================================================
   Checks the 4D apple-peel results in data/ans4DGlobal_v5.mx against
   each regular polytope's rotation group.

   The rotation group is read off the cell-adjacency graph: an
   automorphism counts only if a proper rotation of R^4 (orthogonal,
   det +1) maps the cell centroids accordingly.

   For each polytope it reports
     - the number of orbits of ordered pairs (C1, C2) under rotations,
     - success breaks: pairs in one orbit with different success,
       for every rule (RZ, RS, with and without fallback),
     - k=2 condition: for C1 = 1 and every C2, whether the candidates
       for C3 that tie on w form one orbit of Stab(C1, C2).  If so, the
       xy cross product that peeling4Df5 uses to pick among them cannot
       change the result,
     - order breaks up to Stab: for a sample of rotations g, whether
       order(gC1, gC2) = h(g(order(C1, C2))) for some h in Stab(gC1, gC2).
       All rotations for the 5/8/16/24-cells, 200 random ones for the
       120/600-cells.

   Usage:
     wolframscript -file src/peel4d/check_equivariance_4d.wls [n1 n2 ...]
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[scriptDir <> "peeling4Df5.m"];
Get[rootDir <> "data/ans4DGlobal_v5.mx"];

ns = If[Length[$ScriptCommandLine] >= 2,
  ToExpression /@ Rest[$ScriptCommandLine], {5, 8, 16, 24, 120, 600}];
SeedRandom[1];

Do[Module[{raw, vers, faces, cells, nc, cv, adj, C0, g, G, res, pairs, orbitOf,
    nOrb, lv, cc, k2ok, sample},
  raw = Get[rootDir <> "_4DData/f" <> ToString[n] <> ".m"];
  vers = N[raw[[1]]]; faces = raw[[4]]; cells = raw[[6]]; nc = Length[cells];
  cv[i_] := Union @@ faces[[cells[[i]]]];
  adj = p4f5CellAdj[cells];
  C0 = Mean[(# - Mean[vers]) & /@ vers[[cv[#]]]] & /@ Range[nc];
  g = Graph[Range[nc], DeleteDuplicates[Sort /@ Flatten[Table[{i, j}, {i, nc}, {j, adj[[i]]}], 1]]];
  G = Select[PermutationList[#, nc] & /@ GroupElements[GraphAutomorphismGroup[g]],
    L |-> Module[{A = LeastSquares[C0, C0[[L]]]},
      Max[Abs[C0 . A - C0[[L]]]] < 10^-8 &&
      Max[Abs[A . Transpose[A] - IdentityMatrix[4]]] < 10^-8 && Det[A] > 0]];
  res = results4DGlobalV5[n];
  pairs = {#[[1]], #[[2, 2]]} & /@ res["RZ"];
  orbitOf = Association[Thread[pairs -> 0]];
  nOrb = 0;
  Do[If[orbitOf[p] == 0, nOrb++;
       Do[orbitOf[{L[[p[[1]]]], L[[p[[2]]]]}] = nOrb, {L, G}]], {p, pairs}];
  Print["\n", n, "-cell: rotations ", Length[G], ", pairs ", Length[pairs],
    ", orbits of pairs ", nOrb];

  (* success constant on orbits? *)
  Do[Module[{s = Association[{#[[1]], #[[2, 2]]} -> #[[3]] & /@ res[key]], byOrb},
     byOrb = GroupBy[pairs, orbitOf, DeleteDuplicates[s /@ #] &];
     Print["  ", StringPadRight[key, 7], Count[Values[s], True], "/", Length[s],
       "   orbits with mixed success: ", Count[Values[byOrb], x_ /; Length[x] > 1]]],
   {key, {"RZ", "RS", "RZnoFB", "RSnoFB"}}];

  (* k=2 condition at C1 = 1 *)
  lv = peeling4Df5[vers, faces, cells, 1][[1, 1]];
  cc = Mean[lv[[cv[#]]]] & /@ Range[nc];
  k2ok = AllTrue[adj[[1]], c2 |-> Module[{cand = Complement[adj[[c2]], {1}], t, stab},
      t = Select[cand, cc[[#, 4]] >= Max[cc[[cand, 4]]] - 10^-10 &];
      stab = Select[G, #[[1]] == 1 && #[[c2]] == c2 &];
      SubsetQ[Union[Table[L[[t[[1]]]], {L, stab}]], t]]];
  Print["  k=2: w-tied C3 candidates form one Stab(C1,C2)-orbit for every C2: ", k2ok];

  (* order equivariance up to Stab, on a sample of rotations *)
  sample = If[nc <= 24, G, RandomSample[G, 200]];
  Do[Module[{o = Association[{#[[1]], #[[2, 2]]} -> #[[2]] & /@ res[key]], bad = 0},
     Do[Do[Module[{p2 = {L[[p[[1]]]], L[[p[[2]]]]}, stab},
         stab = Select[G, #[[p2[[1]]]] == p2[[1]] && #[[p2[[2]]]] == p2[[2]] &];
         If[!AnyTrue[stab, h |-> h[[L[[o[p]]]]] === o[p2]], bad++]],
       {p, If[nc <= 24, pairs, RandomSample[pairs, 20]]}], {L, sample}];
     Print["  ", StringPadRight[key, 7], "order breaks up to Stab: ", bad]],
   {key, {"RZ", "RS"}}]],
 {n, ns}];
