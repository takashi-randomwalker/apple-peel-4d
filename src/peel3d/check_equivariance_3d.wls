(* ================================================================
   check_equivariance_3d.wls
   ================================================================
   Checks the equivariance of an apple-peel rule on the 5 Platonic and
   13 Archimedean solids, directly against each solid's rotation group.

   For every rotation g (as a face permutation) and every starting pair
   (F1, F2), the run from (g F1, g F2) must
     - succeed exactly when the run from (F1, F2) succeeds, and
     - produce the face order g(order(F1, F2)), failed runs included.

   The rotation group is read off the face-adjacency graph: a graph
   automorphism counts only if a proper rotation (orthogonal, det +1)
   maps the face centroids accordingly.  This matters for solids whose
   adjacency graph has more automorphisms than the solid has isometries.

   For RS it also counts which tier of p3lRSPick decides each choice
   (1 = min Det, 2 = max z, 3 = max c_j.c_k, left = still tied) and how
   often c_k is parallel to c_1 (then c_{k-1} is the reference).

   Usage (from anywhere):
     wolframscript -file src/peel3d/check_equivariance_3d.wls [maxphi|maxz]
   Default rule: maxphi (RS).

   Result (2026-12-29, after commit 1882928): zero breaks for RS and zero
   success breaks for RZ on all 18 solids.  RZ still has order breaks,
   all in failed runs (TruncatedTetrahedron, Cuboctahedron, TruncatedCube,
   Rhombicuboctahedron, Rhombicosidodecahedron).
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
Get[scriptDir <> "peeling3DLoxo.m"];

rule = If[Length[$ScriptCommandLine] >= 2, $ScriptCommandLine[[2]], "maxphi"];

names = {"Tetrahedron", "Cube", "Octahedron", "Dodecahedron", "Icosahedron",
  "TruncatedTetrahedron", "Cuboctahedron", "TruncatedCube", "TruncatedOctahedron",
  "Rhombicuboctahedron", "TruncatedCuboctahedron", "SnubCube", "Icosidodecahedron",
  "TruncatedDodecahedron", "TruncatedIcosahedron", "Rhombicosidodecahedron",
  "TruncatedIcosidodecahedron", "SnubDodecahedron"};

(* Instrumented copy of p3lRSPick: same choices, plus counters.
   Keep in step with src/peel3d/peeling3DLoxo.m. *)
tier = <||>; par = 0;
p3lRSPick[cc_, top_, last_, prev_, cands_] :=
  Module[{tol = 10^-10, t = cands, v, m, ref},
    ref = If[Norm[Cross[cc[[top]], cc[[last]]]] < 10^-8, prev, last];
    If[Length[t] > 1 && ref =!= last, par++];
    v = Det[{cc[[top]], cc[[ref]], cc[[#]]}] & /@ t;
    m = Min[v]; t = Pick[t, # <= m + tol & /@ v];
    If[Length[t] == 1, tier[1]++; Return[First[t]]];
    v = cc[[#, 3]] & /@ t; m = Max[v]; t = Pick[t, # >= m - tol & /@ v];
    If[Length[t] == 1, tier[2]++; Return[First[t]]];
    v = cc[[#]] . cc[[ref]] & /@ t; m = Max[v]; t = Pick[t, # >= m - tol & /@ v];
    If[Length[t] == 1, tier[3]++, tier["left"]++];
    First[t]];

rotations[v_, f_] := Module[{nf = Length[f], adj, C, g},
  adj = p3lBuildAdj[f];
  C = Mean[v[[#]]] & /@ f;
  g = Graph[Range[nf],
    DeleteDuplicates[Sort /@ Flatten[Table[{i, j}, {i, nf}, {j, adj[[i]]}], 1]]];
  Select[PermutationList[#, nf] & /@ GroupElements[GraphAutomorphismGroup[g]],
    Function[L, Module[{A = LeastSquares[C, C[[L]]]},
      Max[Abs[C . A - C[[L]]]] < 10^-8 &&
      Max[Abs[A . Transpose[A] - IdentityMatrix[3]]] < 10^-8 && Det[A] > 0]]]];

breaks[res_, G_] := Module[{
    ord  = Association[{#[[1]], #[[3, 2]]} -> #[[3]] & /@ res],
    succ = Association[{#[[1]], #[[3, 2]]} -> #[[4]] & /@ res],
    bs = 0, bo = 0},
  Do[Do[
      If[succ[k] =!= succ[{L[[k[[1]]]], L[[k[[2]]]]}], bs++];
      If[L[[ord[k]]] =!= ord[{L[[k[[1]]]], L[[k[[2]]]]}], bo++],
    {k, Keys[ord]}], {L, G}];
  {bs, bo}];

orbits[res_, G_] := Module[{ks = {#[[1]], #[[3, 2]]} & /@ Select[res, #[[4]] &]},
  Length[DeleteDuplicates[
    Function[k, Sort[Table[{L[[k[[1]]]], L[[k[[2]]]]}, {L, G}]]] /@ ks]]];

Print["rule = ", rule];
Print[StringPadRight["solid", 28],
  "|G|  pairs  success  orbits  breaks{success,order}",
  If[rule === "maxphi", "  tiers{1,2,3,left}  parallel", ""]];
Do[Module[{v, f, G, r},
  {v, f} = p3lExtractPolyhedron[n];
  G = rotations[v, f];
  tier = <|1 -> 0, 2 -> 0, 3 -> 0, "left" -> 0|>; par = 0;
  r = p3lRunAll[v, f, rule];
  Print[StringPadRight[n, 28], Length[G], "  ", Length[r], "  ",
    Count[r[[All, 4]], True], "  ", orbits[r, G], "  ", breaks[r, G],
    If[rule === "maxphi", StringJoin["  ", ToString[Values[tier]], "  ", ToString[par]], ""]]],
  {n, names}];
