(* ================================================================
   check_overlap_3d.wls
   ================================================================
   Unfolds every complete RS / RZ ordering (with fallback, p3lRunAll) of
   the 5 Platonic and 13 Archimedean solids into the plane and checks
   every pair of faces for overlap.

   Overlap test: SAT penetration depth of two convex polygons, i.e. the
   smallest overlap of their projections over all edge normals of both.
   A pair overlaps if the depth exceeds 10^-6, so faces that only share
   an edge (depth 0) do not count.  Pairs whose circumscribed discs are
   apart are skipped.  A positive control (two squares overlapping by a
   quarter) and a negative control (two squares sharing an edge) are
   printed first.

   The unfolding is p3lUnfoldNet from visualize_archimedean_nets.m.  Its
   definition (with rotationMatrix3D) is cut out of that file by content,
   from "rotationMatrix3D[from_, to_] :=" up to "peelingColor[", so that
   the visualizer's figures are not drawn.

   History: first run 2026-12-28 (scratchpad overlap3d.wls, Archimedean
   only, before the p3lRSPick tiebreak).  Result then: every ordering
   unfolds without overlap except the truncated icosidodecahedron RZ,
   whose 120 orderings starting from a hexagon each have 3 overlapping
   pairs.

   Usage:
     wolframscript -file src/peel3d/check_overlap_3d.wls
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
Get[scriptDir <> "peeling3DLoxo.m"];
Module[{txt = Import[scriptDir <> "visualize_archimedean_nets.m", "Text"], a, b},
  a = StringPosition[txt, "rotationMatrix3D[from_, to_] :="][[1, 1]];
  b = StringPosition[txt, "peelingColor["][[1, 1]];
  ToExpression[StringTake[txt, {a, b - 1}]]];

pen[p_, q_] := Module[{axes},
  axes = Join @@ (Function[P, With[{e = RotateLeft[P] - P},
      Normalize /@ ({-#[[2]], #[[1]]} & /@ e)]] /@ {p, q});
  Min[Table[With[{a = p . ax, b = q . ax},
    Min[Max[a], Max[b]] - Max[Min[a], Min[b]]], {ax, axes}]]];

netOverlap[polys_] := Module[{c = Mean /@ polys, r, n = Length[polys],
    hits = {}, maxp = -Infinity, ntest = 0, d},
  r = Table[Max[Norm[# - c[[i]]] & /@ polys[[i]]], {i, n}];
  Do[If[Norm[c[[i]] - c[[j]]] < r[[i]] + r[[j]] - 10^-9,
      d = pen[polys[[i]], polys[[j]]]; ntest++; maxp = Max[maxp, d];
      If[d > 10^-6, AppendTo[hits, {i, j, d}]]],
    {i, n - 1}, {j, i + 1, n}];
  {Length[hits], maxp, ntest, hits}];

Print["control overlap:    ", Most[netOverlap[{{{0,0},{1,0},{1,1},{0,1}}, {{0.5,0.5},{1.5,0.5},{1.5,1.5},{0.5,1.5}}}]]];
Print["control edge-touch: ", Most[netOverlap[{{{0,0},{1,0},{1,1},{0,1}}, {{1,0},{2,0},{2,1},{1,1}}}]]];

names = {"Tetrahedron", "Cube", "Octahedron", "Dodecahedron", "Icosahedron",
  "TruncatedTetrahedron", "Cuboctahedron", "TruncatedCube", "TruncatedOctahedron",
  "Rhombicuboctahedron", "TruncatedCuboctahedron", "SnubCube", "Icosidodecahedron",
  "TruncatedDodecahedron", "TruncatedIcosahedron", "Rhombicosidodecahedron",
  "TruncatedIcosidodecahedron", "SnubDodecahedron"};

Do[Module[{vers, faces, res, ok, ov},
  {vers, faces} = p3lExtractPolyhedron[nm];
  Do[
    res = p3lRunAll[vers, faces, rule];
    ok = Select[res, #[[4]] &];
    If[ok === {}, Print[StringPadRight[nm, 28], rule, ": no complete ordering"]; Continue[]];
    ov = netOverlap[p3lUnfoldNet[vers, faces, #[[3]]]] & /@ ok;
    Print[StringPadRight[nm, 28], StringPadRight[rule, 7],
      "complete ", Length[ok], "/", Length[res],
      ", overlapping ", Count[ov, {k_, __} /; k > 0],
      ", max penetration ", ScientificForm[Max[ov[[All, 2]]], 3],
      ", face pairs tested ", Total[ov[[All, 3]]]];
    If[Count[ov, {k_, __} /; k > 0] > 0,
      Print["    overlaps per ordering: ", Tally[ov[[All, 1]]],
        "   by sides of F1: ",
        Normal@GroupBy[Transpose[{Length[faces[[#]]] & /@ ok[[All, 1]], ov[[All, 1]]}], First -> Last, Tally],
        "   depths: ", Union[Round[Flatten[ov[[All, 4]][[All, All, 3]]], 0.001]]]],
    {rule, {"maxphi", "maxz"}}]],
 {nm, names}];
