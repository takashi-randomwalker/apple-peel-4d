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

   The unfolding (p3lUnfoldNet) and the overlap test (pen, netOverlap)
   are in overlap3d_lib.m.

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
Get[scriptDir <> "overlap3d_lib.m"];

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
