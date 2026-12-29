(* ================================================================
   count_rs_fallback_3d.wls
   ================================================================
   Counts how often the 3D RS rule falls back (no pending face passes
   the right-half-space test Det[{c_1, c_k, c_j}] <= 10^-10) on the
   5 Platonic and 13 Archimedean solids.

   With an optional second module, it also runs RS with that module and
   reports how many (C1, C2) pairs give a different face order.  This is
   how the replacement of the Darboux-frame fallback (min phi) by min Det
   was checked on 2026-12-29:

     git show 024d19a:src/peel3d/peeling3DLoxo.m > /tmp/old_peeling3DLoxo.m
     wolframscript -file src/peel3d/count_rs_fallback_3d.wls /tmp/old_peeling3DLoxo.m

   (024d19a is the last commit with the Darboux fallback.)  Result: the
   fallback fires in 648 steps over 379 pairs (TruncatedOctahedron 2,
   Rhombicuboctahedron 10, SnubCube 96, SnubDodecahedron 540 steps), and
   every face order is identical.  Note that the comparison is between
   fallbacks only if the other module has the same main rule; against
   the current module (with the p3lRSPick tiebreak, commit 1882928) the
   TruncatedOctahedron orders differ because of the tiebreak.
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];

names = {"Tetrahedron", "Cube", "Octahedron", "Dodecahedron", "Icosahedron",
  "TruncatedTetrahedron", "Cuboctahedron", "TruncatedCube", "TruncatedOctahedron",
  "Rhombicuboctahedron", "TruncatedCuboctahedron", "SnubCube", "Icosidodecahedron",
  "TruncatedDodecahedron", "TruncatedIcosahedron", "Rhombicosidodecahedron",
  "TruncatedIcosidodecahedron", "SnubDodecahedron"};

runAll[] := Association[Table[Module[{v, f},
  {v, f} = p3lExtractPolyhedron[n]; n -> p3lRunAll[v, f, "maxphi"]], {n, names}]];

other = If[Length[$ScriptCommandLine] >= 2,
  Get[$ScriptCommandLine[[2]]]; runAll[], None];

Get[scriptDir <> "peeling3DLoxo.m"];
cur = runAll[];

Print[StringPadRight["solid", 28], "pairs  success  fallbackSteps  fallbackPairs",
  If[other =!= None, "  ordersDiffering", ""]];
Do[Module[{v, f, nf, adj, steps = 0, pairs = 0},
  {v, f} = p3lExtractPolyhedron[n]; nf = Length[f]; adj = p3lBuildAdj[f];
  Do[Module[{top = r[[1]], ord = r[[3]], lv, cc, hit = False},
      lv = p3lAlignTopToZ[v, f, top];
      cc = p3lFaceCentroid[#, lv, f] & /@ Range[nf];
      Do[Module[{last = ord[[k - 1]], pend},
          pend = Select[adj[[last]], ! MemberQ[ord[[;; k - 1]], #] &];
          If[pend =!= {} &&
             Select[pend, Det[{cc[[top]], cc[[last]], cc[[#]]}] <= 10^-10 &] === {},
            steps++; hit = True]],
        {k, 3, Length[ord]}];
      If[hit, pairs++]],
    {r, cur[n]}];
  Print[StringPadRight[n, 28], Length[cur[n]], "  ", Count[cur[n][[All, 4]], True], "  ",
    steps, "  ", pairs,
    If[other =!= None,
      "  " <> ToString[Count[Transpose[{other[n][[All, 3]], cur[n][[All, 3]]}],
        {a_, b_} /; a =!= b]], ""]]],
  {n, names}];
