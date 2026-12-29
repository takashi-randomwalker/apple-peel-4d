(* ================================================================
   run4DExportSTLv5.wls
   ================================================================
   Exports the valid nets of the v5 orders (peeling4Df5, RZ rule;
   data/ans4DGlobal_v5.mx) as STL files in STLs_v5/.

   Each distinct successful order is unfolded into R^3 and checked with
   checkOverlaps (SAT on every pair of cells, margin 10^-6); only orders
   without overlap are written.  STLs_v5/manifest.csv records, for every
   file, the polytope, the first (C1, C2) pair that produces the order,
   and the order itself.

   Usage:
     wolframscript -file src/peel4d/run4DExportSTLv5.wls [n1 n2 ...]
   Default: 5 8 16 24 (the 120-cell has no valid net, the 600-cell no order).
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[scriptDir <> "unfold3DExport.m"];
Get[rootDir <> "data/ans4DGlobal_v5.mx"];

ns = If[Length[$ScriptCommandLine] >= 2,
  ToExpression /@ Rest[$ScriptCommandLine], {5, 8, 16, 24}];
outDir = rootDir <> "STLs_v5/";
If[!DirectoryQ[outDir], CreateDirectory[outDir]];

rows = {};
Do[Module[{raw, vers, faces, cells, loc, runs, ords, nOK = 0},
  raw = Get[rootDir <> "_4DData/f" <> ToString[n] <> ".m"];
  vers = N[raw[[1]]]; faces = raw[[4]]; cells = raw[[6]];
  loc = Table[unfoldCellLocal3D[ci, vers, cells, faces], {ci, Length[cells]}];
  runs = Select[results4DGlobalV5[n]["RZ"], Last];
  ords = DeleteDuplicates[runs[[All, 2]]];
  Do[Module[{embs = unfoldTo3DFast[cells, faces, o, loc], fname, r},
     If[checkOverlaps[o, cells, faces, embs] === {},
       nOK++;
       fname = "unfold_" <> ToString[n] <> "cell_" <> ToString[nOK] <> ".stl";
       Export[outDir <> fname,
         Graphics3D[{EdgeForm[], Polygon /@ unfoldTriangles[o, cells, faces, embs]}], "STL"];
       r = First[Select[runs, #[[2]] === o &]];
       AppendTo[rows, {fname, n, r[[1]], o[[2]], StringRiffle[o, " "]}]]],
   {o, ords}];
  Print[n, "-cell: ", nOK, " valid of ", Length[ords], " distinct orders"]],
 {n, ns}];

Export[outDir <> "manifest.csv",
  Prepend[rows, {"file", "polytope", "C1", "C2", "order"}], "CSV"];
Print["Wrote ", Length[rows], " STL files and manifest.csv to ", outDir];
