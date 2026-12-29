(* ================================================================
   check_nets_v5.wls
   ================================================================
   Unfolds every distinct successful order in data/ans4DGlobal_v5.mx
   (peeling4Df5) into R^3 and tests all pairs of cells for overlap
   (checkOverlaps in unfold3DExport.m: SAT on every pair, no pair is
   exempted, separation margin 10^-6).

   For the 16-cell it also reports how the new orders relate to the 20
   successful orders of v4 (data/ans4DGlobal_v4.mx), if that file exists.

   Usage:
     wolframscript -file src/peel4d/check_nets_v5.wls [n1 n2 ...]
   Default: 5 8 16 24 120 (the 600-cell has no successful order).
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[scriptDir <> "unfold3DExport.m"];
Get[rootDir <> "data/ans4DGlobal_v5.mx"];

ns = If[Length[$ScriptCommandLine] >= 2,
  ToExpression /@ Rest[$ScriptCommandLine], {5, 8, 16, 24, 120}];

validQ[order_, vers_, cells_, faces_, loc_] :=
  checkOverlaps[order, cells, faces, unfoldTo3DFast[cells, faces, order, loc]] === {};

Do[Module[{raw, vers, faces, cells, loc},
  raw = Get[rootDir <> "_4DData/f" <> ToString[n] <> ".m"];
  vers = N[raw[[1]]]; faces = raw[[4]]; cells = raw[[6]];
  loc = Table[unfoldCellLocal3D[ci, vers, cells, faces], {ci, Length[cells]}];
  Do[Module[{ords, t0 = AbsoluteTime[], v},
     ords = DeleteDuplicates[Select[results4DGlobalV5[n][key], Last][[All, 2]]];
     v = validQ[#, vers, cells, faces, loc] & /@ ords;
     Print[n, "-cell ", StringPadRight[key, 4], "distinct successful orders ", Length[ords],
       "   valid nets ", Count[v, True], "   (", Round[AbsoluteTime[] - t0, 0.1], " s)"];
     If[n == 16 && key == "RZ" && FileExistsQ[rootDir <> "data/ans4DGlobal_v4.mx"],
       Module[{old},
         Get[rootDir <> "data/ans4DGlobal_v4.mx"];
         old = DeleteDuplicates[Select[Flatten[results4DGlobal[16]["results"], 1], Last][[All, 2]]];
         Print["    v4 successful orders ", Length[old], ", of which also produced by v5 ",
           Count[old, o_ /; MemberQ[ords, o]]];
         Print["    new orders (not in v4): ", Length[Complement[ords, old]],
           ", valid ", Count[Pick[v, MemberQ[old, #] & /@ ords, False], True]]]]],
   {key, {"RZ", "RS"}}]],
 {n, ns}];
