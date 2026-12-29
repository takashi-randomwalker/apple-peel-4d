(* ================================================================
   run4DGlobal_v5.wls
   ================================================================
   peeling4Df5.m（等変なタイブレーク）で正多胞体6種を
   RZ / RS × with / without fallback で全 (C1, C2) ペアについて計算する．

   保存: data/ans4DGlobal_v5.mx  （変数 results4DGlobalV5）
     results4DGlobalV5[n][key] = {{top, order, success}, ...}
     key = "RZ", "RS", "RZnoFB", "RSnoFB"

   使い方:
     wolframscript -file src/peel4d/run4DGlobal_v5.wls [n1 n2 ...]
   引数なしなら 5 8 16 24 120 600 の全部．既存の mx があれば読み込んで
   指定した n だけ上書きする．
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[scriptDir <> "peeling4Df5.m"];

outFile = rootDir <> "data/ans4DGlobal_v5.mx";
If[FileExistsQ[outFile], Get[outFile], results4DGlobalV5 = <||>];

ns = If[Length[$ScriptCommandLine] >= 2,
  ToExpression /@ Rest[$ScriptCommandLine], {5, 8, 16, 24, 120, 600}];

Do[Module[{raw, vers, faces, cells, nc, res = <||>},
  raw   = Get[rootDir <> "_4DData/f" <> ToString[n] <> ".m"];
  vers  = N[raw[[1]]]; faces = raw[[4]]; cells = raw[[6]]; nc = Length[cells];
  Do[Module[{rule = rr[[1]], nofb = rr[[2]], key, t0 = AbsoluteTime[], a},
     key = rule <> If[nofb, "noFB", ""];
     a = Flatten[Table[
         {top, #[[2]], #[[3]]} & /@ peeling4Df5[vers, faces, cells, top, rule, nofb],
         {top, nc}], 1];
     res[key] = a;
     Print[n, "-cell ", StringPadRight[key, 7], Count[a[[All, 3]], True], "/", Length[a],
       "   unique successful orders ", Length[DeleteDuplicates[Select[a, Last][[All, 2]]]],
       "   (", Round[AbsoluteTime[] - t0, 0.1], " s)"]],
   {rr, {{"RZ", False}, {"RS", False}, {"RZ", True}, {"RS", True}}}];
  results4DGlobalV5[n] = res;
  DumpSave[outFile, results4DGlobalV5]],
 {n, ns}];

Print["Saved: ", outFile];
