(* ================================================================
   analyze_v5_120_600.wls
   ================================================================
   Facts about the v5 orders (peeling4Df5, data/ans4DGlobal_v5.mx) that
   the paper states for the 120-cell and the 600-cell.

   120-cell, RZ:
     - congruence of the 3D unfoldings: sorted pairwise distances of the
       unfolded vertex sets (vertices merged at 1e-6), two spectra equal
       when they agree to 1e-6, compared over every order of one starting
       cell C1 and over a sample of other C1;
     - overlapping cell pairs per unfolding (checkOverlaps, SAT, 1e-6);
     - latitude bands (w = c . c1/|c1|, rounded to 1e-6) and whether the
       overlapping pairs lie in the same band or in adjacent bands.
   600-cell, RZ and RS:
     - where every pair stops, and the state of the four neighbors of the
       last cell for one representative pair (C1 = 1).

   Usage: wolframscript -file src/peel4d/analyze_v5_120_600.wls
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[scriptDir <> "unfold3DExport.m"];
Get[rootDir <> "data/ans4DGlobal_v5.mx"];

load[n_] := Module[{raw = Get[rootDir <> "_4DData/f" <> ToString[n] <> ".m"]},
  {N[raw[[1]]], raw[[4]], raw[[6]]}];
centroids[vers_, faces_, cells_] :=
  Mean[vers[[Union @@ faces[[#]]]]] & /@ cells;

(* ---------------- 120-cell ---------------- *)
{vers, faces, cells} = load[120];
nc  = Length[cells];
cc  = centroids[vers, faces, cells];
loc = Table[unfoldCellLocal3D[ci, vers, cells, faces], {ci, nc}];
rz  = Select[results4DGlobalV5[120]["RZ"], Last];

spectrum[ord_] := Module[{emb = unfoldTo3DFast[cells, faces, ord, loc], pts},
  pts = DeleteDuplicatesBy[Flatten[Values /@ emb, 1], Round[#, 10^-6] &];
  Sort[Flatten[DistanceMatrix[pts]]]];
same[a_, b_] := Length[a] == Length[b] && Max[Abs[a - b]] < 10^-6;

c1 = 3;
ords = Select[rz, #[[1]] == c1 &][[All, 2]];
Print["120-cell RZ, C1 = ", c1, ": ", Length[ords], " successful orders"];
specs = spectrum /@ ords;
Print["  distinct distance spectra among them: ", Length[DeleteDuplicates[specs, same]]];
others = Select[rz, MemberQ[{1, 17, 60, 119}, #[[1]]] &][[All, 2]];
Print["  together with ", Length[others], " orders from C1 = 1, 17, 60, 119: ",
  Length[DeleteDuplicates[Join[specs, spectrum /@ others], same]], " distinct spectra"];

w = Round[cc . Normalize[cc[[c1]]], 10^-6];
levels = Reverse[Sort[DeleteDuplicates[w]]];
band = Association[Table[c -> Position[levels, w[[c]]][[1, 1]], {c, nc}]];
Print["  bands from C1 down: ", Table[Count[w, l], {l, levels}]];

Do[Module[{emb = unfoldTo3DFast[cells, faces, ord, loc], ov, bs},
   ov = checkOverlaps[ord, cells, faces, emb];
   bs = Abs[band[ord[[#[[1]]]]] - band[ord[[#[[2]]]]]] & /@ ov;
   Print["  C2 = ", ord[[2]], "  overlapping pairs ", Length[ov],
     "   band difference tally ", Sort[Tally[bs]],
     "   first overlapping pair at positions ", If[ov === {}, "-", MinimalBy[ov, Max][[1]]]]],
 {ord, ords}];

(* ---------------- 600-cell ---------------- *)
{vers, faces, cells} = load[600];
nc = Length[cells];
cc = centroids[vers, faces, cells];
adj = Module[{byFace = GroupBy[Flatten[Table[{f, ci}, {ci, nc}, {f, cells[[ci]]}], 1],
      First -> Last]},
  Table[DeleteCases[Union @@ (byFace /@ cells[[ci]]), ci], {ci, nc}]];

Do[Module[{a = results4DGlobalV5[600][key], r, ord, last, c1v, c2v, wl},
   Print["\n600-cell ", key, ": stop lengths ", Tally[Length /@ a[[All, 2]]]];
   r = SelectFirst[a, #[[1]] == 1 &];
   ord = r[[2]]; last = Last[ord];
   c1v = cc[[ord[[1]]]]; c2v = cc[[ord[[2]]]];
   wl = cc[[last]] . Normalize[c1v];
   Print["  pair (C1, C2) = (", ord[[1]], ", ", ord[[2]], "), cells visited ", Length[ord],
     ", last cell ", last, ", w(last) = ", NumberForm[wl, 4]];
   Do[Print["    neighbor ", j, "  w - w(last) = ", NumberForm[cc[[j]] . Normalize[c1v] - wl, 4],
       "   det = ", NumberForm[Chop[Det[{c1v, c2v, cc[[last]], cc[[j]]}], 10^-10], 4],
       "   position in order ", FirstPosition[ord, j][[1]]],
     {j, adj[[last]]}];
   Print["  unvisited cells left: ", nc - Length[ord],
     "; w range of the unvisited cells: ",
     MinMax[cc[[Complement[Range[nc], ord]]] . Normalize[c1v]],
     "; w range of all cells: ", MinMax[cc . Normalize[c1v]]]],
 {key, {"RZ", "RS"}}];
