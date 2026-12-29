(* ================================================================
   make_fig5_truncicosidodeca.wls
   ================================================================
   Replacement for the truncated icosidodecahedron panel of Fig. 5
   (allExamples2) of the apple-peel paper.

   The earlier panel was an RZ ordering that starts from a hexagon.
   Those orderings overlap (3 pairs of faces, check_overlap_3d.wls), so
   the panel is redrawn from an RZ ordering that starts from a decagon,
   which unfolds without overlap.

   Style as the other panels (netGraphicsOK in
   src/peel3d/visualize_archimedean_nets.m): fill GrayLevel 0.5 -> 0.9 in
   peeling order, black edges; turned so that the start lies to the right of
   the end, as in the earlier panel.  Edges are drawn at
   AbsoluteThickness 0.5; set them to the 0.495 pt of the other panels
   in Illustrator after scaling.  Vector PDF, white background.

   Usage:
     wolframscript -file src/figures/make_fig5_truncicosidodeca.wls [f2sides]
       f2sides  sides of F2: 6 (default) or 4
   Writes fig5_truncicosidodeca_base.pdf / .png in the project root.
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[rootDir <> "src/peel3d/peeling3DLoxo.m"];
Get[rootDir <> "src/peel3d/overlap3d_lib.m"];

f2sides = If[Length[$ScriptCommandLine] >= 2, ToExpression[$ScriptCommandLine[[2]]], 6];

{vers, faces} = p3lExtractPolyhedron["TruncatedIcosidodecahedron"];
res = Select[p3lRunAll[vers, faces, "maxz"], #[[4]] &];
sides[f_] := Length[faces[[f]]];

(* control: a hexagon start must overlap *)
hex = SelectFirst[res, sides[#[[1]]] == 6 &];
Print["control, F1 hexagon (", hex[[3, 1]], " -> ", hex[[3, 2]], "): overlapping pairs ",
  netOverlap[p3lUnfoldNet[vers, faces, hex[[3]]]][[1]]];

(* res entries are {F1, position of F2 among the neighbours of F1, order,
   complete}; F2 is order[[2]] *)
pick = SelectFirst[res, sides[#[[3, 1]]] == 10 && sides[#[[3, 2]]] == f2sides &];
polys = p3lUnfoldNet[vers, faces, pick[[3]]];
ov = netOverlap[polys];
Print["drawn, F1 decagon -> F2 ", f2sides, "-gon (", pick[[3, 1]], " -> ", pick[[3, 2]],
  "): faces ", Length[polys], ", overlapping pairs ", ov[[1]],
  ", max penetration ", ScientificForm[ov[[2]], 3]];
If[ov[[1]] > 0, Print["ERROR: the chosen ordering overlaps"]; Exit[1]];

(* turn the panel so that the start lies to the right of the end, as in
   the earlier panel (landscape slot) *)
nf = Length[polys];
With[{d = Mean[polys[[-1]]] - Mean[polys[[1]]]},
  polys = Map[RotationTransform[Pi - ArcTan[d[[1]], d[[2]]]], polys, {2}]];
g = Graphics[
  Table[{FaceForm[GrayLevel[0.5 + 0.4 (k - 1)/Max[nf - 1, 1]]],
     EdgeForm[Directive[Black, AbsoluteThickness[0.5]]],
     Polygon[polys[[k]]]}, {k, nf}],
  ImageSize -> 400, PlotRangePadding -> None, Background -> White];

Export[rootDir <> "fig5_truncicosidodeca_base.pdf", g];
Export[rootDir <> "fig5_truncicosidodeca_base.png", g, ImageResolution -> 200];
Print["wrote fig5_truncicosidodeca_base.pdf / .png"];
