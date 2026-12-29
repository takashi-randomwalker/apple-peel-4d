(* ================================================================
   make_fig_4dnets_v5.wls
   ================================================================
   Panels of the apple-peel paper (paper_jgg.tex) that show v5 unfoldings
   (peeling4Df5, data/ans4DGlobal_v5.mx), in the style of the earlier
   panels (showNet4D in src/peel4d/unfold4D.m): grey ramp 0.5 -> 0.9 in
   selection order, thin black edges, neutral lighting, transparent
   background, 2084 x 2084 px, greyscale (an RGB image is printed as a
   mix of C, M and Y ink even when it looks grey).

   Every starting pair gives the same unfolding up to congruence
   (Remark rem:partialequivar4d), so the first successful pair is drawn.

   Usage:
     wolframscript -file src/figures/make_fig_4dnets_v5.wls <n> <out.png> [opts]
       n      polytope (5, 8, 16, 24, 120)
       opts   view=x,y,z         ViewPoint (default 2.5,-2.5,2)
              op=0.8             face opacity
              ramp=0.5,0.9       grey levels of the first and last cell
              highlight=1        cells of overlapping pairs opaque, the rest
                                 translucent, all with the same ramp (overlap panel)
              faint=0.15         opacity of the other cells under highlight
              v4=1               draw the v4 order instead (calibration)

   Panels in attic/figsrc/panels_v5/ (placed in attic/figsrc/*.ai):
     fig8d_24cell_v5.png            24  view=0,-3,1
     fig9a_120cell_v5.png           120 view=0,-3,1 ramp=0.25,0.95
     fig9b_120cell_overlaps_v5.png  120 view=0,-3,1 ramp=0.25,0.95 highlight=1 faint=0.3
   The 120-cell needs a wider ramp than the default: with 120 cells the
   default 0.5 -> 0.9 is weaker than the shading between faces of one cell.
   9(b) uses the same ramp as 9(a), so every cell has the same tone in both
   panels and the tone runs on through the translucent stretches.
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir   = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[rootDir <> "src/peel4d/unfold3DExport.m"];

args = Rest[$ScriptCommandLine];
n = ToExpression[args[[1]]]; out = args[[2]];
opts = Association[Rule @@@ (StringSplit[#, "="] & /@ Drop[args, 2])];
view = If[KeyExistsQ[opts, "view"], ToExpression["{" <> opts["view"] <> "}"], {2.5, -2.5, 2.0}];
op   = If[KeyExistsQ[opts, "op"], ToExpression[opts["op"]], 0.8];
hl   = Lookup[opts, "highlight", "0"] === "1";
faint = If[KeyExistsQ[opts, "faint"], ToExpression[opts["faint"]], 0.15];
{g0, g1} = If[KeyExistsQ[opts, "ramp"], ToExpression["{" <> opts["ramp"] <> "}"], {0.5, 0.9}];

raw = Get[rootDir <> "_4DData/f" <> ToString[n] <> ".m"];
vers = N[raw[[1]]]; faces = raw[[4]]; cells = raw[[6]];
ord = If[Lookup[opts, "v4", "0"] === "1",
  Get[rootDir <> "data/ans4DGlobal_v4.mx"];
    SelectFirst[Flatten[results4DGlobal[n]["results"], 1], Last][[2]],
  Get[rootDir <> "data/ans4DGlobal_v5.mx"];
    SelectFirst[results4DGlobalV5[n]["RZ"], Last][[2]]];

loc  = Table[unfoldCellLocal3D[ci, vers, cells, faces], {ci, Length[cells]}];
embs = unfoldTo3DFast[cells, faces, ord, loc];
nC   = Length[ord];
ovCells = If[hl, Union[Flatten[checkOverlaps[ord, cells, faces, embs]]], {}];
Print["order starts ", Take[ord, 5], "; cells ", nC,
  If[hl, "; cells in overlapping pairs " <> ToString[Length[ovCells]], ""]];

ramp[idx_] := GrayLevel[g0 + (g1 - g0) (idx - 1)/Max[nC - 1, 1]];
style[idx_] := Which[
  ! hl,                    Directive[ramp[idx], Opacity[op]],
  MemberQ[ovCells, idx],   Directive[ramp[idx], Opacity[1]],
  True,                    Directive[ramp[idx], Opacity[faint]]];
edge[idx_] := If[hl && ! MemberQ[ovCells, idx],
  EdgeForm[{Thin, GrayLevel[0.6]}], EdgeForm[{Thin, Black}]];

prims = Table[
  {edge[idx], FaceForm[style[idx]],
   Polygon[embs[[idx]] /@ faces[[#]]] & /@ cells[[ord[[idx]]]]},
  {idx, nC}];

g = Graphics3D[prims, Boxed -> False, Lighting -> "Neutral",
  ViewPoint -> view, SphericalRegion -> True, Background -> None];
(* greyscale + alpha: an RGB image would be printed as a CMY mix *)
img = ColorConvert[ImageResize[Rasterize[g, ImageSize -> 2084, Background -> None], 2084], "Grayscale"];
Export[out, img];
Print["wrote ", out, "  ", ImageDimensions[img]];
