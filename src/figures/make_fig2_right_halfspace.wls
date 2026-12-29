(* Redraw Fig. 2 (leftside01) of the apple-peel paper as 2D vector graphics.
   Scene taken from Dropbox/211228Peeling/231109LeftHalf.nb (cell "img = With[...]").
   Mathematica 15 rasterises every Graphics3D on export, so we project by hand:
   orthographic view, opaque convex body, translucent half-plane P_{1,k}.
   Draw order: everything is split by the full plane through P_{1,k};
   far side -> plane -> near side.  Arrow pieces hidden by the body are removed
   exactly (ray test against the face half-spaces).
   Writes leftside02_base.pdf / .png to the project root (labels are added in Illustrator).
   Usage: wolframscript -file src/figures/make_fig2_right_halfspace.wls *)

out = ParentDirectory[ParentDirectory[DirectoryName[$InputFileName]]] <> "/";

(* ---------- scene (as in the notebook) ---------- *)
aLength = 2.2; pnum = 2; th = -0.223616003637219; phi = 1.3761859247517971;
candArrows = {3, 7, 10, 11}; otherArrows = {1, 2, 4, 5, 6, 9, 12};
candFaces = {3, 7};
pd = PolyhedronData["Dodecahedron", "GraphicsComplex"];
V = N[pd[[1]]]; F = pd[[2, 1]];
cen = Mean[V[[#]]] & /@ F;
nrm = Normalize /@ cen;          (* centred solid: centroid direction = outward normal *)
rin = Norm[cen[[1]]];
dir[i_] := aLength nrm[[i]];
ck = cen[[pnum]];

(* ---------- camera ---------- *)
v = Normalize[{Cos[th] Sin[phi], Sin[th] Sin[phi], Cos[phi]}];   (* towards viewer *)
r = Normalize[Cross[{0, 0, 1}, v]]; u = Cross[v, r];
proj[p_] := {p . r, p . u};

(* ---------- geometry helpers ---------- *)
insideBody[p_] := AllTrue[nrm, (# . p <= rin + 10^-9) &];
(* hidden by the opaque body: inside it, or the ray towards the viewer hits it *)
hiddenByBody[p_] := insideBody[p] || Module[{lo = 0., hi = Infinity, ok = True},
   Do[With[{a = n . p - rin, b = n . v},
      If[Abs[b] < 10^-12, If[a > 0, ok = False],
       If[b > 0, hi = Min[hi, -a/b], lo = Max[lo, -a/b]]]], {n, nrm}];
   ok && lo <= hi && hi > 10^-9];
(* clip polygon to half-space n.x >= c (Sutherland-Hodgman) *)
clipPoly[poly_, n_, c_] := Module[{res = {}, k = Length[poly], p, q, dp, dq},
   Do[p = poly[[i]]; q = poly[[Mod[i, k] + 1]]; dp = n . p - c; dq = n . q - c;
    If[dp >= 0, AppendTo[res, p]];
    If[dp dq < 0, AppendTo[res, p + dp/(dp - dq) (q - p)]], {i, k}];
   res];

(* plane P_{1,k}: spanned by z and c_k; m is its normal *)
m = Normalize[Cross[{0, 0, 1}, ck]];
sgnV = Sign[m . v];                       (* near side: sgnV m.x > 0 *)
nearQ[p_] := sgnV m . p > 0;

(* split a segment into visible runs, each tagged near/far *)
visibleRuns[p0_, p1_] := Module[{n = 3000, ts, st, runs = {}, cur, t0, bis},
   ts = Subdivide[0., 1., n];
   st = Table[With[{p = p0 + t (p1 - p0)}, If[hiddenByBody[p], 0, If[nearQ[p], 2, 1]]], {t, ts}];
   (* refine a transition between ts[[i]] and ts[[i+1]] *)
   bis[i_] := Module[{a = ts[[i]], b = ts[[i + 1]], sa = st[[i]], mid},
     Do[mid = (a + b)/2;
      If[With[{p = p0 + mid (p1 - p0)}, If[hiddenByBody[p], 0, If[nearQ[p], 2, 1]]] == sa,
       a = mid, b = mid], {40}]; (a + b)/2];
   cur = st[[1]]; t0 = 0.;
   Do[If[st[[i + 1]] =!= cur,
     With[{tb = bis[i]}, If[cur > 0, AppendTo[runs, {cur, t0, tb}]]; t0 = tb; cur = st[[i + 1]]]],
    {i, n}];
   If[cur > 0, AppendTo[runs, {cur, t0, 1.}]];
   {#[[1]], p0 + #[[2]] (p1 - p0), p0 + #[[3]] (p1 - p0)} & /@ runs];

(* ---------- styles (points; figure is printed ~260 pt wide) ---------- *)
ptsPerUnit = 360/6.2;   (* rough: used only for arrowhead size *)
headLen = 7.5/ptsPerUnit; headW = 5.0/ptsPerUnit;
arrowSpec = {
   (* {from, to, thickness pt, dashed?} *)
   {{0, 0, 0}, {0, 0, aLength}, 1.4, False},                         (* c_1 axis *)
   {{0, 0, 0}, aLength Normalize[Cross[ck, {0, 0, 1}]], 4.0, False}, (* c_k x c_1 *)
   Sequence @@ Table[{{0, 0, 0}, dir[i], 1.8, False}, {i, otherArrows}],
   Sequence @@ Table[{{0, 0, 0}, dir[i], 1.8, True}, {i, candArrows}]};
dashSpec = AbsoluteDashing[{5, 3}];

headPoly[tip_, from_, w_] := Module[{t = proj[tip], d, nn, hl = headLen (1 + w/8), hw = headW (1 + w/8)},
   d = t - proj[from];
   If[Norm[d] < 10^-6, {}, d = Normalize[d]; nn = {-d[[2]], d[[1]]};
    Polygon[{t, t - hl d + hw/2 nn, t - 0.75 hl d, t - hl d - hw/2 nn}]]];

(* arrow pieces, split into far / near layers; the shaft stops under the head *)
arrowLayer[layer_] := Flatten@Table[
    Module[{p0 = a[[1]], p1 = a[[2]], w = a[[3]], dsh = a[[4]], runs, shaftEnd, prims = {}},
     shaftEnd = p1 - 0.7 headLen (1 + w/8) Normalize[p1 - p0] /
        Max[0.25, Norm[proj[Normalize[p1 - p0]]]];
     runs = Select[visibleRuns[p0, shaftEnd], #[[1]] == layer &];
     prims = {AbsoluteThickness[w], If[dsh, dashSpec, Nothing], CapForm["Butt"],
       Line[{proj[#[[2]]], proj[#[[3]]]}] & /@ runs};
     If[! hiddenByBody[p1] && (If[nearQ[p1], 2, 1] == layer),
      prims = {prims, {EdgeForm[], headPoly[p1, p0, w]}}];
     {Black, prims}], {a, arrowSpec}];

(* ---------- faces ---------- *)
L = Normalize[0.55 r + 0.35 u + 0.76 v];
shade[i_] := Which[i == pnum, GrayLevel[1],
   MemberQ[candFaces, i], GrayLevel[0.62],
   True, GrayLevel[Clip[0.70 + 0.25 Max[0, nrm[[i]] . L], {0, 1}]]];
front = Select[Range[Length[F]], nrm[[#]] . v > 0 &];
facePieces[layer_] := Table[
   With[{poly = clipPoly[V[[F[[i]]]], If[layer == 2, sgnV m, -sgnV m], 0]},
    If[Length[poly] < 3, Nothing, {shade[i], EdgeForm[], Polygon[proj /@ poly]}]], {i, front}];
(* outlines: whole edges, drawn once on top of the faces of their layer;
   F_k solid black, candidate faces dashed *)
outline[i_, style_] := Module[{pts = V[[F[[i]]]]},
   Table[With[{p = pts[[j]], q = pts[[Mod[j, 5] + 1]]},
     {Sequence @@ style, Line[proj /@ {p, q}]}], {j, 5}]];

(* ---------- plane: the full plane spanned by z and c_k (InfinitePlane in the 2023 figure),
   clipped to the scene box ---------- *)
h = Normalize[ck - (ck . {0, 0, 1}) {0, 0, 1}];
allPts = Join[V, {{0, 0, aLength}}, dir /@ Range[12], {aLength Normalize[Cross[ck, {0, 0, 1}]]}];
{xr, yr, zr} = MinMax /@ Transpose[allPts];
bigQuad = {-10 h + {0, 0, -10}, 10 h + {0, 0, -10}, 10 h + {0, 0, 10}, -10 h + {0, 0, 10}};
planePoly = Fold[clipPoly[#1, #2[[1]], #2[[2]]] &, bigQuad,
   {{{1, 0, 0}, xr[[1]]}, {{-1, 0, 0}, -xr[[2]]}, {{0, 1, 0}, yr[[1]]}, {{0, -1, 0}, -yr[[2]]},
    {{0, 0, 1}, zr[[1]]}, {{0, 0, -1}, -zr[[2]]}}];
plane = {GrayLevel[0.45], Opacity[0.35], EdgeForm[], Polygon[proj /@ planePoly]};

(* ---------- assemble ---------- *)
faceEdgesLayer[layer_] := Module[{seg},
   (* clip each outline edge to the layer so the plane tints the far half correctly *)
   seg[p_, q_, style_] := Module[{a = sgnV m . p, b = sgnV m . q, x},
     x = If[a b < 0, p + a/(a - b) (q - p), Null];
     Which[
      layer == 2 && a >= 0 && b >= 0, {Sequence @@ style, Line[proj /@ {p, q}]},
      layer == 1 && a <= 0 && b <= 0, {Sequence @@ style, Line[proj /@ {p, q}]},
      x =!= Null, {Sequence @@ style, Line[proj /@ If[(layer == 2) == (a > 0), {p, x}, {x, q}]]},
      True, {}]];
   {Table[With[{pts = V[[F[[i]]]]}, Table[seg[pts[[j]], pts[[Mod[j, 5] + 1]],
        {Black, AbsoluteThickness[1.6], dashSpec, CapForm["Butt"]}], {j, 5}]], {i, candFaces}],
    Table[If[MemberQ[Append[candFaces, pnum], i], Nothing,
      With[{pts = V[[F[[i]]]]}, Table[seg[pts[[j]], pts[[Mod[j, 5] + 1]],
        {GrayLevel[0.35], AbsoluteThickness[0.5], CapForm["Round"]}], {j, 5}]]], {i, front}],
    With[{pts = V[[F[[pnum]]]]}, Table[seg[pts[[j]], pts[[Mod[j, 5] + 1]],
       {Black, AbsoluteThickness[1.6], CapForm["Round"]}], {j, 5}]]}];

g = Graphics[{
    facePieces[1], faceEdgesLayer[1], arrowLayer[1],
    plane,
    facePieces[2], faceEdgesLayer[2], arrowLayer[2]},
   ImageSize -> 360, PlotRangePadding -> Scaled[0.02]];

Export[out <> "leftside02_base.pdf", g];
Export[out <> "leftside02_base.png", g, ImageResolution -> 300];
Print["front faces: ", front, "   plane normal side: ", sgnV];
