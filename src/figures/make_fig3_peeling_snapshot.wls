(* ================================================================
   make_fig3_peeling_snapshot.wls
   ================================================================
   Fig. 3 of the apple-peel paper: the truncated icosahedron under RZ
   after 19 of its 32 faces, drawn as 2D vector graphics in grey.

   The composition is that of the 2023 figure: the faces peeled so far
   are unfolded into the plane of the current face F_19, where they stay
   attached to the solid, and the scene is viewed along the normal of
   F_19 (so the net appears undistorted).  Mathematica 15 rasterises every
   Graphics3D on export, so the projection is done here: orthographic view,
   back faces culled (the solid is convex), the net drawn on top (it lies in
   a supporting plane of the solid), and the part of the c_1 arrow hidden
   by the solid removed exactly.

   Shades: peeled faces and the net share one grey; unpeeled faces are
   light; the last face of the full ordering (the antipode of F_1 under RZ)
   is dark.

   Output: exampleOfPeeling02_base.pdf / .png in the project root.
   Usage:  wolframscript -file src/figures/make_fig3_peeling_snapshot.wls
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
rootDir = ParentDirectory[ParentDirectory[scriptDir]] <> "/";
Get[rootDir <> "src/peel3d/peeling3DLoxo.m"];

{vers, faces} = p3lExtractPolyhedron["TruncatedIcosahedron"];
vers = N[vers]; vers = # - Mean[vers] & /@ vers;
nf = Length[faces]; top = 1; snapStep = 19;

results = p3lRunAll[vers, faces, "maxz"];
okPairs = Select[results, #[[1]] == top && #[[4]] === True &];
order = okPairs[[1, 3]];
Print["order (", Length[order], " faces): ", order];
orderSnap = order[[;; snapStep]];
lastFace = order[[-1]];
kFace = orderSnap[[-1]];

(* ---------- faces: outward normals and plane offsets ---------- *)
poly[i_] := vers[[faces[[i]]]];
cen = Table[Mean[poly[i]], {i, nf}];
nrm = Table[With[{p = poly[i]}, With[{n = Normalize[Cross[p[[2]] - p[[1]], p[[3]] - p[[1]]]]},
     If[n . cen[[i]] < 0, -n, n]]], {i, nf}];
off = Table[nrm[[i]] . cen[[i]], {i, nf}];

(* ---------- the net, in 3D, laid into the plane of F_k (Method B) ---------- *)
netFaces = Module[{changed = {}, n1, n2, axis, ang, e, rot},
   Do[
    AppendTo[changed, poly[orderSnap[[k - 1]]]];
    n1 = nrm[[orderSnap[[k - 1]]]]; n2 = nrm[[orderSnap[[k]]]];
    axis = Cross[n1, n2];
    If[Norm[axis] > 10^-10,
     ang = ArcCos[Clip[n1 . n2, {-1, 1}]];
     e = Intersection[faces[[orderSnap[[k - 1]]]], faces[[orderSnap[[k]]]]];
     rot = RotationTransform[ang, Normalize[axis], vers[[e[[1]]]]];
     changed = Map[rot, changed, {2}]],
    {k, 2, snapStep}];
   Append[changed, poly[kFace]]];

(* ---------- camera: along the normal of F_k ---------- *)
v = nrm[[kFace]];
r0 = Normalize[Cross[If[Abs[v[[3]]] < 0.9, {0, 0, 1}, {1, 0, 0}], v]];
u0 = Cross[v, r0];
(* turn the image as in the 2023 figure: the tail of the net (its last seven
   faces) runs to the right, slightly downwards, into the solid *)
d0 = Mean[netFaces[[-1]]] - Mean[netFaces[[-7]]];
rot2 = -12 Degree - ArcTan[d0 . r0, d0 . u0];
r = Cos[rot2] r0 + Sin[rot2] u0; u = Cross[v, r];
proj[p_] := {p . r, p . u};

(* ---------- shading ---------- *)
peeled = AssociationThread[orderSnap -> True];
L = Normalize[-0.45 r + 0.55 u + 0.70 v];
lit[i_] := 0.80 + 0.20 Max[0, nrm[[i]] . L];
greyNet = 0.62;
shadeFace[i_] := GrayLevel[Which[
    i == lastFace, 0.22,
    KeyExistsQ[peeled, i], greyNet lit[i],
    True, Min[1, 1.0 lit[i] + 0.04]]];
edgeStyle = {GrayLevel[0.15], AbsoluteThickness[0.45], CapForm["Round"], JoinForm["Round"]};

front = Select[Range[nf], nrm[[#]] . v > 10^-9 &];
solid = Table[{shadeFace[i], EdgeForm[edgeStyle], Polygon[proj /@ poly[i]]}, {i, front}];
net = {GrayLevel[greyNet], EdgeForm[edgeStyle], Polygon[proj /@ #] & /@ netFaces};

(* ---------- arrow along c_1, minus the part hidden by the solid ---------- *)
hidden[p_] := AllTrue[Range[nf], nrm[[#]] . p <= off[[#]] + 10^-9 &] ||
   Module[{lo = 0., hi = Infinity, ok = True},
    Do[With[{a = nrm[[i]] . p - off[[i]], b = nrm[[i]] . v},
       If[Abs[b] < 10^-12, If[a > 0, ok = False],
        If[b > 0, hi = Min[hi, -a/b], lo = Max[lo, -a/b]]]], {i, nf}];
    ok && lo <= hi && hi > 10^-9];
a0 = {0, 0, 0}; a1 = 1.7 cen[[top]];
ts = Subdivide[0., 1., 4000];
vis = Select[ts, ! hidden[a0 + # (a1 - a0)] &];
arrow = If[vis === {}, {},
   {Black, AbsoluteThickness[1.3], Arrowheads[0.045],
    Arrow[{proj[a0 + Min[vis] (a1 - a0)], proj[a1]}]}];
Print["c_1 arrow visible from t = ", If[vis === {}, "-", Min[vis]]];

g = Graphics[{solid, arrow, net}, ImageSize -> 520, PlotRangePadding -> Scaled[0.02]];
Export[rootDir <> "exampleOfPeeling02_base.pdf", g];
Export[rootDir <> "exampleOfPeeling02_base.png", g, ImageResolution -> 200];
Print["last face ", lastFace, ", current face F_19 = ", kFace, ", front faces ", Length[front]];
