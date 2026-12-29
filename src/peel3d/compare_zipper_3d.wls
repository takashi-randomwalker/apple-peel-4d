(* ================================================================
   compare_zipper_3d.wls
   ================================================================
   Compares the apple-peel unfoldings with the Hamiltonian (zipper)
   unfoldings of Demaine, Demaine, Lubiw, Shallit and Shallit (CCCG 2010).

   An edge unfolding is Hamiltonian if its cut edges form a Hamiltonian
   path on the vertices, and doubly Hamiltonian if in addition the faces
   form a chain in the unfolding.  An apple-peel ordering F1, ..., Fn is
   a chain of faces by construction (hinges between consecutive faces),
   so its unfolding is doubly Hamiltonian exactly when the cut edges
   (the V - 1 edges that are not hinges) have no vertex of degree > 2.

   For each of the 5 Platonic and 13 Archimedean solids:
     1. Can the faces form a chain at all?  (Hamiltonian path in the face
        adjacency graph.)  If that graph is bipartite with parts whose
        sizes differ by more than 1, no chain exists; otherwise
        FindHamiltonianPath decides.
     2. For every complete ordering under RS ("maxphi") and RZ ("maxz"),
        with fallback (p3lRunAll): the largest cut degree, and how many
        orderings are doubly Hamiltonian.
     3. Platonic solids only: every face chain (undirected Hamiltonian
        path in the face adjacency graph), the doubly Hamiltonian ones
        grouped up to congruence, and which class is the apple-peel net
        and which is the net drawn by Demaine et al. (Fig. 1, first net,
        for the cube; Fig. 2 for the others; their nets are read off a
        600-dpi rendering of the paper, the dodecahedron by its face
        centres only).

   Result (2026-12-29): every apple-peel net of a Platonic solid is
   doubly Hamiltonian and congruent to the net of Demaine et al.  Six of
   the seven Archimedean solids on which neither rule completes have no
   face chain at all.

   Usage:
     wolframscript -file src/peel3d/compare_zipper_3d.wls
   ================================================================ *)

scriptDir = DirectoryName[$InputFileName];
Get[scriptDir <> "peeling3DLoxo.m"];

names = {"Tetrahedron", "Cube", "Octahedron", "Dodecahedron", "Icosahedron",
  "TruncatedTetrahedron", "Cuboctahedron", "TruncatedCube", "TruncatedOctahedron",
  "Rhombicuboctahedron", "TruncatedCuboctahedron", "SnubCube", "Icosidodecahedron",
  "TruncatedDodecahedron", "TruncatedIcosahedron", "Rhombicosidodecahedron",
  "TruncatedIcosidodecahedron", "SnubDodecahedron"};

(* edges of a face as sorted vertex pairs *)
faceEdges[f_] := Sort /@ Partition[f, 2, 1, 1];

(* largest degree of the cut tree of an ordering *)
maxCutDegree[faces_, order_] := Module[{allE, hinge, cut},
  allE = Union @@ (faceEdges /@ faces);
  hinge = Table[Sort[Intersection[faces[[order[[k]]]], faces[[order[[k + 1]]]]]],
    {k, Length[order] - 1}];
  cut = Complement[allE, hinge];
  If[Length[cut] =!= Length[Union @@ faces] - 1, Return[$Failed]];
  Max[Counts[Flatten[cut]]]];

Do[Module[{vers, faces, nf, adjE, g, bip, parts, chain, res, ok, md},
  {vers, faces} = p3lExtractPolyhedron[nm];
  nf = Length[faces];
  adjE = Select[Subsets[Range[nf], {2}],
    Length[Intersection[faces[[#[[1]]]], faces[[#[[2]]]]]] >= 2 &];
  g = Graph[Range[nf], UndirectedEdge @@@ adjE];
  bip = BipartiteGraphQ[g];
  (* sides of the bipartition: parity of the distance from face 1 *)
  parts = If[bip, Sort[Values[Counts[Mod[GraphDistance[g, 1, #], 2] & /@ Range[nf]]]], {}];
  chain = Which[
    bip && Abs[Subtract @@ parts] > 1, "none (bipartite " <> ToString[parts] <> ")",
    True, If[FindHamiltonianPath[g] =!= {}, "exists", "none"]];
  Print[StringPadRight[nm, 28], "F=", StringPadRight[ToString[nf], 3],
    " face chain: ", chain];
  Do[
    res = p3lRunAll[vers, faces, rule];
    ok = Select[res, #[[4]] &];
    If[ok =!= {},
      md = maxCutDegree[faces, #[[3]]] & /@ ok;
      Print["    ", StringPadRight[rule, 7], "complete ", Length[ok], "/", Length[res],
        ", doubly Hamiltonian ", Count[md, d_ /; d <= 2],
        ", max cut degree tally ", Sort[Tally[md]]]],
    {rule, {"maxphi", "maxz"}}]],
 {nm, names}];

(* ================================================================
   Part 2 (Platonic solids): all doubly Hamiltonian edge unfoldings up
   to congruence, and which of them are the apple-peel net and the nets
   drawn by Demaine et al. (their Fig. 1 for the cube, Fig. 2 for the
   others).  Congruence is tested on the sorted list of distances
   between the unfolded vertices (or face centres), with a tolerance.
   ================================================================ *)
Get[scriptDir <> "overlap3d_lib.m"];

dsorted[polys_] := Module[{pts = Union[Round[Flatten[polys, 1], 10^-6]]},
  Sort[Flatten[DistanceMatrix[N@pts]]]];
cdist[c_] := With[{d = Sort[Flatten[DistanceMatrix[N@c]]]}, d/Min[Select[d, # > 0 &]]];
same[a_, b_, tol_] := Length[a] == Length[b] && Max[Abs[a - b]] < tol;
(* layered: the faces are visited in order of their distance from the
   first face (never moving back toward it).  The distance is taken in
   the graph gv in which two faces are adjacent when they share a vertex:
   for triangles the faces sharing only an edge with F1 are pairwise
   non-adjacent, so with edge adjacency no chain could be layered.  On
   the cube and dodecahedron (three faces at a vertex) the two coincide. *)
layeredQ[g_, p_] := With[{d = GraphDistance[g, First[p], #] & /@ p}, OrderedQ[d]];
nLayered[g_, chs_] := Count[Join[chs, Reverse /@ chs], q_ /; layeredQ[g, q]];
sym2[polys_] := Module[{pts = Flatten[polys, 1], c}, c = Mean[Union[Round[pts, 10^-6]]];
  Max[Function[q, Min[Norm[# - q] & /@ pts]] /@ (2 c - # & /@ pts)] < 10^-6];

(* the nets of Demaine et al., read off a 600-dpi rendering of their paper *)
h = Sqrt[3.]/2;
sq[x_, y_] := {{x, y}, {x + 1, y}, {x + 1, y + 1}, {x, y + 1}};
zipCube = {sq[0, 1], sq[0, 0], sq[1, 0], sq[2, 0], sq[3, 0], sq[3, -1]};   (* Fig. 1, first net *)
tp[i_] := {i, h}; bt[i_] := {i + 0.5, 0};
zipOcta = {{tp[0], tp[1], bt[0]}, {bt[0], bt[1], tp[1]}, {tp[1], tp[2], bt[1]},
  {bt[1], bt[2], tp[2]}, {tp[2], tp[3], bt[2]}, {bt[2], bt[3], tp[3]},
  {tp[0], tp[1], {0.5, 2 h}}, {bt[2], bt[3], {3., -h}}};
P[x_, y_] := {Round[(x - 83)/104.] Sqrt[3.]/2, Round[(148 - y)/60.]/2.};
zipIcosa = Map[P @@ # &, {
  {{83,88},{185,28},{185,148}}, {{185,28},{290,88},{185,148}}, {{83,88},{83,208},{185,148}},
  {{83,208},{185,268},{185,148}}, {{185,268},{290,208},{185,148}},
  {{185,268},{290,208},{290,328}}, {{290,208},{290,328},{395,268}}, {{290,208},{395,148},{395,268}},
  {{395,148},{395,268},{500,208}}, {{395,148},{500,88},{500,208}}, {{500,88},{500,208},{605,148}},
  {{500,88},{605,28},{605,148}}, {{605,28},{605,148},{708,88}}, {{605,28},{708,-32},{708,88}},
  {{708,-32},{810,28},{708,88}},
  {{708,88},{810,28},{810,148}}, {{810,28},{915,88},{810,148}}, {{915,88},{915,208},{810,148}},
  {{915,208},{810,268},{810,148}}, {{810,268},{708,208},{810,148}}}, {2}];
(* dodecahedron: not on a lattice; pentagon centres only, compared with a 5% tolerance *)
zipDodecaCentres = {1, -1} # & /@ {{143,65},{247,64},{176,161},{260,221},{363,221},{446,161},
  {549,161},{632,100},{736,100},{819,161},{749,259},{851,259}};

Print[];
Print["Doubly Hamiltonian edge unfoldings of the Platonic solids"];
Do[Module[{vers, faces, nf, adjE, g, gv, chains, dh, reps, ours, zip},
  {vers, faces} = p3lExtractPolyhedron[nm]; nf = Length[faces];
  adjE = Select[Subsets[Range[nf], {2}], Length[Intersection[faces[[#[[1]]]], faces[[#[[2]]]]]] >= 2 &];
  g = Graph[Range[nf], UndirectedEdge @@@ adjE];
  gv = Graph[Range[nf], UndirectedEdge @@@ Select[Subsets[Range[nf], {2}],
    Intersection[faces[[#[[1]]]], faces[[#[[2]]]]] =!= {} &]];
  chains = Flatten[Table[FindPath[g, s, t, {nf - 1}, All], {s, nf}, {t, s + 1, nf}], 2];
  dh = Select[chains, maxCutDegree[faces, #] <= 2 &];
  (* classes up to congruence *)
  reps = {};
  Do[With[{d = dsorted[p3lUnfoldNet[vers, faces, p]]},
     Module[{pos = SelectFirst[Range[Length[reps]], same[reps[[#, 1]], d, 10^-6] &]},
       If[MissingQ[pos], AppendTo[reps, {d, p, 1, {p}}],
         reps[[pos, 3]]++; AppendTo[reps[[pos, 4]], p]]]], {p, dh}];
  ours = dsorted[p3lUnfoldNet[vers, faces, Select[p3lRunAll[vers, faces, "maxz"], #[[4]] &][[1, 3]]]];
  Print["    layered face chains (either direction): ", Count[chains, q_ /; layeredQ[gv, q] || layeredQ[gv, Reverse[q]]],
    ", of which doubly Hamiltonian: ", Count[dh, q_ /; layeredQ[gv, q] || layeredQ[gv, Reverse[q]]]];
  Print["    apple-peel RZ orderings that are layered: ",
    Count[Select[p3lRunAll[vers, faces, "maxz"], #[[4]] &], r_ /; layeredQ[gv, r[[3]]]], " of ",
    Count[p3lRunAll[vers, faces, "maxz"], r_ /; r[[4]]]];
  zip = Switch[nm, "Cube", zipCube, "Octahedron", zipOcta, "Icosahedron", zipIcosa, _, None];
  Print[StringPadRight[nm, 14], "face chains ", Length[chains],
    ", doubly Hamiltonian chains ", Length[dh], ", classes ", Length[reps]];
  Do[Print["    class ", i, ": chains ", reps[[i, 3]],
      ", overlaps ", netOverlap[p3lUnfoldNet[vers, faces, reps[[i, 2]]]][[1]],
      ", 2-fold symmetric ", sym2[p3lUnfoldNet[vers, faces, reps[[i, 2]]]],
      ", layered orderings ", nLayered[gv, reps[[i, 4]]],
      If[same[reps[[i, 1]], ours, 10^-6], "  [apple-peel]", ""],
      Which[
        zip =!= None && same[reps[[i, 1]], dsorted[zip], 10^-5], "  [Demaine et al.]",
        nm == "Tetrahedron", "  [Demaine et al.: the only class]",
        nm == "Dodecahedron", "  dev. from Demaine et al. " <> ToString[NumberForm[
          Max[Abs[cdist[Mean /@ p3lUnfoldNet[vers, faces, reps[[i, 2]]]] - cdist[zipDodecaCentres]]]/
            Max[cdist[zipDodecaCentres]], 2]],
        True, ""]], {i, Length[reps]}]],
 {nm, {"Tetrahedron", "Cube", "Octahedron", "Dodecahedron", "Icosahedron"}}];
