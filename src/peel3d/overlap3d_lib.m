(* ================================================================
   overlap3d_lib.m
   ================================================================
   Shared by check_overlap_3d.wls and orbit_table_3d.wls.

   - p3lUnfoldNet (with rotationMatrix3D) is cut out of
     visualize_archimedean_nets.m by content, from
     "rotationMatrix3D[from_, to_] :=" up to "peelingColor[", so that
     the visualizer's figures are not drawn.
   - pen[p, q]: SAT penetration depth of two convex polygons, the
     smallest overlap of their projections over all edge normals.
   - netOverlap[polys]: tests every pair of faces whose circumscribed
     discs meet; a pair overlaps if its depth exceeds 10^-6, so faces
     that only share an edge (depth 0) do not count.
     Returns {number of overlapping pairs, max depth, pairs tested, hits}.

   Requires peeling3DLoxo.m to be loaded first.
   ================================================================ *)

Module[{dir = DirectoryName[$InputFileName], txt, a, b},
  txt = Import[dir <> "visualize_archimedean_nets.m", "Text"];
  a = StringPosition[txt, "rotationMatrix3D[from_, to_] :="][[1, 1]];
  b = StringPosition[txt, "peelingColor["][[1, 1]];
  ToExpression[StringTake[txt, {a, b - 1}]]];

pen[p_, q_] := Module[{axes},
  axes = Join @@ (Function[P, With[{e = RotateLeft[P] - P},
      Normalize /@ ({-#[[2]], #[[1]]} & /@ e)]] /@ {p, q});
  Min[Table[With[{a = p . ax, b = q . ax},
    Min[Max[a], Max[b]] - Max[Min[a], Min[b]]], {ax, axes}]]];

netOverlap[polys_] := Module[{c = Mean /@ polys, r, n = Length[polys],
    hits = {}, maxp = -Infinity, ntest = 0, d},
  r = Table[Max[Norm[# - c[[i]]] & /@ polys[[i]]], {i, n}];
  Do[If[Norm[c[[i]] - c[[j]]] < r[[i]] + r[[j]] - 10^-9,
      d = pen[polys[[i]], polys[[j]]]; ntest++; maxp = Max[maxp, d];
      If[d > 10^-6, AppendTo[hits, {i, j, d}]]],
    {i, n - 1}, {j, i + 1, n}];
  {Length[hits], maxp, ntest, hits}];

