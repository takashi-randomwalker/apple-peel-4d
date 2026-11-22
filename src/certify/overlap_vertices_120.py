"""overlap_vertices_120.py -- which cell pokes into which, in the overlaps of the 120-cell.

For each of the 240 overlapping root-path pairs (p, q) of the 120-cell
(data/certify/all_bfs_120_overlaps.json.gz), with a = end of p and b = end
of q, this lists the vertices of a strictly inside b and of b strictly
inside a, and how deep they go:

  * inside or not is decided exactly, in the rational affine chart of the
    root 3-flat (strict inequality for every face plane; affine-invariant),
  * the depth -- distance to the nearest face -- in floating point, in an
    orthonormal frame of the 3-flat, relative to the edge length.

Result (2026-11-22): in all 240 pairs exactly one vertex of a is inside b
and exactly one vertex of b is inside a, both at depth 0.02482 of an edge.
The overlap is symmetric, which is what the paper (Section 5 and the
caption of Figure 1(b)) states.

  python3 -I overlap_vertices_120.py        (about 30 s)
"""
import io, os, sys, gzip, json
from contextlib import redirect_stdout
import numpy as np
from scipy.spatial import ConvexHull
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                     # -I drops the script dir
sys.argv = [sys.argv[0], "120"]
with redirect_stdout(io.StringIO()):
    import path_classes as PC
import certify_bfs_exact as C

Pt, U = PC.Pt, PC.U
ovf = os.path.join(HERE, "..", "..", "data", "certify", "all_bfs_120_overlaps.json.gz")
overlaps = json.load(gzip.open(ovf, "rt"))


def inside(pts, c, X):
    """Indices of the points X strictly inside cell c, placed at pts (exact)."""
    cen = C.centroid([pts[v] for v in Pt.cellV[c]])
    planes = []
    for f in Pt.cells[c]:
        fp = [pts[v] for v in Pt.faces[f]]
        i0, i1, i2 = C.independent(fp, 2)
        n = C.cross(C.sub(fp[i1], fp[i0]), C.sub(fp[i2], fp[i0]))
        if C.dot(n, C.sub(cen, fp[i0])) < 0:
            n = [-x for x in n]
        planes.append((n, fp[i0]))
    return [i for i, x in enumerate(X) if all(C.dot(n, C.sub(x, o)) > 0 for n, o in planes)]


def depth(Y, c, x):
    """Float distance from x to the nearest face of cell c, placed at Y (4D)."""
    pts = np.array([Y[v] for v in Pt.cellV[c]])
    o = pts.mean(0)
    F = np.linalg.svd(pts - o)[2][:3]            # orthonormal basis of the 3-flat
    h = ConvexHull((pts - o) @ F.T)
    y = (x - o) @ F.T
    return float((-(h.equations[:, :3] @ y + h.equations[:, 3])).min())


summary = {}
for p, q in overlaps:
    p, q = tuple(p), tuple(q)
    a, b = p[-1], q[-1]
    A, B = U.chart3(p), U.chart3(q)
    ab = inside(B, b, [A[v] for v in Pt.cellV[a]])
    ba = inside(A, a, [B[v] for v in Pt.cellV[b]])
    Fa = {v: np.array([float(t) for t in x]) for v, x in U.place(p).items()}
    Fb = {v: np.array([float(t) for t in x]) for v, x in U.place(q).items()}
    e = float(np.linalg.norm(np.subtract(*[Fa[v] for v in Pt.cellE[a][0]])))
    key = (tuple(round(depth(Fb, b, Fa[Pt.cellV[a][i]]) / e, 5) for i in ab),
           tuple(round(depth(Fa, a, Fb[Pt.cellV[b][i]]) / e, 5) for i in ba))
    summary[key] = summary.get(key, 0) + 1

print("overlapping pairs", len(overlaps))
for (ab, ba), cnt in summary.items():
    print("vertices of a in b: %d %s   of b in a: %d %s   (depth / edge)   %d pairs"
          % (len(ab), list(ab), len(ba), list(ba), cnt))
