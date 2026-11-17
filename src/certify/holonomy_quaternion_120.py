"""holonomy_quaternion_120.py -- why the overlapping 7-cycle of the 120-cell
twists about the normal of F, in the quaternion model.

The cell centroids of the 120-cell, translated so that cell 0 is 1, are the
120 unit icosians 2I, and u ~ w iff u^{-1} w lies in S, the 12 icosians of real
part cos 36 degrees (one conjugacy class, closed under inverses).  For the cell
at 1 the letter s names the face towards s; s and s^{-1} name opposite faces.
Frames are left multiplications, which close up around every loop, so the
linear part of the holonomy of a loop with letters s_1 ... s_k is the product
A_{s_1} ... A_{s_k}, where A_s is the linear part of one unfolding step.
This script checks, exactly where it matters:

  (i)   A_s is the rotation by 36 degrees about the normal of face s, and
        A_{s^-1} = A_s^{-1}, for all 12 letters;
  (ii)  a straight step is a repeated letter (entry s^{-1}, exit opposite = s);
  (iii) A_t^2, the rotation by 72 degrees, permutes the faces by s -> t s t^-1;
  (iv)  the overlapping 7-cycle reads t t u t^-1 t^-1 v w; the four cells
        around the vertex leave two choices for b, and the one in the layer
        of a gives v = (t u t^-1)^-1.  Hence the holonomy is
        A_t^2 A_u A_t^-2 A_v A_w = A_{tut^-1} A_{tut^-1}^-1 A_w = A_w, a
        rotation by 36 degrees about the normal of face w, which is opposite
        F (the face of a towards b is w^-1).
  For contrast, the bent 7-cycle of the same configuration.

The 240 overlapping pairs form one orbit, so one representative suffices.

  python3 -I holonomy_quaternion_120.py      # about 1 min
"""
import io, itertools, math, os, sys
from contextlib import redirect_stdout
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                     # -I drops the script dir
sys.argv = [sys.argv[0], "120"]
with redirect_stdout(io.StringIO()):
    import path_classes as PC
import certify_bfs_exact as C

Pt, ADJ, dist = PC.Pt, PC.ADJ, PC.dist
X = [list(v) for v in Pt.verts]
cent = [C.centroid([X[v] for v in Pt.cellV[c]]) for c in range(Pt.nC)]
R2 = C.dot(cent[0], cent[0])
assert all(C.dot(c, c) == R2 for c in cent)


def qm(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return [a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2]


conj = lambda p: [p[0], -p[1], -p[2], -p[3]]
qkey = lambda q: tuple(round(float(t), 9) for t in q)
to_q = lambda x: [t / R2 for t in qm(conj(cent[0]), x)]       # cell 0 -> 1 (a similarity)
G = [to_q(c) for c in cent]                                     # the cells as unit icosians
cellq = {qkey(g): i for i, g in enumerate(G)}
rel = lambda u, w: qm(conj(G[u]), G[w])                         # u^{-1} w

# the letters
S = {qkey(rel(0, w)): rel(0, w) for w in Pt.adj[0]}
names = {k: "s%d" % i for i, k in enumerate(sorted(S))}
Q = {names[k]: q for k, q in S.items()}
byq = {qkey(q): nm for nm, q in Q.items()}
inS = lambda q: qkey(q) in byq
inverse = {nm: byq[qkey(conj(q))] for nm, q in Q.items()}


def word(path):
    return [byq[qkey(rel(path[i], path[(i + 1) % len(path)]))] for i in range(len(path))]


# ---- one unfolding step, read in the frame of the cell at 1 (cell 0) ----
pts0 = {v: to_q(X[v]) for v in Pt.cellV[0]}
c0 = C.centroid(list(pts0.values()))
cell_of_letter = {byq[qkey(rel(0, w))]: w for w in Pt.adj[0]}


def step(nm):
    """x -> rho_s(sigma(s x)): left-multiply by s (frame of the neighbour), the 4D
    reflection sigma swapping cell 0 and its neighbour s, then the reflection
    rho_s of cell 0's 3-flat in the plane of face s.  Returns (map, outward normal of s)."""
    s, w = Q[nm], cell_of_letter[nm]
    cw = C.centroid([to_q(X[v]) for v in Pt.cellV[w]])
    m = C.sub(cw, c0)
    sigma = lambda x: C.sub(x, C.scl(2 * C.dot(x, m) / C.dot(m, m), m))
    fp = [pts0[v] for v in Pt.faces[Pt.shared[(0, w)]]]
    P0, P1, P2 = [fp[i] for i in C.independent(fp, 2)]
    _, nrm = C.coords_in([C.sub(P1, P0), C.sub(P2, P0)], C.sub(c0, P0))
    rho = lambda x: C.sub(x, C.scl(2 * C.dot(C.sub(x, P0), nrm) / C.dot(nrm, nrm), nrm))
    return (lambda x: rho(sigma(qm(s, x)))), C.scl(-1, nrm)


# linear parts as 3x3 matrices in the basis of three edge vectors of cell 0 (float)
vs = list(pts0.values())
idx = C.independent(vs, 3)
v0 = vs[idx[0]]
Dv = [C.sub(vs[i], v0) for i in idx[1:]]
Df = [[float(x) for x in d] for d in Dv]
Gm = [[sum(a * b for a, b in zip(Df[i], Df[j])) for j in range(3)] for i in range(3)]


def coords(vec):
    vf = [float(x) for x in vec]
    return [r[0] for r in PC.solve(Gm, [[sum(a * b for a, b in zip(Df[i], vf))] for i in range(3)])]


def linear(F):
    img = [coords(C.sub(F(C.add(v0, d)), F(v0))) for d in Dv]     # column j: image of d_j
    return [[img[j][i] for j in range(3)] for i in range(3)]


mm = lambda A_, B_: [[sum(A_[i][l] * B_[l][j] for l in range(3)) for j in range(3)] for i in range(3)]
app = lambda K, c: [sum(K[i][j] * c[j] for j in range(3)) for i in range(3)]
close = lambda x, y: max(abs(a - b) for a, b in zip(x, y)) < 1e-9
same = lambda K1, K2: all(close(r1, r2) for r1, r2 in zip(K1, K2))
I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]

A, nrm = {}, {}
for nm in Q:
    F, n = step(nm)
    A[nm], nrm[nm] = linear(F), coords(n)


def angle(K):
    return math.degrees(math.acos(max(-1, min(1, (K[0][0] + K[1][1] + K[2][2] - 1) / 2))))


def face_of(c):
    hit = [nm for nm, n in nrm.items() if close(c, n)]
    return hit[0] if hit else None


if __name__ == "__main__":
    print("letters: %d, real part %.6f = cos 36 deg: %s; one conjugacy class of 2I: %s; closed under inverse: %s"
          % (len(Q), float(next(iter(Q.values()))[0]), all(abs(float(q[0]) - math.cos(math.pi / 5)) < 1e-12 for q in Q.values()),
             all(inS(qm(qm(g, q), conj(g))) for g in G for q in Q.values()), all(i in Q for i in inverse.values())))
    print("left-invariant: u^{-1} w over the neighbours w is S for every cell u:",
          all({qkey(rel(u, w)) for w in Pt.adj[u]} == set(S) for u in range(Pt.nC)))
    print()
    print("(i)   every step is a rotation by 36 deg about the normal of its face:",
          all(abs(angle(A[nm]) - 36) < 1e-9 and close(app(A[nm], nrm[nm]), nrm[nm]) for nm in Q))
    print("      A_{s^-1} = A_s^{-1}:", all(same(mm(A[nm], A[inverse[nm]]), I3) for nm in Q))
    print("      s and s^-1 name opposite faces:", all(close(nrm[nm], [-x for x in nrm[inverse[nm]]]) for nm in Q))
    ok = all(face_of(app(mm(A[t], A[t]), nrm[s])) == byq[qkey(qm(qm(Q[t], Q[s]), conj(Q[t])))] for t in Q for s in Q)
    print("(iii) A_t^2 maps face s to face t s t^-1, for all 144 pairs:", ok)
    print()
    # the representative of the overlapping class, and the bent 7-cycle of the same configuration
    reps = {}
    for cls, (cnt, verdict, (p, q)) in PC.classes.items():
        a, b = p[-1], q[-1]
        k = 0
        while k < min(len(p), len(q)) and p[k] == q[k]:
            k += 1
        if b not in ADJ[a] or k == min(len(p), len(q)) or len(p) - k + len(q) - k + 1 != 7:
            continue
        path = list(p[k - 1:][::-1]) + list(q[k:])            # a, p_a, x, L, y, p_b, b
        if path[6] in ADJ[path[1]] and path[0] in ADJ[path[5]] and path[1] in ADJ[path[5]]:
            reps[True in verdict] = path
    path = reps[True]
    w_ = word(path)
    t, u, v, w = w_[0], w_[2], w_[5], w_[6]
    print("(iv)  overlapping 7-cycle a, p_a, x, L, y, p_b, b = %s" % path)
    print("      letters %s  = t t u t^-1 t^-1 v w with t=%s u=%s v=%s w=%s: %s"
          % (w_, t, u, v, w, w_ == [t, t, u, inverse[t], inverse[t], v, w]))
    tq, uq = Q[t], Q[u]
    c = qm(qm(tq, uq), conj(tq))
    pb = qm(qm(tq, c), conj(tq))                               # p_b relative to a: t^2 u t^-2
    ga = G[path[0]]
    cands = [nm for nm, vq in Q.items()
             if inS(qm(pb, vq)) and inS(qm(conj(tq), qm(pb, vq))) and qkey(qm(pb, vq)) != qkey(tq)]
    for nm in cands:
        cb = cellq[qkey(qm(ga, qm(pb, Q[nm])))]
        print("      b = p_b * %s adjacent to a and p_a: cell %d, layer %d (a: layer %d)%s"
              % (nm, cb, dist[cb], dist[path[0]], "  <- b" if cb == path[6] else ""))
    print("      v = (t u t^-1)^-1:", qkey(Q[v]) == qkey(conj(c)))
    H = I3
    for nm in w_:
        H = mm(H, A[nm])
    print("      holonomy A_t A_t A_u A_t^-1 A_t^-1 A_v A_w = A_w:", same(H, A[w]),
          "; w is the face opposite the face w^-1 of a towards b:", byq[qkey(rel(path[0], path[6]))] == inverse[w])
    print()
    wb = word(reps[False])
    print("bent 7-cycle of the same configuration: letters %s (no repeated letter at p_a)" % wb)
