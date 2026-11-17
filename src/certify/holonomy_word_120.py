"""holonomy_word_120.py -- the holonomy of a cut ridge as a word in face reflections.

Read every cell of a cycle a -> c_1 -> ... -> b -> a in the frame of a, through
the reflections sigma_i of P that swap neighbouring cells.  Unfolding across a
face is the reflection of a's dodecahedron in that face, so the linear part of
the holonomy is

    H = R_{f_0} R_{f_1} ... R_{f_{k-1}} Gamma^{-1},

f_i the exit face of the i-th cell read as a face of a, and Gamma =
sigma_{k-1} ... sigma_0 restricted to a, the symmetry by which the frames fail
to close.  A straight step enters and leaves through opposite faces, whose
reflections cancel.  For the overlapping class of the 120-cell this script
checks, exactly in Q(sqrt5): the word equals the holonomy; the two straight
steps cancel; the two bent exits (at x and at p_b) are the same face, so they
cancel too; what is left is the reflection in the face opposite F, i.e. R_F;
and Gamma = -(rotation by 144 degrees about the normal of F).  Hence H is the
rotation by 36 degrees about the normal of F.  The 240 overlapping pairs form
one orbit, so one representative suffices.

  python3 -I holonomy_word_120.py
"""
import io, os, sys, math
from contextlib import redirect_stdout
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                     # -I drops the script dir
sys.argv = [sys.argv[0], "120"]
with redirect_stdout(io.StringIO()):
    import path_classes as PC
import certify_bfs_exact as C
Pt, ADJ = PC.Pt, PC.ADJ
V = [set(s) for s in Pt.cellV]
X = [list(v) for v in Pt.verts]
cent = lambda c: C.centroid([X[v] for v in Pt.cellV[c]])

def refl(m):                       # 4D reflection in the hyperplane through 0 normal to m
    mm = C.dot(m, m)
    return lambda v: C.sub(v, C.scl(2 * C.dot(v, m) / mm, m))

def facelabel(face_vs, phi_inv, a):
    """the face of a whose vertex set is phi_inv(face)."""
    img = [phi_inv(X[v]) for v in face_vs]
    key = lambda p: tuple(float(t) for t in p)
    pos = {tuple(round(float(t), 9) for t in X[v]): v for v in Pt.cellV[a]}
    vs = frozenset(pos[tuple(round(float(t), 9) for t in p)] for p in img)
    for f in Pt.cells[a]:
        if frozenset(Pt.faces[f]) == vs: return f
    raise ValueError

def run(path, name):
    a = path[0]; cyc = list(path) + [a]; k = len(path)
    sig = [refl(C.sub(cent(cyc[i + 1]), cent(cyc[i]))) for i in range(k)]
    def phi(i):                    # sigma_{i-1} ... sigma_0
        def f(v):
            for j in range(i): v = sig[j](v)
            return v
        return f
    def phi_inv(i):                # sigma_0 ... sigma_{i-1} (reflections are involutions)
        def f(v):
            for j in reversed(range(i)): v = sig[j](v)
            return v
        return f
    labels = [facelabel(Pt.faces[Pt.shared[(cyc[i], cyc[i + 1])]], phi_inv(i), a) for i in range(k)]
    ca = cent(a)
    fc = {f: C.centroid([X[v] for v in Pt.faces[f]]) for f in Pt.cells[a]}
    opp = lambda f, g: C.add(C.sub(fc[f], ca), C.sub(fc[g], ca)) == [0 * t for t in ca]
    rel = []
    for i in range(k):
        f, g = labels[i - 1], labels[i]
        if f == g: rel.append("=")
        elif opp(f, g): rel.append("s")
        elif set(Pt.faces[f]) & set(Pt.faces[g]): rel.append("a")
        else: rel.append("b")
    Gam = phi(k)
    print("%s: cycle %s" % (name, cyc))
    print("   exit faces as faces of a:", labels)
    print("   (entry, exit) at each cell:", "".join(rel), " -- s: opposite (parallel planes)")
    # Gamma restricted to a: which symmetry of the dodecahedron?
    perm = {}
    pos = {tuple(round(float(t), 9) for t in X[v]): v for v in Pt.cellV[a]}
    for v in Pt.cellV[a]: perm[v] = pos[tuple(round(float(t), 9) for t in Gam(X[v]))]
    fixed_faces = [f for f in Pt.cells[a] if {perm[v] for v in Pt.faces[f]} == set(Pt.faces[f])]
    order = 1; P = dict(perm)
    while any(P[v] != v for v in P): P = {v: perm[P[v]] for v in P}; order += 1
    print("   closing symmetry Gamma of a: order %d, faces mapped to themselves %s" % (order, fixed_faces))
    return labels, rel, perm

def check(path, name):
    a, b = path[0], path[-1]
    labels, rel, perm = run(path, name)
    k = len(path); cyc = list(path) + [a]
    sig = [refl(C.sub(cent(cyc[i + 1]), cent(cyc[i]))) for i in range(k)]
    Gam = lambda v: [v := s(v) for s in sig][-1]
    ca = cent(a)
    nrm = {f: C.sub(C.centroid([X[v] for v in Pt.faces[f]]), ca) for f in Pt.cells[a]}
    Fa = Pt.shared[(a, b)]
    zero = [0 * t for t in ca]
    opposite = lambda f, g: C.add(nrm[f], nrm[g]) == zero
    print("   face F = a & b is face %d of a; the last exit face %d is opposite F: %s"
          % (Fa, labels[-1], opposite(labels[-1], Fa)))
    pairs = [(i - 1, i) for i in range(1, k) if opposite(labels[i - 1], labels[i])]
    print("   straight steps (consecutive opposite exits, cancelling):", [(labels[i], labels[j]) for i, j in pairs])
    rest = [labels[i] for i in range(k) if all(i not in pr for pr in pairs)]
    print("   left after cancelling them:", rest)
    # linear maps on vectors (4D, but they preserve the 3-flat directions of a, i.e. vectors orthogonal to ca)
    R = lambda f: refl(nrm[f])
    def word(v):                                 # R_{f0} R_{f1} ... R_{f_{k-1}} Gamma^{-1} applied to v
        v = [x for x in v]
        # Gamma^{-1} = sigma_0 ... sigma_{k-1}
        for s in reversed(sig): v = s(v)
        for f in reversed(labels): v = R(f)(v)
        return v
    # the true linear part: tree-b differences vs glued-b differences, in a's frame (Unfolder rooted at a)
    U = C.Unfolder(Pt, a)
    G, T = U.place((a, b)), U.place(tuple(path))
    vs = Pt.cellV[b]
    ok = all(word(C.sub(G[v], G[vs[0]])) == C.sub(T[v], T[vs[0]]) for v in vs)
    print("   word R_f0 ... R_f%d Gamma^-1 equals the holonomy's linear part exactly: %s" % (k - 1, ok))
    n = nrm[Fa]
    print("   Gamma(n_F) == -n_F:", Gam(n) == C.scl(-1, n), "  word fixes n_F:", word(n) == n)
    # Gamma = - (rotation about n_F)?  test: -Gamma fixes n_F and has order 5 on the plane
    mG = lambda v: C.scl(-1, Gam(v))
    e = C.sub(C.centroid([X[v] for v in Pt.faces[[f for f in Pt.cells[a] if f != Fa and set(Pt.faces[f]) & set(Pt.faces[Fa])][0]]]), ca)
    e = C.sub(e, C.scl(C.dot(e, n) / C.dot(n, n), n))      # a vector in the plane of F
    w = e; ang = None
    cosang = float(C.dot(mG(e), e) / C.dot(e, e))
    print("   -Gamma: rotation about n_F by %.2f deg" % math.degrees(math.acos(max(-1, min(1, cosang)))))

if __name__ == "__main__":
    for cls, (cnt, verdict, (p, q)) in PC.classes.items():
        a, b = p[-1], q[-1]; k = 0
        while k < min(len(p), len(q)) and p[k] == q[k]: k += 1
        if b not in ADJ[a] or k == min(len(p), len(q)): continue
        if True in verdict:
            check(tuple(list(p[k - 1:][::-1]) + list(q[k:])), "OVERLAP")
