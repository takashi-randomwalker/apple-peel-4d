"""holonomy_screw_120.py -- the holonomy of a cut ridge of the 120-cell as a product
of edge rotations, and the screw it amounts to.

For a cut ridge F = a & b with fundamental cycle a ... L ... b, the holonomy is
the rigid motion taking b glued to a (across F) to b as the tree places it.
Everything is in a's own frame.

  1. Decomposition (float).  The cycle is contracted to the edge (a, b) one
     triangle of G(P) at a time (A*, fewest triangles); every triangle is the
     three dodecahedra around an edge of P, and each step multiplies the
     holonomy by a pure rotation through the edge defect, 10.30 degrees,
     about the developed position of that edge.  Printed for the overlapping
     class and its 9-cycle twin, with the first-order push of each edge on b.
  2. Screws (float).  For all 254 cut-ridge classes: rotation angle, the
     angle between the axis and the normal n of F, the distance of the axis
     from the centre of F, the slide along the axis, and b's displacement.
  3. Exact.  Over Q(sqrt5): for the two classes whose axis is perpendicular
     to F, the linear part of the holonomy fixes n exactly, and the shift of
     b along n.  Also the symmetries of P that fix each configuration.

Lengths are relative to the distance between the centroids of two glued cells.

  python3 -I holonomy_screw_120.py        # about 2 min
"""
import io, os, sys, math, heapq, itertools
from contextlib import redirect_stdout
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                     # -I drops the script dir
sys.argv = [sys.argv[0], "120"]
with redirect_stdout(io.StringIO()):
    import path_classes as PC
import certify_bfs_exact as C
Pt, ADJ = PC.Pt, PC.ADJ
V = [set(s) for s in Pt.cellV]
dot, sub, cross, unit, mean, solve = PC.dot, PC.sub, PC.cross, PC.unit, PC.mean, PC.solve

def shares_edge(a, m, b):
    c = V[a] & V[m] & V[b]
    return any(s in c and t in c for s, t in Pt.cellE[a])

def contract(path):
    """A*: shortest sequence of open paths from `path` (a ... b) down to (a, b)."""
    start = tuple(path); h = lambda p: len(p) - 2
    best = {start: 0}; prev = {start: None}; pq = [(h(start), 0, start)]
    while pq:
        f, d, p = heapq.heappop(pq)
        if len(p) == 2:
            seq = [p]
            while prev[seq[-1]] is not None: seq.append(prev[seq[-1]])
            return seq[::-1]
        if d > best[p]: continue
        nb = []
        for i in range(1, len(p) - 1):
            u, m, w = p[i - 1], p[i], p[i + 1]
            if u == w: nb.append((0, p[:i] + p[i + 2:]))
            elif w in ADJ[u] and shares_edge(u, m, w): nb.append((1, p[:i] + p[i + 1:]))
        if len(p) <= len(start):
            for i in range(len(p) - 1):
                m, w = p[i], p[i + 1]
                for z in ADJ[m] & ADJ[w]:
                    if shares_edge(m, z, w): nb.append((1, p[:i + 1] + (z,) + p[i + 1:]))
        for c, q in nb:
            if d + c < best.get(q, 1e9):
                best[q] = d + c; prev[q] = p; heapq.heappush(pq, (d + c + h(q), d + c, q))

class Frame:
    """Unfolding from cell a, in orthonormal coordinates of a's 3-flat."""
    def __init__(self, a):
        self.U = C.Unfolder(Pt, a); B = []
        for b in self.U.basis:
            w = [float(x) for x in b]
            for e in B: w = sub(w, [dot(w, e) * t for t in e])
            B.append(unit(w))
        self.B, self.O = B, [float(x) for x in self.U.origin]
    def loc(self, x): return [dot([float(t) - o for t, o in zip(x, self.O)], e) for e in self.B]
    def place(self, path): return {v: self.loc(x) for v, x in self.U.place(tuple(path)).items()}

def rigid(P, Q):
    """Rigid motion x -> M x + t with M P[v] + t = Q[v] (dicts on the same keys)."""
    K = sorted(P)
    for tri in itertools.combinations(K[1:], 3):
        Dp = [sub(P[k], P[K[0]]) for k in tri]
        if abs(dot(Dp[0], cross(Dp[1], Dp[2]))) > 1e-6: break
    Dq = [sub(Q[k], Q[K[0]]) for k in tri]
    X = solve(Dp, Dq)                         # rows: Dp X = Dq, i.e. x^T X
    M = [[X[j][i] for j in range(3)] for i in range(3)]
    Mx = lambda x: [sum(M[i][j] * x[j] for j in range(3)) for i in range(3)]
    t = sub(Q[K[0]], Mx(P[K[0]]))
    return M, t

def screw(M, t):
    """angle (deg), unit axis w, point p on the axis nearest the origin, slide s along w."""
    ang = math.acos(max(-1, min(1, (M[0][0] + M[1][1] + M[2][2] - 1) / 2)))
    w = [M[2][1] - M[1][2], M[0][2] - M[2][0], M[1][0] - M[0][1]]
    nw = math.sqrt(dot(w, w))
    if nw < 1e-12: return 0.0, [0, 0, 0], [0, 0, 0], math.sqrt(dot(t, t))
    w = [x / nw for x in w]
    s = dot(t, w); tp = sub(t, [s * x for x in w])
    # p solves (I - M) p = tp in the plane normal to w: p = (tp + cot(ang/2) w x tp) / 2
    p = [(tp[i] + (1 / math.tan(ang / 2)) * cross(w, tp)[i]) / 2 for i in range(3)]
    return math.degrees(ang), w, p, s

def apply(M, t, x): return [sum(M[i][j] * x[j] for j in range(3)) + t[i] for i in range(3)]
def linedist(q, w, p):
    d = sub(q, p); c = cross(d, w); return math.sqrt(dot(c, c))

def analyse(p, q, name):
    k = 0
    while k < min(len(p), len(q)) and p[k] == q[k]: k += 1
    a, b = p[-1], q[-1]
    path = tuple(list(p[k - 1:][::-1]) + list(q[k:]))
    Fr = Frame(a)
    A = Fr.place((a,)); G = {v: x for v, x in Fr.place((a, b)).items()}
    fv = Pt.faces[Pt.shared[(a, b)]]
    ca, cF, cG = mean(list(A.values())), mean([A[v] for v in fv]), mean(list(G.values()))
    g = math.dist(ca, cG); n = unit(sub(cF, ca))
    seq = contract(path)
    T = Fr.place(path)
    M, t = rigid(G, T)
    ang, w, pt, s = screw(M, t)
    disp = sub(apply(M, t, cG), cG)
    dn = dot(disp, n); dacross = math.sqrt(max(0, dot(disp, disp) - dn * dn))
    print("== %s: cycle %d, %d triangles; holonomy %.2f deg, axis.n %+.3f, axis-to-F-centre %.3f, slide %+.3f;"
          " b moves normal %+.3f across %.3f" % (name, len(path), len(seq) - 1, ang, dot(w, n),
          linedist(cF, w, pt) / g, s / g, dn / g, dacross / g))
    tot = [0, 0, 0]; Mc, tc = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0, 0, 0]
    for j in range(len(seq) - 1):
        S0, S1 = seq[j], seq[j + 1]
        P0, P1 = Fr.place(S0), Fr.place(S1)
        Rm, Rt = rigid(P1, {v: P0[v] for v in P1})
        # composition check: H = R_0 o R_1 o ...
        Mc, tc = [[sum(Mc[i][l] * Rm[l][j2] for l in range(3)) for j2 in range(3)] for i in range(3)], \
                 [sum(Mc[i][l] * Rt[l] for l in range(3)) + tc[i] for i in range(3)]
        a2, w2, p2, s2 = screw(Rm, Rt)
        removed = [c for c in S0 if c not in S1] + [c for c in S1 if c not in S0]
        first = [math.radians(a2) * x for x in cross(w2, sub(cG, p2))] if a2 > 1e-6 else [0, 0, 0]
        tot = [x + y for x, y in zip(tot, first)]
        fn = dot(first, n)
        print("   step %d %-14s rot %6.2f  axis.n %+.3f  axis-to-F-centre %.3f  slide %+.4f  first-order push: normal %+.3f across %.3f"
              % (j, str(removed), a2, dot(w2, n) if a2 > 1e-6 else 0, linedist(cF, w2, p2) / g if a2 > 1e-6 else 0,
                 s2 / g, fn / g, math.sqrt(max(0, dot(first, first) - fn * fn)) / g))
    err = max(abs(Mc[i][j] - M[i][j]) for i in range(3) for j in range(3)) + max(abs(tc[i] - t[i]) for i in range(3))
    tn = dot(tot, n)
    print("   composition error %.1e;  first-order sum: normal %+.3f across %.3f  (exact %+.3f / %.3f)"
          % (err, tn / g, math.sqrt(max(0, dot(tot, tot) - tn * tn)) / g, dn / g, dacross / g))


def classes():
    for cls, (cnt, verdict, (p, q)) in PC.classes.items():
        a, b = p[-1], q[-1]; k = 0
        while k < min(len(p), len(q)) and p[k] == q[k]: k += 1
        if b not in ADJ[a] or k == min(len(p), len(q)): continue
        yield p, q, k, True in verdict, tuple(list(p[k - 1:][::-1]) + list(q[k:]))


def screw_of(p, q, path):
    a, b = p[-1], q[-1]
    Fr = Frame(a); A = Fr.place((a,)); G = Fr.place((a, b)); T = Fr.place(path)
    fv = Pt.faces[Pt.shared[(a, b)]]
    ca, cF, cG = mean(list(A.values())), mean([A[v] for v in fv]), mean(list(G.values()))
    g = math.dist(ca, cG); n = unit(sub(cF, ca))
    M, t = rigid(G, T); ang, w, pt, s = screw(M, t)
    disp = sub(apply(M, t, cG), cG); dn = dot(disp, n)
    perp = abs(dot(w, n)) if ang > 1e-6 else float("nan")
    return ang, perp, linedist(cF, w, pt) / g if ang > 1e-6 else float("nan"), s / g, dn / g,         math.sqrt(max(0, dot(disp, disp) - dn * dn)) / g


if __name__ == "__main__":
    rows = []
    for p, q, k, ov, path in classes():
        rows.append((len(path), path, p, q, ov) + screw_of(p, q, path))
    special = [r for r in rows if r[6] > 0.9999]
    print("1. decomposition into edge rotations")
    for r in special:
        analyse(r[2], r[3], "OVERLAP" if r[4] else "%d-cycle" % r[0])
    print()
    print("2. screws of all %d cut-ridge classes; axis perpendicular to F (|axis.n| > 0.9999): %d"
          % (len(rows), len(special)))
    print("   (pure translations: %d)" % sum(r[5] < 1e-6 for r in rows))
    print("   cycle  rot     |axis.n|  r(axis-F)  slide   normal  across  overlap   -- the 12 closest classes")
    for r in sorted(rows, key=lambda r: math.hypot(1 + r[9], r[10]))[:12]:
        print("   %3d  %6.2f   %6.3f    %6.3f   %+6.3f  %+6.3f  %6.3f   %s" % ((r[0],) + r[5:11] + (r[4],)))
    print()
    print("3. exact checks for the classes with a perpendicular axis")
    for r in special:
        L, path, p, q, ov = r[:5]
        a, b = path[0], path[-1]
        U = C.Unfolder(Pt, a)
        A, G, T = U.place((a,)), U.place((a, b)), U.place(path)
        fv = Pt.faces[Pt.shared[(a, b)]]
        n = C.sub(C.centroid([A[v] for v in fv]), C.centroid(list(A.values())))
        vs = Pt.cellV[b]
        fixed = all(C.dot(C.sub(T[v], T[vs[0]]), n) == C.dot(C.sub(G[v], G[vs[0]]), n) for v in vs)
        shift = C.dot(C.sub(T[vs[0]], G[vs[0]]), n) / (2 * C.dot(n, n))     # in glued distances
        cyc = set(path)
        stab = sum(1 for gg in PC.G if {gg[c] for c in cyc} == cyc)
        print("   %-8s cycle %d: linear part fixes n exactly: %s; shift of b along n = %s (%.4f);"
              " symmetries of P keeping the cycle: %d" % ("OVERLAP" if ov else "twin", L, fixed, shift, float(shift), stab))
