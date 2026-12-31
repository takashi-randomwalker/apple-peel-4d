# Unfolding Polyhedra and Regular 4-Polytopes

Code and data for two papers by T. Yoshino on unfolding the regular convex
4-polytopes (and, for the first, 3D polyhedra) into nets:

1. **Apple-peel unfolding** (with S. Chaidee): a greedy rule orders the faces
   (cells) in a spiral or zonal path, which is then unfolded.
   Mathematica, in `src/peel3d/` and `src/peel4d/`.
2. **BFS ridge unfoldings of the regular 4-polytopes**: which breadth-first
   spanning trees of the cell-adjacency graph give a net, decided in exact
   arithmetic. Plain Python, in `src/certify/`.

> **Errata (2026-11-16).** Earlier results published here on *face-rotation
> BFS nets* (the 120-cell, the uniform 4-polytopes, and a draft paper) came
> from a floating-point test with two bugs. See [ERRATA.md](ERRATA.md). The
> exact results in `src/certify/` replace them. The apple-peel results are
> not affected.

## 1. Apple-peel unfolding

Two selection rules: **RS** (spiral; minimum signed determinant) and
**RZ** (zonal; maximum coordinate along the peeling axis). Both are
rotation-equivariant, so starting pairs related by a symmetry give
congruent results, and results are reported per orbit of starting pairs.

| Object | RZ | RS |
|---|---|---|
| 5 Platonic solids | every pair completes | every pair completes |
| 13 Archimedean solids | 3 complete from every orbit, 3 from some, 7 from none | see the paper |
| 5-, 8-, 24-cell | every pair (20, 48, 192) | every pair |
| 16-cell | every pair (64) | none |
| 120-cell | every pair (1,440), but every unfolding overlaps | none |
| 600-cell | none (0/2,400) | none |

Every complete RZ ordering of the 5-, 8-, 16- and 24-cell unfolds to a net
(324 in all).

```mathematica
(* 3D *)
Get["src/peel3d/peeling3DLoxo.m"];
{vers, faces} = p3lExtractPolyhedron["Dodecahedron"];
result = p3lRunAll[vers, faces, "maxz"];   (* RZ; "maxphi" for RS *)
```

```bash
# 4D: all six polytopes, both rules, with and without fallback
wolframscript -file src/peel4d/run4DGlobal_v5.wls
wolframscript -file src/peel4d/check_equivariance_4d.wls
wolframscript -file src/peel4d/check_nets_v5.wls
```

`src/peel4d/peeling4Df5.m` is the current 4D algorithm. `peeling4Df4.m` is
kept for the record: its tie-break was not rotation-invariant, which gave
20/64 for the 16-cell in earlier versions.

## 2. BFS ridge unfoldings (exact)

`src/certify/` decides, in rational arithmetic and in Q(√5), whether BFS
trees give nets: every BFS tree of the 5-, 8-, 16-, 24- and 600-cell does;
for the 120-cell a BFS tree gives a net if and only if it contains no
"straight" 7-cycle. Python 3, standard library only. See
[src/certify/README.md](src/certify/README.md) for the claims, the scripts
and their run times, for example

```bash
cd src/certify
python3 -I certify_bfs_exact.py 24      # every BFS tree of the 24-cell, all roots (17 s)
python3 -I all_bfs.py 120               # every BFS tree of the 120-cell (53 min, 7 processes)
```

Certificates and run logs are in `data/certify/`.

## Data

| Folder | Contents |
|---|---|
| `_4DData/` | the six regular 4-polytopes (`f5.m` … `f600.m`) |
| `_4DData_uniform/` | the 64 convex uniform 4-polytopes |
| `STLs_v5/` | the 324 apple-peel nets (RZ), with `manifest.csv` |
| `face_rotation_nets/` | a BFS net of each regular 4-polytope (root cell 1) |
| `uniform_nets/` | BFS nets of the uniform 4-polytopes (see its README and ERRATA.md) |
| `data/certify/` | exact certificates and logs for `src/certify/` |

`STLs_v4/` holds the 280 nets of the earlier apple-peel version.

## References

- T. Yoshino, S. Chaidee. Apple-peel unfolding in three and four
  dimensions: Spiral and zonal selection rules. arXiv:2605.30373.
- T. Yoshino, S. Chaidee. Apple peel unfolding of Archimedean and Catalan
  solids. arXiv:2604.16204.
- T. Yoshino. BFS ridge unfoldings of the regular 4-polytopes: an exact
  characterization. In preparation.

## License

MIT License. See [LICENSE](LICENSE).
