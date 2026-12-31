# Fixed consecutive chirps at order 71

The fixed consecutive-chirp system in Ma’s Conjecture 11 has a nondegenerate real zero at order 71. In the frozen system, `h=35`, the 36 chirps are `c_i=i` for `0≤i≤35`, and the system has 1260 real phases and 630 complex pair equations. The stored binary64 center has SHA-256 `3594be4c08c124f96261aa3c91df142eef32ad565ba01c2a617fc2614848966b`. Ma’s unmodified archived `certify.py 71 1` converged on trial 0 in Python 3.9.6, NumPy 1.26.4, SciPy 1.13.1 and python-flint 0.6.0. The computed float residual was `7.49e-15` and the script's Krawczyk enclosure of the radius-`1e-9` box reported maximum displacement `3.084e-12`. [Ma’s fixed paper and code](https://doi.org/10.5281/zenodo.24246318) · [Author-code replay](n71-seed1-search.log)

The independent Arb verifier, previously used for orders 67 and 69, also passed. It recomputes the phase kernels, residual and Jacobian at the stored center and employs the global Parseval bound `4` for the bilinear real Hessian. Its upper bounds, rounded upward here, are

| Quantity | Upper bound |
| --- | ---: |
| `||YF(x₀)||∞` | `6.939e-14` |
| `||I−YDF(x₀)||∞` | `4.799e-11` |
| `||Y||∞` | `25283.831` |
| `sup_X ||I−YDF(x)||∞` | `1.012e-4` |
| `sup_X ||x−YF(x)−x₀||∞` | `1.706e-13` |

The second-to-last bound is below one and the final bound is below the box radius. Consequently the box contains a unique zero of the original normalized system. The real Jacobian is invertible at every point of the box. This follows from the Neumann-series criterion for `YDF(x)` and the fact that the system is square. The seed-0 search was stopped after both checks passed on seed 1. A separate warm start from order 69 converged in 108 evaluations and produced a second center, SHA-256 `691c3862bb6b2413be94e627dcd3ebc5b4922751209330f0ec2b193929f4ab30`. Its independent certificate gives contraction at most `3.558e-5` and displacement at most `6.495e-14`. Both certificates use radius `1e-9`. [Derivative bound and proof](../README.md) · [Independent replay](cert_sol_n71-replay.log) · [Warm-start replay](n71-neighbor-center-replay.log)

Run from this directory.

```sh
OPENBLAS_NUM_THREADS=1 python ../verify-n69-independent.py cert_sol_n71.npy
```

This check uses certified ball arithmetic with a written derivative bound. Lean formalization of the interval certificate remains pending. The completed supplementary arXiv search found no earlier certificate for the same fixed system at order 69 or 71 within its scope. [arXiv query and source audit](arxiv-search-coverage.md)

Both boxes also passed the [integer interval check](../verify-fixed-note.md). The [seed-1 replay](coordinator-fixed-final.log) and [warm-start replay](neighbor-fixed-final.log) give integer outward bounds. The original text and generated data in this directory are contributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
