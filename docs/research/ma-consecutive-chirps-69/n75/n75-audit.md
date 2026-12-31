# Fixed consecutive chirps at order 75

For Ma’s fixed consecutive-chirp system, \(n=75\) gives \(h=37\), with 38 rows indexed by \(0\le i\le37\), chirp \(c_i=i\), and 37 normalized phases per row. There are 1406 real coordinates and 703 complex equations. [Ma’s fixed paper and code](https://doi.org/10.5281/zenodo.24246318)

The numerical search uses Ma’s deposited equations. The warm start pads the certified order-73 center with seeded phases. The independent checker reconstructs the Fourier kernels and the exact center residual and derivative in Arb. The Parseval bound on the bilinear Hessian holds uniformly on real phase space and controls the derivative throughout a closed box. [Derivative bound and proof](../README.md)

The warm-start search found a center on trial 1 after 65 function evaluations. Trial 0 terminated at maximum residual \(1.352\times10^{-5}\). On the successful trial the maximum residual before three Newton updates was \(1.270\times10^{-15}\). Two concurrent searches from fresh seeds 0 and 1 were stopped once interval verification succeeded. [Search log](n75-start.log)

The final center `n75-neighbor-center.npy` has SHA-256 `f3db5e672d25b035f308883fa77f6e743efca5de9c1d7de0519b5b827e5575a3`. The independent verification on the closed box of radius \(10^{-9}\) gave the following upper bounds (rounded upward).

| Quantity | Upper bound |
| --- | ---: |
| `||YF(center)||∞` | `4.629e-14` |
| `||I−YDF(center)||∞` | `3.009e-11` |
| `||Y||∞` | `12586.710` |
| Contraction | `5.035e-5` |
| Maximum displacement relative to the center | `9.664e-14` |

Since the contraction constant is below one and the displacement is strictly below the radius, the box contains a unique zero and the real Jacobian is nonsingular throughout. The certificate uses rigorous ball arithmetic with the written Hessian estimate. Lean formalization is pending. [Verification log](coordinator-arb.log)

Reproduce from this directory using Python 3.9.6, NumPy 1.26.4 and python-flint 0.6.0.

```sh
OPENBLAS_NUM_THREADS=1 python ../verify-n69-independent.py n75-neighbor-center.npy
```

To regenerate the center, use SciPy 1.13.1 and run `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python n75-neighbor-start.py` with the order-73 center and Ma’s solver as shipped.

The independent C++ interval checker also verified the same box. [Replay log](coordinator-fixed.log) · [Integer bounds and replay command](verify-fixed-n75-note.md). Original contributions are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
