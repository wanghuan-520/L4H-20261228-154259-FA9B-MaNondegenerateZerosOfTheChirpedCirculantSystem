# Ma’s fixed consecutive chirps at orders 69, 71, 73 and 75

At order 71, two additional boxes each contain a nondegenerate zero. See the [order-71 verification](n71/n71-audit.md). A [C++17 integer interval verifier](verify-fixed-note.md) independently checks the boxes without Arb. At order 73, both checkers also certify a box with invertible derivative. [Order-73 verification](n73/n73-audit.md) · [Order-75 verification](n75/n75-audit.md)

## Order 69

For `n=69`, the system of Ma’s Conjecture 11 with the frozen chirps `c_i=i` has a nondegenerate real zero. There are 35 independent rows, 34 normalized phases per row, and 595 complex equations, giving a real system of size 1190. The center is stored in `cert_sol_n69.npy` with SHA-256 `333427bda46b2d58ba747e33f588e405b5096af8f6547e78d0dc80e34d661bf6`. The interval box has coordinate radius `10^-9`. The certificate asserts uniqueness inside this box.

The fixed paper is Qiyuan Ma’s Zenodo version 1.1, with title page labeled version 1.0. Its PDF SHA-256 is `f6b592b72b0d3d2fb907b72518860ce4e299da27b4cc83471ec7522c4e6533bc`. Ma’s Theorem 10 and Table 1 certify the preceding range ending at 67. The research team generated the order-69 center with Ma’s unmodified deposited Python solver and seed 0. It converged on trial 0 and reported Krawczyk maximum box displacement `1.462e-12`. The team separately implemented a Banach contraction checker, including its derivative-invertibility bound. It evaluates both the center residual and center derivative by Arb, and uses the global analytic Hessian bound below in place of forming the interval Jacobian. [Fixed paper and code deposit](https://doi.org/10.5281/zenodo.24246318)

### Independent verification bounds

For the retained center `x0` and a floating-point approximate inverse `Y` read as a matrix of exact binary64 values, the new checker obtains the following outward-rounded bounds.

| Quantity | Upper bound |
| --- | ---: |
| `||Y F(x0)||∞` | `1.002e-13` |
| `||I − Y DF(x0)||∞` | `2.637e-11` |
| `||Y||∞` | `11465.310` |
| `sup_X ||I − Y DF(x)||∞` | `4.587e-5` |
| `sup_X ||x − YF(x) − x0||∞` | `1.461e-13` |

The third and fourth bounds use matrix infinity norm, the maximum absolute row sum. For the Fourier transform with coefficient `1/n`, the squared norm of an output row is `1/n` times the squared norm of its input spectrum. Parseval gives `||k_i||₂=1`, `||Dk_i[u]||₂≤||u||∞`, and `||D²k_i[u,v]||₂≤||u||∞||v||∞`. This holds because each derivative multiplies a Fourier entry of modulus one by the folded phase direction, whose modulus is bounded by the direction’s infinity norm. The chirp weights have modulus one. The product rule gives four terms in each complex `D²E_ij[u,v]`. Cauchy–Schwarz bounds each by `||u||∞||v||∞`. Therefore each real and imaginary output component has Hessian norm at most 4. Integrating along the segment from `x0` to `x` yields `||DF(x)−DF(x0)||∞≤4||x−x0||∞`.

With radius `r=10^-9`, the computed strict bound `||I−YDF(x)||∞<1` makes `x ↦ x−YF(x)` a contraction throughout the closed box and proves that the square matrices `Y` and `DF(x)` are invertible. The displacement bound maps the box inside itself. The fixed point of this map satisfies `F=0` and the derivative there is invertible. Complex row outputs are represented by their real and imaginary parts, matching the real derivative in the frozen Lean target. This result is a numerical proof with certified arithmetic. A Lean realization of the interval operations and the analytic bound is pending.

### Reproduce

Use Python 3.9.6, NumPy 1.26.4, SciPy 1.13.1 and python-flint 0.6.0, with one OpenBLAS thread. The exact stored binary64 center removes solver reproducibility from the certificate requirement.

```sh
OPENBLAS_NUM_THREADS=1 python verify-n69-independent.py cert_sol_n69.npy
```

The author’s deposited script can independently generate and verify the center. In a separate directory, extract the source ZIP from the fixed Zenodo record and run the following from its parent directory with the same package versions.

```sh
cd sym-unitary-code
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python certify.py 69 0
```

Archive ZIP SHA-256 is `e081f031a15c27d84b058c20400817dbc48d13b0eccf15f288c0f8aa3101759d`. The independent checker also passed on Ma’s archived n=67 center. The original text, verifier, and generated center in this directory are contributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Ma’s deposited source code is available from the cited archive. A negative control moving one coordinate of the n=69 center by `10^-6` failed the displacement condition, with computed bound greater than `10^-6` for the radius-`10^-9` box. [New checker](verify-n69-independent.py) · [Order 69 independent log](coordinator-replay.log) · [Author-code replay log](n69-deposit-search.log)

## Public progress audit

The Lean4Human catalogue lists FA9B as unproved and the repository’s full four-row issue/PR index ends without a next page. It includes the admission PR, partial exact results in dimensions 3 and 5, and the quantitative near-pure-chirp obstruction. [FA9B issue and PR index](https://github.com/lean4human/L4H-20261228-154259-FA9B-MaNondegenerateZerosOfTheChirpedCirculantSystem/issues)

The team checked subsequent public work on symmetric unitary bases. BrightBurrow v1.1.0 credits Ma’s consecutive-chirp certification up to 67 and obtains basis constructions by a two-matrix reduction, conference matrices and Hadamard families. The OMA proof PR 161178 claims all dimensions via several basis constructions, including reduced finite contraction checks. Qian’s later all-order basis report uses finite-field and reduced composite certificates. At its pinned commit the certificate tree is untruncated, and the root inventory has no order-69 root. The separate trureturing order-69 endpoint uses a 63-coordinate problem with repeated chirps as detailed in the previous audit. These checked results do not establish the root with consecutive chirps and bijective full derivative. [BrightBurrow v1.1.0](https://doi.org/10.5281/zenodo.25539290) · [OMA PR 161178](https://github.com/lefttosolve2/open-math-agents/pull/161178) · [Qian published report](https://github.com/OpenRSI-Foundation/physics-commons/issues/5987) · [Qian pinned source](https://github.com/QingyunQian/OpenProblemHunter/tree/fd76adb6973654ea47f3289d8e96b0be14c5e463/problems/PC-090296-werner-holevo-all-odd) · [Trureturing order-69 endpoint](https://github.com/the-omega-institute/trureturing/blob/f756fd7a6fd9869b09ad875b9114a42b6a8d663d/D5/S3/Quantum/QuantumChannels/WernerHolevo/Chirped69BasisEndpoint.lean#L158)

The exact quoted `chirped circulant` and archive ID queries returned 5 and 3 combined GitHub issues/PRs respectively. Both fit on one page. The remaining returned items concerned the case n=3, catalogue duplicate references, or other basis and rank objectives. Six additional arXiv queries completed. These literature checks found no earlier certificate for the same fixed system at orders 69 and 71. [Search scope and source](n71/arxiv-search-coverage.md)

## Lean verification of the analytic implication

`exists_nondegenerate_of_center_bounds` derives a nondegenerate zero from the central residual, the derivative defect, a Lipschitz bound on the derivative, and the box radius. The proof uses the Banach fixed-point theorem and linear algebra in finite dimension. Lean 4.35.0 and the kernel checker replayed both declarations. The numerical inequalities and the specific Hessian bound are supplied by the separate executable and written arguments above. [Lean source](Contraction.lean) · [Kernel replay](contraction-lean.log)
