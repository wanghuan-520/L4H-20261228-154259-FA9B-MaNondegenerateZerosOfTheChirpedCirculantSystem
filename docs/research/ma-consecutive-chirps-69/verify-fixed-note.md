# Integer interval replay at orders 69 and 71

The independent replay uses a C++17 compiler with signed 128-bit integers, such as Clang or GCC. It has no third-party library dependencies. The tested compiler was Apple Clang. The input SHA-256 values are listed below.

```sh
clang++ -O3 -std=c++17 -Wall -Wextra -Werror \
  -fsanitize=undefined -fno-sanitize-recover=all verify-fixed.cpp -o verify-fixed
./verify-fixed cert_sol_n69.npy
./verify-fixed n71/cert_sol_n71.npy
```

The checker decodes the binary64 phase values into outward integer intervals scaled by (2^{61}). For the roots of unity it applies Machin's identity (pi/16=arctan(1/5)-arctan(1/239)/4), using 24 terms and an alternating remainder at most (5^{-49}/49<2^{-61}) in each arctangent. It evaluates the degree-20 Taylor polynomial for (e^{it}) on (|t|le1), adding a symmetric interval of radius (2^{-61}) to both coordinates since the tail has modulus at most (2/21!<2^{-61}). Repeated squaring recovers the intended exponentials. Signed integer floor and ceiling enclose every multiplication and division. The only binary64 computation proposes the preconditioner (Y). The acceptance tests use its dyadic entries with denominator (2^{40}) by exact integer products against the enclosed residual and derivative. Checked endpoint conversions and explicit matrix row bounds keep the integer calculations in range.

The Fourier coordinates (r) and (n-r) have the same phase, so their combined coefficient is (2cos(2pi rd/n)/n). Chirp powers are reduced modulo (n), using (exp(2pi i/n)^n=1). The two complex derivative blocks follow by multiplying the affected phase term by (i) and conjugating when differentiating the second kernel. This evaluates the real and imaginary coordinates of the frozen target in pair order.

With matrix infinity norm and (x_0) the stored center, the upper bounds below have common denominator (2^{50}=1125899906842624).

| Quantity | Order 69 upper numerator | Order 71 upper numerator |
| --- | ---: | ---: |
| \(\|YF(x_0)\|_\infty\) | 61825 | 141777 |
| \(\|I-YDF(x_0)\|_\infty\) | 560373 | 1231236 |
| \(\|Y\|_\infty\) | 12908790433754507264 | 28467062370943396864 |
| \(\sup_X\|I-YDF(x)\|_\infty\) | 51635722109 | 113869480720 |
| \(\sup_X\|x-YF(x)-x_0\|_\infty\) | 61877 | 141891 |

The last two rows use the uniform Hessian bound (4), as proved in the Arb audit by the normalized Fourier transform, the product rule, and Cauchy–Schwarz. The contraction factor is below 1 and the displacement is below (10^{-9}). The contraction mapping theorem yields a unique root in the closed box, and the Neumann criterion gives invertibility of (YDF(x)) and hence of both square factors throughout the box. This is an executable integer interval check with a written analytic argument. Its bounds may vary with the floating-point proposal for (Y).

A negative control increases the first stored binary64 phase by (10^{-6}) and retains the other 1189 entries. The checker rejects its radius-(10^{-9}) box by the displacement criterion. The archived order-7 center passes.

## Inputs

| File | SHA-256 |
| --- | --- |
| `cert_sol_n69.npy` | `333427bda46b2d58ba747e33f588e405b5096af8f6547e78d0dc80e34d661bf6` |
| `cert_sol_n71.npy` | `3594be4c08c124f96261aa3c91df142eef32ad565ba01c2a617fc2614848966b` |
