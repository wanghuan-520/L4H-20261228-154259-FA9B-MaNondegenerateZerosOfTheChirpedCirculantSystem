# Integer interval extension through order 75

The verifier accepts at most 37 free phases for each of 38 chirp rows, giving 1406 real coordinates. The revised source is `../verify-fixed.cpp`. The analytic argument remains the uniform Hessian bound 4 derived by Parseval and the real phase product rule. [Hessian bound](../../fa9b-ma-dec29/fa9b-n69-audit.md)

## Arithmetic limits

- The compile-time assertions check the largest augmented inverse array size, the phase-by-order array size and the unreduced chirp exponent against signed `int`. At the cap the corresponding expression bounds are 3,953,672, 105,450 and 23,305,856. The smaller array and loop indices are covered by these same bounds.
- For decoded phases, the 53-bit significand is shifted by at most 53 places, giving magnitude below `2^106`. For the Machin enclosure, `2^96 < pi_half.lo ≤ pi_half.hi < 2^97`, as follows from the arctangent bounds. The absolute rounded quarter-turn count is at most 1024, so the products used to reduce a phase have magnitude below `2^107`, and the enclosing differences are below `2^108`. The phase reduction to the Taylor argument checks the scaled ([-1,1]) domain, while checked endpoint narrowing catches enclosures outside signed 64-bit range. Each endpoint multiplication in the basic interval evaluator combines two signed 64-bit operands into signed 128-bit arithmetic. Their product has magnitude at most `2^126`.
- The conversion from the floating-point approximate inverse rejects nonfinite entries and magnitudes at least `2^14` before scaling by `2^40`. Each integer entry has magnitude at most `2^54`. With 1406 entries, the row norm sum before its explicit guard is at most `1406 × 2^54 < 2^65`. After the row guard `2^60` and the evaluated endpoint guard `2^62`, each residual or Jacobian product accumulation has magnitude at most `2^122`. Each row-error term is at most `2^122+2^101`; the preceding error-row guard bounds its previous sum by `2^125`. The sum remains below the signed 128-bit maximum. The final rescaling divides these bounds by `2^51`. The inverse norm is separately rescaled by `2^10`, so the factor of four in the Hessian update also fits.

## Reproduction

```sh
clang++ -O3 -std=c++17 -Wall -Wextra -Werror -fsanitize=undefined \
  -fno-sanitize-recover=all ../verify-fixed.cpp -o verify-fixed-ubsan
./verify-fixed-ubsan n75-neighbor-center.npy
```

The run passed with no UBSan diagnostics. The contraction numerator is 56,686,148,686 and the displacement numerator is 69,843. All output bounds are integer numerators over `2^50`. The binary64 inverse proposal does not participate in interval acceptance except through its rounded dyadic coefficients, so a different valid proposal can yield different numerators. [Integer replay log](coordinator-fixed.log)
