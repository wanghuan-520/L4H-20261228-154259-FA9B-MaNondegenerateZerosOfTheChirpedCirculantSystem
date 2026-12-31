"""Independent Arb certificate for Ma's consecutive-chirp system at odd order.

Run: python verify-n69-independent.py path/to/center.npy
The only floating-point calculation is the choice of preconditioner Y.
Exact binary64 centers and Y entries are converted to Arb point balls.
"""
from pathlib import Path
import sys
import time

import numpy as np
from flint import acb, arb, arb_mat, ctx

path = Path(sys.argv[1])
phase = np.load(path, allow_pickle=False)
assert phase.ndim == 1 and np.isfinite(phase).all()
size = phase.size
m = int((1 + np.sqrt(1 + 4 * size)) / 2)
h = m - 1
n = 2 * h + 1
assert m * h == size and n >= 3
ctx.prec = 128
started = time.monotonic()

# Combine the two nonzero Fourier frequencies belonging to each even phase.
powers = [acb(arb(2 * s) / n).exp_pi_i() for s in range(n)]
cosines = [[(powers[(r * d) % n] + powers[(-r * d) % n]) / n
            for d in range(n)] for r in range(1, m)]
z = [[acb(0, arb(float(phase[i * h + r]))).exp() for r in range(h)]
     for i in range(m)]
partial = [[[acb(0, 1) * z[i][r] * cosines[r][d] for d in range(n)]
            for r in range(h)] for i in range(m)]
kernels = [[acb(arb(1) / n) + sum((z[i][r] * cosines[r][d]
           for r in range(h)), acb(0)) for d in range(n)] for i in range(m)]

F = []
J = []
zero = arb(0)
for i in range(m):
    for j in range(i + 1, m):
        weights = [powers[((i - j) * m * d * d) % n] for d in range(n)]
        left = [weights[d] * kernels[j][d].conjugate() for d in range(n)]
        right = [weights[d] * kernels[i][d] for d in range(n)]
        value = sum((left[d] * kernels[i][d] for d in range(n)), acb(0))
        F.extend(([value.real], [value.imag]))
        row_r, row_i = [zero] * size, [zero] * size
        for r in range(h):
            a = sum((left[d] * partial[i][r][d] for d in range(n)), acb(0))
            b = sum((right[d] * partial[j][r][d].conjugate()
                     for d in range(n)), acb(0))
            row_r[i * h + r], row_i[i * h + r] = a.real, a.imag
            row_r[j * h + r], row_i[j * h + r] = b.real, b.imag
        J.extend((row_r, row_i))

print(f"n={n}, N={size}, evaluated center in {time.monotonic()-started:.2f}s", flush=True)
jacobian_mid = np.array([[float(a.mid()) for a in row] for row in J])
Y = np.linalg.inv(jacobian_mid)
assert np.isfinite(Y).all()
YA = arb_mat([[arb(float(y)) for y in row] for row in Y])
YJ = YA * arb_mat(J)
YF = YA * arb_mat(F)

# For each normalized Fourier row k(theta), Parseval gives ||k||_2=1,
# ||Dk[u]||_2 <= ||u||_inf and ||D^2k[u,v]||_2 <= ||u||_inf ||v||_inf.
# The four terms of D^2E_ij and Cauchy-Schwarz bound each real output
# by 4*||u||_inf*||v||_inf, uniformly over the real phase space.
radius = arb(1) / 10**9
center_shift = max(YF[i, 0].abs_upper() for i in range(size))
row_error = max(sum(((arb(int(i == j)) - YJ[i, j]).abs_upper()
                     for j in range(size)), zero).upper() for i in range(size))
preconditioner = max(sum((arb(float(a)).abs_upper() for a in row), zero).upper()
                     for row in Y)
contraction = (row_error + 4 * preconditioner * radius).upper()
displacement = (center_shift + contraction * radius).upper()
print(f"||YF(center)||_inf <= {center_shift}")
print(f"||I-YJ(center)||_inf <= {row_error}")
print(f"||Y||_inf <= {preconditioner}")
print(f"contraction <= {contraction}")
print(f"sup displacement <= {displacement}, target radius {radius}")
assert contraction < 1
assert displacement < radius
print("CERTIFIED: unique zero in box and nonsingular derivative throughout it")
