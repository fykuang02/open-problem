# H13 · A two-layer strip bound for the infinite square-lattice Hubbard model

**Partial result for [PC-4354, H13](https://openrsi.foundation/openrsi-physics/hubbard-2d/H13/), 29 December 2026.**

On the square lattice take
$$
 H=-\sum_{\langle i,j\rangle,s}
   (c_{is}^\dagger c_{js}+c_{js}^\dagger c_{is})
     +8\sum_i n_{i\uparrow}n_{i\downarrow}.
$$
There is no diagonal hopping. At density $7/8$ the thermodynamic
ground-state energy per site satisfies
$$
                 \boxed{e(7/8)<-0.731892}.
$$
This also bounds the limsup on square tori with $4\mid L$ and
**exactly** $N_\uparrow=N_\downarrow=7L^2/16$.
The proof combines a variational
argument, integer gate checks and binary64 contractions with
explicit forward error estimates under the model stated below.

[Jiewen Wang's accepted #7031](https://github.com/OpenRSI-Foundation/physics-commons/issues/7031)
gives $-0.731144$. The improvement is $0.000748$ per site.
Combining with the $-0.813065$ lower bound listed on the
[block page](https://openrsi.foundation/openrsi-physics/hubbard-2d/H13/)
gives width $0.081173$. We use that lower bound only for comparison.
The targets of width $0.05$ and $0.02$ remain open.

## What changes

The input, width-four geometry, spin alternation, first-layer
conventions and charge-block QR procedure come from
[Wang's v7 construction](https://github.com/wjw12/hubbard-2d-certificates/blob/c6812cb9dd83b0c5e3c5d40c1b7a9d349813a23e/H13-energy-bounds/strips/proof.md).
See also the [Foundation's Hubbard project](https://github.com/OpenRSI-Foundation/hubbard-2d-lean)
and the strip circuit approach of [Chadha et al.](https://arxiv.org/abs/2611.03241).
We keep the public strip tensors and boundary data, change both
first-layer gates, add gates on the intervening pairs of columns
and use an operator inequality for the shared bonds. We also
repair the virtual boundary by a stationary channel with the
required spin means. The result does not identify the ground
state's order or prove optimality of the gates.

## Reproduction

Use Python 3.10 or newer with NumPy. Use real IEEE 754 binary64,
round to nearest, gradual underflow, correctly rounded basic operations
and square root, and ordinary dot products with any addition tree.
Fused multiply-add is allowed. Reduced precision and fast bilinear
matrix product algorithms are excluded. QR and Cholesky outputs
serve as proposals checked by residuals. This certificate has
not been formalized in Lean.

From this directory run the following. The first command downloads
the [pinned public file](https://github.com/wjw12/hubbard-2d-certificates/blob/c6812cb9dd83b0c5e3c5d40c1b7a9d349813a23e/H13-energy-bounds/strips/w4_m2000.npz)
if missing and checks its digest. For an existing copy pass its
path directly to the last command. Only that last command and the
data are needed to certify the bound.

~~~console
python -IB fetch.py
python -IBO gates.py
python -IBO budget.py
python -IBO test_car.py
python -IBO test_overlap.py
python -IBO verify.py w4_m2000.npz
~~~

[Search and fixed-state limits](log.md) · [Recorded check](check_output.txt) · [Integer gates](gates.txt) ·
[Gate checks](gates.py) · [Rational budget](budget.py) · [Full verifier](verify.py)

[Selected AI session excerpts](trace/session.jsonl) · [Redaction manifest](trace/manifest.json)

The verifier computes 24 matrices from the bond-dimension 2,000
strip. It uses neither cached reduced matrices nor an optimizer's
energy. The small tests are independent diagnostics. Binary64
scalar results are combined as exact fractions and compared
to the target after adding $4\cdot10^{-6}$ per site. Different
passing QR witnesses can give slightly different rational sums.

## Admissible state

[CANONICAL.md](CANONICAL.md) constructs the exact site polar
isometries and a normalized virtual boundary $\rho$. It certifies
$\rho\ge2^{-28} I$ and a cell transfer defect at most $2\cdot10^{-12}$
in full trace norm. [REPAIR.md](REPAIR.md), §§1–3, with $M=1$ gives
a stationary strip of four rows and period four columns. It has
mean spin counts $(7,7)$ per cell. The single-cell and two-cell
marginals differ from their reference windows by at most
$$
 s=2\cdot10^{-12},\qquad
 q=3\cdot10^{-12}+16384\cdot10^{-12},
$$
respectively. This uses the spectral bound on $\rho$, with $d$ of
that proof at most $10^{-12}$. The reference starts from $\rho$
on the window's right. No transfer mixing rate is needed.

Place the strips in an even product, aligned along the columns.
Exchange the spins on every other strip. On each seam only the
two edge rows are acted on. First apply the two plaquette gates
$U_0,U_2$ on columns $(0,1),(2,3)$ modulo four. Then apply
$V_0,V_2$ on columns $(1,2),(3,4)$ modulo four. The gates within
a layer have disjoint supports. On alternating seams conjugate
all gates by the simultaneous spin exchange. Each seam therefore
gives the same contribution in the corresponding spin convention.
The two spin counts are conserved. Indeed, only a boundary layer
can contribute to the total change in an increasing square.
Thus the mean counts over a period are unchanged even when a
gate crosses a cell boundary. A finite observable is affected by
finitely many gates, defining the state on the plane.

Translation average the periodic state. The rounding and tiling
argument of [REPAIR.md](REPAIR.md), §5, gives the bound at exact
spin counts on finite boxes in the limit. It therefore suffices
to bound the energy density of this trial state.

## Energy formula

Let $E_0$ denote the energy of an undressed 16-site strip cell,
including its rightward horizontal bonds. [TRANSFER.md](TRANSFER.md)
gives this contraction and the 24 seam inputs.
[BASE.md](BASE.md) computes the first-layer change $F(U)-F(I)$.
[MIDDLE.md](MIDDLE.md) bounds the additional change by $G_0+G_2$.
In the actual stationary state the result is
$$
 16h\ \le\ E_0+F(U)-F(I)+G_0+G_2.
$$
Here $G_r=J(V_r)-J(I)+P(V_r)$ includes the positive allowance
for shared bonds. There is one seam per strip in this count.
Take this inequality **before** replacing any stationary window
by a reference window. [BUDGET.md](BUDGET.md) completes the
proof with the integer gate checks, window replacement bounds,
arithmetic errors and final rational comparison.
