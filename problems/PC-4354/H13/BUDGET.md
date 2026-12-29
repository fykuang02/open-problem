# From the gate file to the energy bound

All errors here are per 16-site cell until the final division.
First compare with the exact reference windows of
[the main proof](README.md), then with the numerical strip
matrices and raw gates, then with their rounded evaluation.
Use separate triangle inequalities for the displayed terms.
The windows for different terms need not be consistent marginals.

## Integer checks

Each gate has 256 basis states and 25 charge sectors. For each
of $U_0,U_2,V_0,V_2$ in order, [the witness](gates.txt) has
256 rows. Each row lists entries whose column has the same two
spin counts as the row, in increasing column order. All others
are zero. Divide by $2^{46}$. The first two gates use row order
as in [BASE.md](BASE.md), the last two use column order as in
[MIDDLE.md](MIDDLE.md). For each raw gate $g$, [gates.py](gates.py)
checks by integer absolute row sums that
$$
 \|g^\top g-I\|<d_g=10^{-10},\qquad
 \|g-I\|\le 0.14\quad\text{for the last two gates}.
$$
For the second check apply the row sum test to
$(g-I)^\top(g-I)$. Both tested matrices are symmetric.
The exact gates are the polar factors, within $d_g$ of the
raw gates in operator norm by singular values. Their spin
selection is exact. Raw entries are exactly representable.
Put $a=1+d_g$. For a central annihilator $c$ and either the raw
or polar second gate, $\|V^\top cV-c\|\le(1+a)(0.14+d_g)<0.30$.

## State replacement

In $E_0$ the sum of operator norms is bounded by
$16\cdot8+28\cdot2=184$. Only four horizontal bonds cross
into the next cell. For each $F$ the sum is at most
$8\cdot8+20\cdot2=104$, with two horizontal bonds across cells.
A spin-summed bond has norm at most two. There are two strips
in each seam calculation and trace distances add.

In each $J$ the center has norm at most 40. For the eight exterior
bonds count both directions and both spins separately, giving 32
more. In $J(V)-J(I)$ the norm bound is $72\cdot0.30$ by telescoping
the central conjugation. The penalty adds at most $9\cdot0.30^2$.
Write $L=72\cdot0.30+9\cdot0.30^2$. Every term for origin 0 fits into
one cell per strip, and every term for origin 2 fits into two.
A common reference for each of these four-column windows is used
even when an individual observable has smaller support. With $s,q$
from the main proof the state replacement error is thus at most
$$
 S=(184+4\cdot104)s+(8+4\cdot4)q+2L(s+q).
$$
For $F$ and $E_0$ the crossing terms have even been included in
the single-cell allowance as well as the two-cell one.

## Input replacement

By [ROUNDING.md](ROUNDING.md) and [TRANSFER.md](TRANSFER.md),
each of the 24 matrices has trace error at most
$\delta=8.5\cdot10^{-8}$ and trace norm at most $t_0=1+\delta$.
A product of two changes by at most $z=2\delta+\delta^2$.
Each $F$ term pairs such a product with a dressed Hamiltonian
term, up to signed Fock permutations. The real symmetric input
matrices for $F$ let us combine both hop directions here.
Changing gates at fixed exact strip inputs costs at most
$6a^5d_g$ times the term norm, since at most four gate factors
occur. Then change the strip inputs with raw gates. Thus the two
$F$ values together cost at most
$$
 208(a^6 z+6a^5d_g).
$$
For a single $G_r$, first change the strip inputs with the
exact gates. This costs $Lz$ by the same trace duality, also
for each directed term with one creator. Then change the gates.
There are at most six factors in each $J$ monomial. Each penalty
expands into four terms of at most eight factors, including the
two first-layer gates and their transposes. The per-origin input
allowance is therefore
$$
 B=Lz+(144\cdot6+9\cdot32)a^7d_g t_0^2.
$$

## Arithmetic and conclusion

The bare cell costs at most $6.27\cdot10^{-8}$.
On fixed inputs each $F$ costs $3.8\cdot10^{-7}$, each $J$
costs $2.4\cdot10^{-6}$ and each $P$ costs $5\cdot10^{-7}$.
The respective proofs are in [ROUNDING.md](ROUNDING.md),
[BASE.md](BASE.md) and [MIDDLE.md](MIDDLE.md). All subsequent
combinations use exact fractions. The full per-site error bound is
$$
 \frac{S+208(a^6 z+6a^5d_g)+2B+
 6.27\cdot10^{-8}+2\cdot3.8\cdot10^{-7}
 +2(2\cdot2.4\cdot10^{-6}+5\cdot10^{-7})}{16}
 <4\cdot10^{-6}.
$$
The [rational budget checks](budget.py) and [recorded run](check_output.txt)
give the comparison
$$
 e(7/8)\le
 -\frac{2592211747499814368173}{3541774862152233910272}
 +\frac{1}{250000}
 < -\frac{731892}{1000000}.
$$
The first fraction is the sum for the recorded binary64 witness.
The final test uses the sum recomputed in each run.
