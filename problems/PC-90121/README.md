# PC-90121 · A speed limit from all opposite-sublattice vacancies

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial lower bounds for [the Rydberg GHZ control problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090121/), complementing [the schedules in #2081](https://github.com/OpenRSI-Foundation/physics-commons/issues/2081). For the entire allowed class of controls I obtain
$$ T_4\ge2.40551928,\qquad T_6\ge2.44230968,\qquad T_8\ge2.44429502,\qquad
 T_{\rm sum}\ge7.29212398 . $$
The bounds apply even with arbitrary diagonal driving. They leave a substantial gap to the reported 51.967082 upper bound. No new pulse schedule or optimality is claimed.

## From transfer to a speed envelope

Set $q=N/2$. In a computational basis string with $i,j$ excited atoms on the two sublattices define the diagonal observable
$$ V=(q-i)(q-j)/q^2. $$
This is the average indicator for a pair with one site on each sublattice to be empty. It starts at one, has spectrum in $[0,1]$, and annihilates both target words. Thus $p=\langle V\rangle$ ends at most at $1-F$ when fidelity is at least $F$.

The diagonal interactions and detuning commute with $V$. For a unit transverse drive the derivative is the expectation of $i[\sum X_\ell/2,V]$ up to a diagonal conjugation absorbing the common phase. Its matrix elements in modulus are $K_{xy}=|V_x-V_y|/2$ for nearest neighbors of the Boolean cube, zero otherwise. For any real $r$,
$$ |\dot p|\le\Omega(t)\,[\lambda_{\max}(K-rV)+rp]. $$
Indeed replace all amplitudes by their absolute values and use the Rayleigh quotient. This bound on any state does not assume separate sublattice permutation symmetries of the actual dynamics. It improves on considering just one opposite pair, for which the empty-state amplitude alone yields $T\ge\sqrt2\arcsin\sqrt F$.

## Integer verification

For $r=k/10$, $-180\le k\le180$, take the largest eigenvalue upper bound via a strictly positive test vector constant on each sublattice-count class. The row sums on class $(i,j)$ couple to $i\pm1,j$ with multiplicities $q-i,i$ and to $i,j\pm1$ with multiplicities $q-j,j$. The full-full class is isolated and contributes zero. For all other classes, let $M$ be the quotient of $2q^2K$ and $v=q^2V$. For positive integer $x$ the upper bound is
$$ b_k=\max\left(0,\max_a\frac{5(Mx)_a-k v_a x_a}{10 q^2 x_a}\right). $$
This is a full-space bound by lifting $x$ and using the maximum row sum after positive diagonal similarity and a scalar shift. The floating-point eigensolver only chooses the vector. All ratios, roundings toward an upper bound, and integrations toward a lower bound are exact.

For each bin of width $10^{-4}$ in $[1-F,1]$ minimize over the lines their **maximum** on that bin. Call the result $u_i$. At drive cap one, traversal of this bin costs at least $10^{-4}/u_i$ even if $p$ has reversals. Sum after rounding each time down to $10^{-8}$. At eight sites the robust average also implies $F(0.98\Omega)\ge0.99$ so that this lower bound at fidelity 0.99 can be divided by 0.98. Here the nominal bound is stronger.

Run `python -I -B check.py` with NumPy. [Code](check.py) · [certified integer results](check.txt).

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
