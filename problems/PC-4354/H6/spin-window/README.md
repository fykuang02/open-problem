# H6. Extending a pair-decay bound to a positive range of spin polarizations

Research note for [PC-4354, H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6), 24 December 2026. This is a follow-up to [#5393](https://github.com/OpenRSI-Foundation/physics-commons/issues/5393), [#5449](https://github.com/OpenRSI-Foundation/physics-commons/issues/5449) and Jiewen Wang's [#6249](https://github.com/OpenRSI-Foundation/physics-commons/issues/6249). The last submission was under review at the time of this work.

## Statement and scope

Take the even periodic square lattice, $V=L^2$, and

$$
H=-\sum_{\langle ij\rangle,\sigma}(c_{i\sigma}^\dagger c_{j\sigma}+\mathrm{h.c.})
+8\sum_i n_{i\uparrow}n_{i\downarrow}.
$$

Take nearest-image distance $r=|x-y|$ and

$$
\Delta_x=\frac1{4\sqrt2}\sum_{e=\pm e_1,\pm e_2}\eta_e
(c_{x\uparrow}c_{x+e,\downarrow}-c_{x\downarrow}c_{x+e,\uparrow}),
\quad \eta_{\pm e_1}=1,\quad\eta_{\pm e_2}=-1 .
$$

**Theorem.** For $T\ge T_0=0.24983$ there are constants $C<\infty$, $\epsilon>0$ such that

$$
|\langle\Delta_x^\dagger\Delta_y\rangle|\le C(1+r)^{-0.250125}
$$

in each of the following ensembles.

1. The grand canonical ensemble at any common chemical potential.
2. Fixed total particle count $N$ with all spin projections included.
3. Both counts fixed, with $|N_\uparrow-N_\downarrow|\le\epsilon V$.

The constants are independent of size, separation, temperature and counts in these ranges. The target density $N/V=7/8$ is included. The last range includes every subextensive imbalance for sufficiently large sizes along its sequence. Its positive width is nonconstructive. There is no estimate here for all intermediate spin polarizations at $T=1/4$.

**What is new.** Wang's [v5 proof](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/proof.md) and [balanced supplement](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/balanced.md) give $T\ge1/4$ for the first two ensembles and $|N_\uparrow-N_\downarrow|\le1$ for the third. We add an adjacent-spin partition-function theorem, a modified spin weight, and a small temperature extension by new affine identities using Wang's original data. Even if the temperature extension is omitted, the spin argument still applies with Wang's bounds at $T\ge1/4$. The cost controlled below is the dressed radial observable $Q$. The bound does not imply an upper bound $4/\pi$ for the bare kinetic energy or determine a transition temperature.

**Two independent results.** Sections 1–5 of the [adjacent-spin proof](spin_limit/RATIO.md) do not need the dressed-rotation estimates. A separate [one-spin rotation proof](spin_limit/SATURATION.md) also gives decay with exponent $3/8$ for $T\ge0.245$ at density $7/8$ if the minority spin count is at most $10^{-14}V$. That explicit range is extremely narrow. The proof also covers a particle or hole density of either spin at most $10^{-18}$ for arbitrary total density.

## Proof of the extension

### 1. Analytic estimates and proof structure

The proofs below rederive the needed parts of Wang's argument with explicit attention to the two fixed spin counts, the cutoff boundaries and the lower temperature strip. The analytic reasoning remains subject to expert review. The scripts verify only the finite calculations.

1. [Dressed rotation](review/ROTATION.md). For $a=-160/4096$ and $q=\lambda/8$ on the lower strip, equations (3)–(6) reduce the problem to two trace estimates. The logarithmic weight has mass $W_0=4\pi\log(r/(4a_0))+O(1)$. A pointwise estimate in Wang's Section 1 needs a boundary qualification. A bond starting on the cutoff circle can have a nonzero difference $d_{i\mu}$ even when $w_i=0$. The proof uses $h_i=w_i+q^{-2}\sum_\mu d_{i\mu}^2$ and $\sum_i h_i^2=O(1)$, including the crossing bonds. A fourth-power estimate controls all higher orders.
2. [Angular trace estimate](review/ANGULAR.md). The proof specifies an enclosing box and verifies conservation of each spin count, as required for a common eigenbasis within each projection. A separate [integer computation](review/verify_angular.py) on at most four sites gives $N_c+N_s\le3299/512$. This slightly weaker bound than the upstream program's is already sufficient. It works with a retained fraction at least $(99/100)^2$ in the rectangle argument.
3. [Fixed-number and weighted radial bounds](review/NEUTRAL.md). The contradiction argument uses the strict certificate margin of Section 2 below. We maximize over the states satisfying the neutral thermal inequalities, use central perturbations to obtain factorization of spatial means and derive a common chemical potential. This gives $\langle\mathrm{Rad}\rangle_b\le16T W_0/(\pi\lambda)+O(1)$ uniformly, both without the weight and with a sufficiently smooth spin weight. [Finite verification](review/FINITE.md) explains the link between the test inequalities, normal ordering, symmetry reduction and integer computation.
4. The exponent from these estimates is at least $4q-\pi q^2[16T/(\pi\lambda)]/T=\lambda/4$. The fixed-total-number result also gives the grand canonical case by a convex mixture over $N$. For both spin counts fixed, Section 3 below supplies the remaining trace comparison. At $T\ge0.319$ the undressed estimate proved in ROTATION.md Section 6 gives $0.319\pi/4$ in every spin sector, strictly above the claimed exponent.

### 2. Extending the finite certificates

Fix one chemical-potential cell and one of its finite endpoints $\mu$. For an energy–entropy vector $P$ with $[N,P]=-hP$ and auxiliaries $Z$, write the exact v5 expression as

$$
E(T,\mu)=P^\dagger[H,P]+h\mu P^\dagger P-T\Lambda_x(P;Z).
$$

Here $x,P,Z$ are fixed across the cell. At $t=1/4$ and $u=319/1000$, v5 gives an identity in its symmetry reduction

$$
-Q=\mathcal S_t+\sum_j \overline E_j(t,\mu)+\mathcal C_t+r_{t,1}I+\sum_{M\ne I} r_{t,M}M,
$$

and likewise at $u$. $\mathcal S_t$ is a sum of positive squares, $\mathcal C_t$ a sum of stationary commutators, and the monomials $M$ have norm at most one. Rounding in $\overline E$ adds only positive squares to the exact expression. The resulting bound is $k_t=-r_{t,1}+\sum_{M\ne I}|r_{t,M}|$.

Construct a third identity by keeping $\mathcal S_t,\mathcal C_t$ and replacing each $\overline E_j(t,\mu)$ with $E_j(0,\mu)$, recomputing the residual in the same reduced basis. Call the analogous residual number $k_0$. This is purely an algebraic identity. No zero-temperature Gibbs inequality is invoked. For $0<T\le t$, combine this identity and the one at $t$ with weights $1-4T$ and $4T$. Term by term,

$$
(1-4T) E_j(0,\mu)+4T\overline E_j(t,\mu)
=E_j(T,\mu)+4T[\overline E_j(t,\mu)-E_j(t,\mu)] .
$$

The bracket is positive. The energy–entropy inequality is applied only at the actual temperature and chemical potential after combining the identities. The triangle inequality thus gives the following piecewise affine cost envelope at that endpoint.

$$
k(T)=
\begin{cases}
(1-4T)k_0+4T k_t, & T_0\le T\le t,\\
[(u-T)k_t+(T-t)k_u]/(u-t), & t\le T\le u.
\end{cases}
$$

Combine the two chemical endpoints by barycentric weights before applying the local inequalities, using affinity in $\mu$. For $\mu\le-1$ the unbounded cell uses only $h=1$, so its expression at $-1$ exceeds the corresponding one at $\mu$ by a positive square times $-1-\mu$. Particle–hole symmetry gives the half $\mu>4$. All cells use the same amplitude, including when a limit state selects its own chemical potential. Taking the maximum over all 15 endpoint functions gives a continuous uniform envelope $\kappa(T)$.

Set $\lambda=1.0005$. The [finite check](verify_fast.py) verifies
$$
k(T)<16T/(\pi\lambda)
$$
for every endpoint at all three knots $T_0,1/4,319/1000$. On each subinterval the difference is affine, so the slack is strictly positive and uniform. The angular bound is checked at the worst temperature $T_0$. This supplies the inputs of Section 1 for both unrestricted-spin ensembles.

### 3. Recovering fixed spin counts

The [adjacent-spin proof](spin_limit/RATIO.md) is part of this argument. Write $m=|N_\uparrow-N_\downarrow|/2$. For the unperturbed fixed-$N$ projection traces $Z_m$, its Sections 1–4 prove $Z_{m+1}/Z_m\to1$ as $m/V\to0$ with $V\to\infty$, uniformly on compact interior density and temperature intervals. The proof uses a free-energy comparison and local quantum channels to recover detailed balance. A box projection argument transfers that local statement to the trace ratio without a clustering assumption.

Sections 5–6 replace the balanced weight by
$$
g(s)=\frac{K}{2s+K}\exp[-(m-s)_+/K].
$$
The uniform commutator estimate allows a fixed sufficiently large $K$ by compactness and the strict inequalities above. Only after fixing $K$ do we choose the polarization width from the ratio theorem. We need adjacent trace comparisons solely for $H$. For the angular estimate the increments of $(2s+1)g(s)$ are nonnegative, and for the radial estimate the limiting weighted state has the same neutral inequalities. This proves the third case, including the endpoint-density argument in Section 6.

### 4. Reproduction

From this directory, the three short tests need only the Python standard library.

~~~text
python -I -B -S verify_fast.py
python -I -B -S spin_limit/verify_saturation.py
python -I -B -S review/verify_angular.py
~~~

To rebuild the operator table, use an environment with NumPy and SciPy. The local run used CPython 3.14.0, NumPy 2.4.3 and SciPy 1.17.1. [bootstrap.py](bootstrap.py) fetches two Python modules and ten data files from [the pinned Wang repository](https://github.com/wjw12/hubbard-2d-certificates/tree/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature) only with the explicit flag below. It verifies their SHA-256 values. Inspect the modules before the second command, which imports them. A full run takes several minutes and rewrites the two JSON results.

~~~text
python -I -B bootstrap.py --fetch
python -I -B anchor.py
python -I -B -S verify_fast.py
python -I -B review/replay.py
~~~

[anchor.py](anchor.py) runs the original quadrature, symmetry reduction, cell checks and angular norm bound. For the extra formal row the integer Gram matrix of the first vector column multiplies the commutator table by $2^{24}$ and the direct Gram table by $h\mu\,2^{24}$. The latter is integral at each finite endpoint. The reverse Gram term has coefficient zero. The original vector denominator is $2^{34}$ and the combined scale is $2^{92}$. All endpoint values in [computed.json](computed.json) are exact rational strings. Each row lists file, left and right chemical limits, selected endpoint, $k_0,k_t,k_u$. The left marker $-99$ denotes an unbounded interval. [confirmation.json](confirmation.json) contains the angular value and table fingerprint. A second pass with [replay.py](review/replay.py) uses direct arbitrary-precision integer contractions and checks all 45 table values. It shares the upstream operator tables and rational symmetry reduction. The printed floating cutoffs serve only as diagnostics. The fast test encloses $\pi$ by the alternating series in Machin's formula and compares fractions exactly.

See the [run output](check_output.txt), [second pass](review/replay_output.txt) and [work log](log.md). H6 allows expert review. The finite calculations address H6. The separate ground-state Lean checker of PC-4354 does not verify this statement.
