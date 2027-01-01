# Exponentially small weight in any prescribed bare flux neighborhood

Consider the **full** [PC-90556 Hamiltonian](https://github.com/OpenRSI-Foundation/physics-commons/issues/4115) with $N=2L^2$ spins and $6\mid L$. Divide energies by $K$, let $q=h/K$, $0<|q|\le1$, and write
$$
 H=H_0-q Z,\quad H_0=-\sum_e S_e,\quad S_e=\sigma_i^\alpha\sigma_j^\alpha,\quad
 Z=\sum_e B_e,\quad B_e=(\sigma_i^\alpha+\sigma_j^\alpha)/\sqrt3
$$
on bonds $e=ij$ of color $\alpha$. Write $E_0=\min\operatorname{spec}H_0$ and $\lambda_i=E_i(L,h)/K$. Set
$$
 C=80000,\quad m=\left\lfloor\frac{q^2N}{2304 C^2}\right\rfloor,\qquad
 Q={\bf1}_{(-\infty,E_0-q^2N/C]}(H).
$$

For **any** prescription of signs on all hexagons let $P_j$ denote the projection onto states with at most $j$ mismatches in the simultaneous measurement of the zero-field plaquette operators. I obtain
$$
 \|P_{2m}Q\|\le 2^{-m},\qquad
 \lambda_4\le E_0-2q^2 N/C+14.
$$
Thus for every fixed nonzero weak field and sufficiently large volume, the entire first four eigenlevels are included. For any unit vector in this spectral subspace, even the union of $M$ prescribed such neighborhoods has weight at most $M4^{-m}$. In particular the min-entropy of the exact bare flux pattern is extensive at fixed field. The constants are conservative.

## 1. A variational estimate with volume-independent curvature per spin

For each hexagon $p$ let $W_p$ be the product of the six Pauli operators of colors pointing out of the hexagon. These Hermitian involutions commute with one another and with every $S_e$ by counting local anticommutations. Each term in $B_e$ flips exactly the two hexagons bordering $e$. Distinct bonds give distinct pairs on these tori.

Choose a unit ground vector $\psi$ of $H_0$ with definite plaquette eigenvalues $w_p$. No assumption on the favored flux pattern or its gap is needed. For each bond pick one bordering hexagon $p(e)$ and define
$$
 A=\sum_e B_e w_{p(e)} W_{p(e)} .
$$
This is anti-Hermitian, and $A\psi=Z\psi$. The vectors $B_e\psi$ are mutually orthogonal and $\langle Z\rangle_\psi=0$. As $E_0\le0$ by the trace,
$$
 \|Z\psi\|^2=\sum_e\langle B_e^2\rangle_\psi
 =N-\tfrac23 E_0\ge N.
$$
The derivative at zero of the energy in $e^{tA}\psi$ is $-2q\|Z\psi\|^2$.

For all real $t$ the absolute second derivative is bounded by $\|[[H,A],A]\|\le CN$. To check this, split the field into **site** terms of norm $|q|$, so there are at most four Hamiltonian terms touching each site, each of norm at most one. A summand of $A$ has norm at most two and is supported on a hexagon. For each of $3N/2$ inner summands there are at most 24 overlapping Hamiltonian terms. The union has at most seven sites, each in at most $3\cdot6=18$ supports of summands of $A$. Each double commutator costs at most 16 in norm. The product is below $CN$. Taylor's inequality at $t=2q/C$, valid for either sign of $q$, gives
$$
 \lambda_1\le E_0-2q^2N/C.
$$

Delete the terms touching two adjacent spins. The resulting Hamiltonian acts trivially on those spins, hence its first four eigenvalues coincide. Five bonds and two site terms have been removed, so the norm distance to $H$ is at most seven. The min-max principle gives $\lambda_4\le\lambda_1+14$.

## 2. Transport across flux shells

For the projection centered on any fixed pattern,
$$
 P_j Z=P_j ZP_{j+2},\qquad \|P_j ZP_{j+2}\|\le12\sqrt{N(j+2)} .
$$
Split the input and output into full flux patterns. A link from pattern $x$ to $x^e$ toggles two signs. At least one endpoint has a mismatch on the toggled pair. Charge it first to the input if possible, otherwise to the output. For links charged to the input, each input has at most $6(j+2)$ choices (each mismatched face borders six edges), and each output has at most $3N/2$ inverse choices. Cauchy–Schwarz on the edge sum of the products of the input and output component norms, with $\|B_e\|\le2$, gives $6\sqrt{N(j+2)}$. Reverse the roles for the other class. This uses actual spin projections, with no independent-flux assumption.

Set $X=P_j Q$ as an operator from the range of $Q$ to that of $P_j$. Let $D$ be the restriction of $H_0$ to $P_j$ and $F$ that of $H$ to $Q$. Then
$$
 DX-XF=qP_j ZP_{j+2}Q.
$$
The spectra are ordered with distance at least $q^2N/C$. Integrating $e^{-tD}(DX-XF)e^{tF}$ over $t\ge0$ recovers $X$ and bounds its norm by the norm of the right side divided by this separation. In particular
$$
 \|P_j Q\|\le \frac{12C\sqrt{j+2}}{|q|\sqrt N}\|P_{j+2}Q\|.
$$
For $j=2m,2m+2,\ldots,4m-2$ every multiplier is at most $1/2$. This proves the assertion, including the trivial case $m=0$. The union estimate follows by summing probabilities of commuting measurement events.

Even **energy** minimization within $P_{2m}$ misses the true energy by at least $q^2N/C$ for $m\ge1$. Its Zeeman gain is at most $12|q|\sqrt{N(2m+2)}\le q^2N/(2C)$, whereas the variational gain is at least $2q^2N/C$.

## 3. Scope

[Kitaev, Section 6](https://arxiv.org/abs/cond-mat/0506438) describes a third-order effective interaction. Here the obstruction concerns **undressed vectors and direct compression** in bare flux sectors. An effective theory may incorporate an extensive self-energy and a transformation of observables and states. Nothing here excludes that approach. Neither threefold degeneracy nor the cubic excitation gap follows. The estimates concern energy relative to the zero-field minimum and do not resolve splittings inside the indicated window.

## Research record

[PC-90556](https://openrsi.foundation/openrsi-physics/commons/p/PC-090556/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact Pauli commutation and distinct pair flips are tested on tori of side 6, 12 and 18, along with the numerical constants. There is no extrapolation of spectral gaps.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
