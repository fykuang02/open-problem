# An anisotropic honeycomb exchange with strong displacement on the entire z matching

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-15668](https://openrsi.foundation/openrsi-physics/commons/p/PC-015668/) · Partial result for review

## Regime and meaning of the spin model

Take a fixed finite simple honeycomb patch with a perfect matching of $z$ edges and at least one edge of each other type. Choose zero local splittings and one independent harmonic mode per edge. Let $S_e=\sigma_i^\gamma+\sigma_j^\gamma$ and $B_e=\sigma_i^\gamma\sigma_j^\gamma$. Work in units of the $z$ mode frequency. With $r>1$ fixed, $4r^2$ irrational, fixed $c_x,c_y>0$ and $0<\epsilon\ll1$, set
$$
 A=\sum_{e\in z}\big[a_e^\dagger a_e+r S_e(a_e+a_e^\dagger)\big],
 \quad V=\sum_{e\in x,y} c_{\gamma(e)} S_e (a_e+a_e^\dagger),
$$
$$
 H=A+\Omega N+\sqrt{\epsilon\Omega}\,V,\qquad
 \Omega=\epsilon^{-3}.
$$
Here $N$ counts the fast $x,y$ bosons. This is a choice of discrete spectral measures. The strong ratio $g_z/\Omega_z=r$ is independent of $\epsilon$. Fast couplings grow as $\epsilon^{-1}$ in the chosen units while their displacements scale as $\epsilon^2$. The self-adjoint oscillator Hamiltonian is bounded below with compact resolvent for every fixed positive $\epsilon$, by infinitesimal number boundedness of the finitely many linear couplings.

There is a spin-dimensional invariant spectral subspace with an isometric identification under which $H$, up to a scalar, differs in norm by $O(\epsilon^2)$ from
$$
 -2r^2\sum_{z} B_e
 -2\epsilon e^{-4r^2}\sum_{e\in x,y}c_{\gamma(e)}^2 B_e.
$$
Constants may depend on the patch, $r$ and $c_\gamma$. This sector includes the lowest spectral cluster. It is **not** a contiguous band containing every energy up to its highest member. Strong displacement puts vibrational excitations below some spin excitations. The error estimates do not resolve an order-$\epsilon^4$ splitting in a degenerate sector.

## Exact slow dressing

For a spin configuration $s$ in the $Z$ basis let $W|s\rangle$ be that spin state times the product of coherent states of displacements $-r(s_i+s_j)$ on the matched edges, with $s_i=\pm1$. Completing squares gives
$$
 AW=WE,\qquad E=-r^2\sum_z S_e^2,\qquad E_s=-4r^2 n_s
$$
where $n_s$ counts aligned dimers. All other eigenvalues of $A$ on the orthogonal complement are of the form $E_u+m$, $m\in\mathbb N_{>0}$. The minimum separation from the finite set of $E_s$ is positive by irrationality and finiteness.

Write $P$ for the isometric embedding appending the fast vacuum and $R$ for the reduced inverse of $N$, zero on vacuum. Define on slow degrees
$$
 D=-P^\dagger V R V P=-\sum_{e\in x,y} c_{\gamma(e)}^2 S_e^2.
$$
Independence of the modes eliminates cross terms. In $W^\dagger D W$ the identity pieces are unchanged. Each transverse Pauli pair flips two spins in distinct dimers, changing two real displacements by magnitude $2r$ each. The coherent overlaps multiply to $\exp(-4r^2)$, including on mixed aligned and anti-aligned backgrounds. The $Y$ phases remain those of $B_e$. Thus $K=E+\epsilon W^\dagger D W$ gives exactly the stated exchanges including both factor twos from $S_e^2=2I+2B_e$.

## Residual control without a common small-displacement expansion

Put $Q=I-WW^\dagger$. Define the finite-column map
$$
 X|s\rangle=-[(A-E_s)|_{Q}]^{-1}QDW|s\rangle .
$$
Both $X$ and $AX$ are bounded by the separation estimate and finite spin dimension. For $B=W+\epsilon X$,
$$
 (A+\epsilon D)B-BK=\epsilon^2(DX-XW^\dagger D W),\qquad
 B^\dagger B=I+\epsilon^2 X^\dagger X .
$$
The letter $B$ without a subscript here denotes a map. Put $u=\sqrt{\epsilon/\Omega}=\epsilon^2$ and
$$
 F=P-uRVP+u^2RVRVP,\qquad \Psi=F B .
$$
All maps in $F$ have finite fast-number support and act boundedly from the slow space. Multiplication gives
$$
 (\Omega N+\Omega u V)F=\epsilon P D+\Omega u^3 V R V R V P.
$$
Indeed $NR=I-PP^\dagger$, $P^\dagger VP=0$, and the two-excitation part of the second-order term cancels. Also $AP=PA$ with the natural extension. The term $(A(F-P)-(F-P)A)B$ is $O(u)$, because each nontrivial spin matrix in $F$ preserves the domain of $A$ and acts on the columns of $W$ and $X$ with bounded graph norm. This follows directly from the common number domain and finite column count. The remaining term $(F-P)\epsilon D B$ is $O(u\epsilon)$. Thus
$$
 \|H\Psi-\Psi K\|=O(\epsilon^2+u+\Omega u^3)=O(\epsilon^2),\qquad
 \Psi^\dagger\Psi=I+O(\epsilon^2).
$$
The second estimate uses $P^\dagger F=I$. No oscillator-number cutoff enters these norm statements.

## From an approximate map to an exact spectral sector

Take fixed disjoint small intervals about the distinct $E_s$, separated from all excited slow oscillator levels and from each other. For small $\epsilon$ the spectral projection $\Pi$ of $H$ on their union has rank equal to the spin dimension. In fact completing squares in half the fast number energy gives
$$
 H\ \ge\ A+(\Omega/2) N-2\epsilon\sum_{e\in x,y}c_{\gamma(e)}^2 S_e^2 .
$$
In any fixed low energy range the ordered levels of $A+(\Omega/2)N$ equal those of $A$ once $\Omega$ is large. Min-max and trial subspaces in the fast vacuum bracket the corresponding levels of $H$ between those of $A$ minus $O(\epsilon)$ and those of $A$ itself. This also excludes any additional levels below the lowest cluster.

The eigenvalues of $K$ lie strictly inside the chosen intervals with a fixed margin. Apply the residual estimate to each normalized eigenvector of $K$ and invert on $1-\Pi$ to obtain $\|(1-\Pi)\Psi\|=O(\epsilon^2)$, absorbing fixed column count. The polar isometry $J$ of $\Pi\Psi$ is onto this sector and differs from $PW$ by $O(\epsilon)$. Since its normalizing factor is $I+O(\epsilon^2)$, projecting the residual gives $\|J^\dagger HJ-K\|=O(\epsilon^2)$. In particular
$$
 \|e^{-itH}PW-PW e^{-itK}\|\le C(\epsilon+|t|\epsilon^2)
$$
by Duhamel. At fixed $r$, any fixed number of transverse exchange times is covered as $\epsilon$ decreases.

## Preparation and readout

Initially decoupled thermal modes can be used if switching the interaction envelopes for preparation and readout is allowed. Turn on just the $z$ couplings with a linear ramp from zero to $r$ over $2\pi$. In each spin sector the coherent amplitude solves $\dot\alpha=-i\alpha-i r(t)(s_i+s_j)$, hence tracks the displaced vacuum exactly at the end, since the integral of the constant slope against $e^{it}$ vanishes. The conditional phase is proportional to $(s_i+s_j)^2$ by the scalar forced-oscillator commutator in a fixed spin sector. The reverse linear ramp maps the corresponding dressed vacuum to the bare one, again with a known spin phase. More explicitly for either ramp $f(t)$ the driving phase coefficient is $\int_0^{2\pi}dt\int_0^t ds\,f(t)f(s)\sin(t-s)$ from the second Magnus term. The initial coherent displacement on the reverse ramp is real and cancels the real net displacement, with no extra Weyl phase.

Switch the fast couplings on only during the constant plateau. Up to the described diagonal phases before and after the effective gate, the decoded spin state has trace distance at most
$$
 C(\epsilon+|t|\epsilon^2)+ |E_z|e^{-\beta}+|E_x\cup E_y|e^{-\beta\Omega}
$$
from the spin prediction, by purification and the nonvacuum probability in the initial thermal product. Here $E_\gamma$ denotes the bond set and temperature is measured in the chosen frequency units. Small thermal error requires low temperature relative to the slow oscillator gap. Without decoding, tracing out strongly displaced modes can suppress bare spin coherences at order one. The result describes dressed spins, with a protocol to access them, rather than autonomous bare-spin evolution for arbitrary abrupt thermal preparation.

## Scope, comparisons and reproduction

The z bonds are at strong displacement. The two transverse families are fast and at small displacement, although their bare couplings diverge. The dressed sector is interleaved with vibrational states at higher energies. This does not give simultaneous strong displacement in every direction, a continuum bath limit or a volume-uniform spin-liquid gap.

The perturbation in [#6632](https://github.com/OpenRSI-Foundation/physics-commons/issues/6632) assumes small displacement on every edge and additionally treats Markov damping. I treat the z matching exactly, isolate a nonresonant dressed sector and derive a controlled anisotropic spin dynamics with a different preparation protocol.

[Garwoła and Segal, Sec. VI](https://arxiv.org/abs/2408.01865) already use sums of neighboring spin operators on alternating bonds of an XY chain and propose the honeycomb extension. [The Kitaev spin-liquid bath study](https://arxiv.org/abs/2510.02256) starts with an exchange already present.

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy, SciPy and threadpoolctl. Compare with [check_output.txt](check_output.txt). The script checks the coherent factors on a six-site patch, slow-level separation, ramp displacement and the fast elimination residual on a noncommuting finite test. The estimates on the infinite oscillator spaces follow from the argument.
