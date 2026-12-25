# Boundary response and related work

The boundary comparison was checked on 22 December 2026. The quantity of interest is the derivative of the steady spin current at zero reservoir bias, taken at each fixed open-chain length $N$, with bath rates fixed in the limit $N\to\infty$.

## Model and response

* [Haack and Joye, Perturbation Analysis of Quantum Reset Models](https://arxiv.org/pdf/2009.03054#page=1) study independent endpoint resets in a tripartite decomposition. Their perturbation parameter is the Hamiltonian coupling. Grouping the interior sites into the central subsystem gives the same type of reset map on the ends. The model class predates this calculation.
* [Žnidarič, Nonequilibrium steady-state Kubo formula, Eqs. (5)–(6)](https://arxiv.org/pdf/1806.11050#page=2) derives a linear-response formula using the unbiased **open** generator, including a contact relation. The comparison with the equilibrium diffusivity assumes diffusive bulk evolution [in Sec. IV](https://arxiv.org/pdf/1806.11050#page=3). In particular one cannot use that result to transfer an anomalous bulk power to the steady problem.
* [Žnidarič, Spin transport in a one-dimensional anisotropic Heisenberg model, pp. 2–3](https://arxiv.org/pdf/1103.4094#page=2) reports the simulated $N^{-1/2}$ isotropic steady current. [The subsequent high-temperature study, Fig. 2](https://arxiv.org/pdf/1112.2551#page=6) provides further numerical evidence. An imposed small finite bias in a simulation and the derivative at zero bias at fixed length are logically distinct. For independent spin flips with positive unbiased rates the diagonal dissipation on the Pauli letters is comparable to the reset form, so the variational comparison applies if the bias source is normalized accordingly.
* Resistance and variational reasoning for skew plus symmetric generators have a long history. For a representative classical comparison see [Gaudillière and Landim, A Dirichlet principle for non reversible Markov chains](https://arxiv.org/pdf/1111.2445#page=1). The specific elimination in (B3)–(B4) uses Pauli degree parity, the exact kernel of the two end dissipators, and a flux constraint. We claim no general priority for variational principles of this kind.

## Driving protocols and order of limits

* [Prosen, Open XXZ spin chain, p. 3, especially the paragraph following the isotropic example](https://arxiv.org/pdf/1103.1350#page=3) computes the leading weak-**coupling** response and warns about the order of the coupling, bias and thermodynamic limits. [Lemos and Prosen](https://arxiv.org/pdf/1702.02913#page=1) separately analyze the two perturbative expansions on small chains.
* [Prosen, Exact nonequilibrium steady state of a strongly driven open XXZ chain](https://arxiv.org/pdf/1106.2978#page=1) gives the $N^{-2}$ isotropic result for maximal driving. [The asymmetric extension, Eq. (26) and theorem](https://arxiv.org/pdf/1205.3126#page=5) allows unequal positive strengths of the two one-way jumps at opposite ends. The four-rate theory in the same paper is perturbative in coupling.
* [Open XXZ circuits with pure target resets](https://arxiv.org/pdf/2502.06731#page=1) and [the 2026 XYZ extension](https://arxiv.org/pdf/2605.17018#page=1) refer to discrete-time circuits with pure targets. [The November 2026 analysis of XXZ current jumps, Secs. I–II](https://arxiv.org/pdf/2611.35513#page=2) concerns maximal driving and commensurate easy-plane anisotropies.

## Bulk estimates and the auxiliary-spin construction

* [Prosen, Lower bounds on high-temperature diffusion constants](https://arxiv.org/pdf/1310.8629#page=1) obtains a positive **bulk** lower bound using an almost-conserved operator of quadratic variance. [Ilievski, De Nardis, Medenjak and Prosen, Super-diffusion in one-dimensional quantum lattice models, pp. 1–3](https://arxiv.org/pdf/1806.03288#page=3) infer a divergent bulk bound from the curvature of the Drude weight and large-spin dressed data. Neither bulk argument by itself gives a length-dependent reservoir response.
* [Ilievski, Medenjak and Prosen, Eqs. (12)–(23)](https://arxiv.org/pdf/1506.05049#page=2) introduce the higher auxiliary-spin family and report an explicit thermodynamic Gram kernel. The general derivation of the kernel was left open there [after Eq. (S32)](https://arxiv.org/pdf/1506.05049#page=8). The finite-interval overlap estimate by angular-momentum paths in (X6)–(X8) does not invoke that closed form or any conjectured transfer gap. The ingredient specific to the end-contact estimate is the restriction of the product with global spin, together with a scale-uniform price for both boundary contributions.

A targeted search did not locate a prior proof of the finite-$N$ bound $j\gtrsim_\Gamma(\log N)/N$ for fixed-rate tracial resets at linear order in the bias. This search result is limited to the sources found and checked.

## Why two-body trials alone stop at order $1/N$

An optional calculation with the notation of (B3)–(B9) gives a restriction on the trial space. For fixed $x>0$ let $F_N^{(2)}(x)$ minimize $A+x^{-1}C$ over feasible trials supported on Pauli degree two. Then for $N\ge5$,
$$
 16+\frac{16(N-4)}{1+2x}\ \le\ F_N^{(2)}(x)\
       \le\ 16+\frac{16(N-2)}{1+2x}.
$$
First project onto total spin one and magnetic quantum number zero along the current axis under global conjugation. This preserves flux and feasibility and cannot increase the cost, since the projections commute with $D$ and $g$ and fix the current and the source. The unique spin-one component on each distinct pair is the cross product, so the trial is $8\sum_{i<k} f_{ik}(\mathbf S_i\times\mathbf S_k)^a$. Every nearest-neighbor coefficient equals one.

For three interior sites $i,i+1,k$ with $k\ge i+3$, projecting $DY$ onto that support gives $8(f_{i+1,k}-f_{ik})(\mathbf j_i\times\mathbf S_k)^a$. For three consecutive sites the contributions are the two adjacent-bond differences times $(\mathbf j_i\times\mathbf S_{i+2})^a$ and $(\mathbf S_i\times\mathbf j_{i+1})^a$, respectively. They are linearly independent by the vector triple product identity, since only one includes a term with the free component on the first site, and only the other includes a term with the free component on the last site. Their vanishing forces $f_{i,i+2}=1$, and the separated triples then force every interior coefficient to equal one.

The two prescribed end currents contribute 16 to $A$. For $4\le k\le N-1$ the left pair $(1,k)$ costs $8 f_{1k}^2$ in $A$, and the residual on $\{1,2,k\}$ costs $4(1-f_{1k})^2$ in $C$ by the same separated-triple calculation, with $g=1$ there. Reflected pairs and triples have disjoint supports as Pauli words. Minimizing each scalar contribution gives the lower bound. For the upper bound use $cY_0+(1-c)Y_\infty$, $c=(1+2x)^{-1}$. Its costs are $A=16+16(N-2)c^2$ and $C=8(N-3)(1-c)^2$. Thus higher Pauli degrees are essential to improve the order of the two-body variational bound.
