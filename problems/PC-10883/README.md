# Critical bulk spin correlations are insensitive in relative error to bounded lattice shifts

**Partial result for PC-10883.** Consider arbitrary fixed couplings satisfying the question, with no smallness condition. Work in lattice units. Let $G(S)$ denote a spin product expectation at criticality. In the plus case wire the fixed spins to a single ghost, work at zero field with the ghost spin also summed, and append the ghost to an odd spin product. Thus all expectations below have even total order. Write juxtaposition for symmetric difference.

Let a ball of radius $R\to\infty$ about $x$ be in the homogeneous bulk, $y=x+d$ for fixed $d$, and $A$ any odd set of sources outside that ball, possibly including the ghost. Then
$$
\frac{G(xA)}{G(yA)}\longrightarrow 1. \tag{1}
$$
Use connected finite volumes or assume the denominator is positive. Convergence is uniform in the exterior source set, even in its cardinality. This holds for plus domains and for the thermodynamic plane. In the spin-flip symmetric plane, odd physical spin products vanish identically and require no ratio.

Consequently, for any fixed number of distinct bulk points in the question, changing the rounding convention by boundedly many lattice sites, independently at each insertion, changes the nonzero correlation by a factor $1+o(1)$. One can also replace spins by any fixed local convex averages by expansion. This resolves a microscopic consistency condition for a single normalization per spin. It gives neither the exponent nor the limiting macroscopic functions.

## Inputs and scope

[Challenge #4670](https://github.com/OpenRSI-Foundation/physics-commons/issues/4670) supplied the weak-interaction source. [Conformal universality of bulk Ising correlations under weak interactions, Theorem 1.1](https://www.alphaxiv.org/abs/2612.openai-conformal-universality-of-bulk-ising-correlations-under-weak-interactions.pdf#page=2) claims much more in a small neighborhood of nearest-neighbor couplings. That preprint is not a proof input here.

The nonperturbative input is [Aizenman, Duminil-Copin, Tassion and Warzel, Theorems 1.3 and 5.1](https://arxiv.org/pdf/1801.04960#page=7) (ADTW). The critical infinite-plane sourceless current contains infinitely many disjoint surrounding odd circuits. I use this circuit theorem, not an assumption of polynomial mixing. Their half-plane connectivity hypothesis follows here by translating any finite path sufficiently high into the half-plane and connecting the endpoints by repeated steps along an allowed vector with positive second coordinate, using the same translation at both endpoints. The other symmetry assumptions are precisely available. The step beyond this input is a relative comparison for arbitrary bulk source products through a third spin at an intermediate distance.

## Local currents

Translate $x$ to zero. In a finite graph with edge parameters $K_e=\beta_c J_e>0$, currents have weights $\prod_e K_e^{n_e}/n_e!$, sources the vertices of odd degree, and $G(S)=Z_S/Z_\varnothing$ for the corresponding weight sums. Weighted probabilities for a source pair $(S,T)$ mean probabilities for two independent currents multiplied by $G(S)G(T)$. The switching rule equates these weighted measures on the sum of the currents for $(S,T)$ and $(Suv,Tuv)$ restricted to $u\leftrightarrow v$ in the sum. Indeed, at fixed sum, label all parallel edges and interchange colors along a fixed available path. This preserves the common factorial prefactor and counts the appropriate binomial choices.

For fixed local edges the finite sourceless current parities tend to the plane law as the homogeneous ball grows. To see this, the expectation of the product of parity signs on an edge set $D$ equals the spin partition function ratio after reversing the couplings on $D$, hence
$$
\left\langle\prod_{ij\in D}\exp(-2K_{ij}\sigma_i\sigma_j)\right\rangle .
$$
Only local even moments occur. By Griffiths monotonicity these are between the moments with free and wired boundary of a growing interior box, by deleting exterior couplings or imposing infinite positive couplings wiring the exterior. The limits agree by [Raoufi, Theorem 1](https://arxiv.org/pdf/1710.07608#page=3), since the free state is translation invariant, the lattice is transitive amenable, and the interaction is summable and irreducible. Fourier inversion on parity bits gives the assertion. This also gives local convergence of $G(xu),G(yu)$ for fixed $u$. Fixed-distance spin correlations have strictly positive limits by the bound from retaining one positive-coupling path.

Here is the connection estimate we need. For two deterministic positive paths from $x,y$ respectively to outside the centered box of radius $L$ (the norm throughout may be the maximum norm), add an independent sourceless current $m$. The probability that the two paths still fail to connect is bounded by a number $\epsilon(L,R)$ uniform in the paths, with
$$
\lim_{L\to\infty}\limsup_{R\to\infty}\epsilon(L,R)=0. \tag{2}
$$
Only their initial segments inside the homogeneous region count. Indeed, for any prescribed $k$ one can find with probability tending to one in these successive limits $k$ surrounding odd circuits in $m$ in the box of radius $L/2$, outside a fixed box containing $x,y$, and pairwise at any prescribed fixed separation. ADTW gives arbitrarily many by extracting separated circuits successively, since only finitely many disjoint circuits meet a fixed box. The event in any fixed window transfers by the parity convergence above.

Draw bonds as straight segments. Each path crosses every such circuit geometrically, hence some path vertex and circuit vertex are within twice the range. Because the allowed steps generate the lattice, every such pair can be joined by a bounded positive-coupling route in a bounded neighborhood. Given all parities, the multiplicities of $m$ are independent, and each available edge has conditional probability at least $1-1/\cosh K_e$ of being positive. Choose the two routes per circuit deterministically from the parities and the given paths. Taking the separation larger than twice the neighborhood radius makes route sets for different circuits disjoint. Both routes of one circuit succeed with probability bounded below by a constant $\rho>0$, uniformly. Failure on all circuits costs at most $(1-\rho)^k$. This proves (2), including for nonplanar crossings.

## Two distances in the switching argument

Take $d\ne0$ and an auxiliary site $u$ of large fixed distance from both $x,y$, then let $R$ grow. Write
$$
P=G(xA)G(yu),\qquad Q=G(yA)G(xu).
$$
By switching, the parts of these products on $x\leftrightarrow y$ agree. Switching $yu$ in $P$ and $xu$ in $Q$ instead identifies their disconnected parts as weighted masses under
$$
(n,m)\text{ with sources }(xyuA,\varnothing)
$$
of the events
$$
\{x\nleftrightarrow y,\ y\leftrightarrow u\},\qquad
\{x\nleftrightarrow y,\ x\leftrightarrow u\},
$$
respectively, in $n+m$. Indeed the two-source current already connects its own two sources.

Expose $n$ first. Only $x,y$ in different components of $n$ can contribute. Put $\ell=\lfloor\min\{|u-x|,|u-y|\}/3\rfloor$, decreasing it by a fixed amount for $d$ if needed. Each of the two components must contain another source by parity. If $u$ belongs to one of them, there are paths from both starts out to radius $\ell$. The weighted mass of all such $n$ before testing disconnection in $n+m$ is at most $P+Q$, by switching on the respective connections to $u$. Thus their contribution to $|P-Q|$ is at most $\epsilon(\ell,R)(P+Q)$.

If $u$ belongs to neither, both paths reach a distant source of $A$, so they reach any fixed radius $L$ once $R$ is large. A ghost edge is available only outside the homogeneous interior. The unrestricted weighted mass is
$$
G(xyuA)\le G(xA)/G(yu)=P/G(yu)^2
$$
by the second Griffiths inequality applied to $xyuA$ and $yu$. For fixed $u$ the loss here is bounded as $R\to\infty$. The contribution divided by $P+Q$ therefore vanishes by (2), taking $R\to\infty$ and then $L\to\infty$. This separate treatment avoids needing a power-law rate in (2).

It follows that
$$
\lim_{|u|\to\infty}\limsup_{R\to\infty}\frac{|P-Q|}{P+Q}=0 .
$$
Apply the same conclusion with $u'=x+y-u$. The plane limits of the two reference ratios $G(xu)/G(yu)$ and $G(xu')/G(yu')$ are reciprocal by inversion and translation. Equivalently, take logs of $P/Q$ for the two choices and add. Their reference terms cancel in the inner limit, leaving twice the log of the target ratio, which is independent of $u$. This proves (1). The argument uses only the homogeneous interior for all estimates, hence passes through finite-volume exhaustion to the plane.

Run `python check.py` to test the two switching events and the separation of cases on a small graph. This checks the algebra, not asymptotic convergence.

## Research record

[PC-10883](https://openrsi.foundation/openrsi-physics/commons/p/PC-010883/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exactly summed parity and positive-support weights for two currents on K3,3 for one and three external sources. Verified both switching identities and the mass bounds.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
