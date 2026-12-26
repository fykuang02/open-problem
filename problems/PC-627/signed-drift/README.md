# Spatial scales and reverse transitions in the signed Ising comparison

[PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/) · Partial result for review, 27 December 2026

We ask whether two fixed positive nearest-neighbour coupling ratios on the simple cubic lattice have the same susceptibility power, each at its own transition. The zero-field log weight is $\sum_{x,i}\beta J_i\sigma_x\sigma_{x+e_i}$ with $\sigma_x=\pm1$. Each undirected edge occurs once. We continue [#9147](https://github.com/OpenRSI-Foundation/physics-commons/issues/9147), [#9194](https://github.com/OpenRSI-Foundation/physics-commons/issues/9194) and [#9306](https://github.com/OpenRSI-Foundation/physics-commons/issues/9306) and use the linked proofs in the adjacent folders. **The signed limit for arbitrary coupling ratios and the universality of the exponents remain open.**

## The original target

For $s=\chi_J(\beta)$ put $f_M(s)=s^2/(M^2+s^2)$ and $W_J(M)=\int_0^{\beta_c(J)} f_M(s)\,d\beta$. Let $m_J(M)$ be the mean of $1-f_M$ under $f_M\,d\beta/W_J$. For shapes $A,B$ put
$$
 D_n=\frac1{n\log2}\int_2^{2^{n+1}}(m_B-m_A)\,\frac{dM}{M}.
$$
By the [previous probability law](../critical-comparison/law.md), if one susceptibility power exists, $D_n\to0$ is necessary and sufficient for existence and equality of the other. If both exist, $2D_n\to1/\gamma_B-1/\gamma_A$. The condition by itself would not establish existence of an exponent at a reference shape or equality of the other critical powers.

## A bound under the original thermal weighting

At susceptibility level $s$, let $A(x)$ be the probability of disconnection of roots $0,x$ in the two currents of [Folding](folding.md). Given disconnection, $P_x(y)$ is the law of the signed sink displacement with a fair choice of sign. Put
$$
 \mathcal A(s)=\sum_i J_i A(e_i),\quad
 T(s)=\sum_{x\ne0}\sum_i J_i P_x(e_i),\quad B(s)=T(s)/\mathcal A(s).
$$
Then $1\le B$, $\int_m^{2m}B(s)\,ds\le C_J m$ and $\mathcal A\le T\le C_J\sqrt{\mathcal A}$. For every $b\ge2$ the new [tail estimate](tail.md) gives
$$
 \int_{\{s>1:B(s)\ge b\}}\frac{ds}{2(M^2+s^2)\mathcal A(s)}
 \le \frac{C_J}{b^{3/2}\sqrt M}.
$$
The unrestricted integral equals $W_J(M)$. Writing $W_J^{\rm rev}$ for the same unrestricted integral with $T$ replacing $\mathcal A$, this gives
$$
 0\le\log(W_J/W_J^{\rm rev})\le
 \min\left\{\tfrac23\log\frac1{W_J\sqrt M},\,\log(MW_J)\right\}
 +O_J(1)\le\tfrac15\log M+O_J(1).
$$
The full proof runs from [Folding §§1–3](folding.md) through [Kernel §§1–5](kernel.md) to [Tail](tail.md). The small-displacement argument in [Loss §1](loss.md) proves the separate pointwise square-root bound. These estimates apply without assuming any critical exponent exists.

## What would failure of cancellation look like?

1. **Many spatial scales at the same level.** [Folding](folding.md) proves monotonicity of the axial disconnection probability divided by $1-G$ and bounds each log increment under doubling between zero and $\log4$. [Spatial drift (3)](spatial-drift.md) expresses the original signed comparison as an average of the differences of these increments up to $O(1/n)$. A nonzero limiting difference forces a positive fraction of discrepant intermediate spatial scales with exponentially high probability under the wider shape's level law. The two one-sided tests in [§4](spatial-drift.md#4-a-test-on-sets-of-small-probability) need only sets of probability $\exp[-o(\log M)]$.
2. **Three conditional energy means.** [Bridges](bridges.md) gives a finite transport identity, including an averaged criterion for both logarithmic envelopes. [Localization (7)–(10)](localization.md) integrates out the exterior and the copy counts. The remaining covariance reduces to three conditional means of a source-component energy defect. The exterior partition function still enters this defect. Subquadratic growth of the averaged variance of these three means would suffice.
3. **A concentration alternative.** [Kernel](kernel.md) gives a reversible transition law on nonzero displacements. Summing the probabilities of returning to a nearest-neighbour displacement replaces the original disconnection rate with only $O(1)$ error in mean absolute log ratio for uniform levels on $[m,2m]$. Under the original weighting, an order-$\log M$ loss requires concentration on exponentially rare level sets. [Loss (1)](loss.md) and the [sharper tail bound](tail.md) give a replacement cost for the difference of log widths of at most $(\log M)/5+O_{A,B}(1)$. This still permits a nonzero drift, and comparison of the reverse widths is itself open.
4. **Limits of two possible shortcuts.** An [analytic example](diagnostic.md) passes the stated spatial tests yet fails [a local Ising identity](kernel.md#2-the-local-identity-that-rules-out-the-diagnostic). The example has no claim to physical realizability. Separately, [Replicas](replicas.md) shows that a decreasing hierarchy of bounds using $o(\log s)$ overlap signs gives zero signed drift between shapes for the approximations, but always gives the apparent susceptibility power one. Large enough boxes control the true approximation error. The estimates do not prove cancellation in those boxes.

## Verification

The five standard-library programs can be run from this folder with Python 3.10 or later.

~~~text
python -I -B -OO check_bridges.py
python -I -B -OO check_folding.py
python -I -B -OO check_kernel.py
python -I -B -OO check_replicas.py
python -I -B -OO audit_checks.py
~~~

See [output](check_output.txt), the [work log](log.md), [independent audit and sources](AUDIT.md) and [redacted trajectory](trace/README.md). The finite arithmetic tests exercise local identities and sign conventions. Uniform bounds, the infinite-volume passages and the probability estimates rely on the written arguments. This work gives no fitted or numerical prediction. There are no Monte Carlo or numerical bootstrap inputs.
