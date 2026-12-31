# Critical Ising spin loops from a field with arbitrary locally integrable contamination

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-6895](https://openrsi.foundation/openrsi-physics/commons/p/PC-006895/). Related threads include [#10474](https://github.com/OpenRSI-Foundation/physics-commons/issues/10474) · [#16963](https://github.com/OpenRSI-Foundation/physics-commons/issues/16963).

**Strengthening at criticality.** In the setting of the question, on a single event of probability one, one Borel map applied to
$$
             \Psi=\Phi+h,\qquad h\in L^1_{\rm loc}(D),
$$
recovers the clean field and all its nested spin loops, simultaneously for every such $h$. Thus $h$ may be adversarial, random, or field-dependent. For instance, one can subtract every low Fourier mode in a fixed finite band of a smoothly windowed observation. The same decoder also tolerates arbitrary distributions supported on sufficiently thin sets (§4). The result concerns addition **after** taking the continuum limit. The decoder need not be continuous, and I do not allow white noise in place of $h$.

[Huang and Xia, Theorem 1.1](https://arxiv.org/pdf/2612.27205#page=3) already settle the question for the clean critical field, following the [opposite reconstruction](https://arxiv.org/abs/2610.02064). I take their clean result as an input. [Damböck, #10474](https://github.com/JD-AI-Research-Labs/physics-commons-pc6895/blob/513b29b880ba83be3a265be5a7d27c7f2ca7c4b4/README.md), reviewed in [#16963](https://github.com/OpenRSI-Foundation/physics-commons/issues/16963), concerns thermal and quenched extensions of the Ising law. My result instead removes unknown additive contamination of an observation of a critical sample. The mechanism is to regenerate the spin field by a bounded Lipschitz nonlinear function of **zero-integral** microscopic probes.

## 1. Moment input and an odd-cluster estimate

Use the [Chelkak–Hongler–Izyurov formulas (1.4), (1.5) and Theorem 1.2](https://arxiv.org/pdf/1202.2838#page=5). For $w_i=w(z_i)$ under a conformal map onto the upper half-plane, put $r_i=|w'(z_i)|/(2\operatorname{Im}w_i)$ and $d_{ij}=|(w_i-w_j)/(w_i-\bar w_j)|$. With $\kappa>0$ the one-spin lattice normalization in these units, the moment densities of $\Phi$ are
$$
 C_n=\kappa^n \prod_i r_i^{1/8}
 \left(2^{-n/2}\sum_{\mu_i=\pm1}
           \prod_{i<j}d_{ij}^{\mu_i\mu_j/2}\right)^{1/2}. \tag{1}
$$
Equivalently $\kappa^2$ is the coefficient of $|z-z'|^{-1/4}$ in $C_2$. We need only compact interior tests.

To recall why the separated-point formula suffices for moments, in plus Edwards–Sokal the spin product averages to the probability that every nonboundary cluster contains an even number of insertions. Each nonrepeated point must connect to the edge of a small box of radius a fixed fraction of its nearest other distance, capped by a fixed interior clearance. These boxes are disjoint. Conditioning successively and comparing to wired boundary bounds each survival probability by the plus magnetization at its center, at most $C(a/r)^{1/8}$ by the square case of the one-point result. Use the trivial bound at repeated points or lattice-sized separations. After rescaling and passing to cell integrals this gives a constant for each fixed order times the product of nearest distances to power $-1/8$, capped as above. This bound is integrable. Expand each factor into a sum over choices of a neighbour or a constant, integrate leaves first, and integrate cycles using Cauchy–Schwarz at one vertex to break the cycle. A repeated pair costs only a power $1/4$. The same argument with twice the order gives uniform integrability of smeared moments. This is the compact-interior moment method, see also [Camia, Garban and Newman, §3](https://arxiv.org/pdf/1205.6610#page=25).

For smooth compactly supported real probes $b$, write
$$
 Z_b(x)=\epsilon^{1/8}\Psi(\epsilon^{-2} b((\cdot-x)/\epsilon)).
$$
In moment calculations use $\Psi=\Phi$. Fix finitely many probes of bounded support. For $m,n$ odd, a product of $m$ such observations at $x$ and $n$ at $y$ has expectation bounded in absolute value by
$$
 A^{m+n}(m+n)!\ \epsilon^{1/4}|x-y|^{-1/4}. \tag{2}
$$
Constants are uniform on each interior compact for sufficiently small $\epsilon$. For any number $k$ of observations in a single group the bound $A^k k!$ holds without the last factor.

Indeed, for a sign assignment choose $u_i=w_i$ or $\bar w_i$ according to its sign. By the Cauchy determinant identity
$$
 \left|\det[(u_i-\bar u_j)^{-1}]\right|
   =\prod_i(2\operatorname{Im}w_i)^{-1}\prod_{i<j} d_{ij}^{2\mu_i\mu_j}.
$$
Thus the corresponding summand after taking the outside square root in (1) is bounded using the determinant to power $1/8$ and the smooth derivative factors. Expand into permutations before taking this fractional power and bound termwise. Each row including its $\epsilon^{1/8}$ costs at worst a constant times the scaled pair distance to power $-1/8$ for opposite signs, or $C\epsilon^{1/8}$ for equal signs. At separation larger than four support radii times $\epsilon$, each odd group has at least one outgoing row not paired to an opposite sign within that group, since a permutation of an odd group cannot reverse every sign. Each such row gives $C(\epsilon/|x-y|)^{1/8}$. Remaining internal singularities integrate with cost at most exponential in the number of rows, by the path and cycle integration above in scaled coordinates. At smaller separations use a common scaled bounded set and the same integration without extracting rows. There are $k!$ permutations and $2^k$ signs. This proves (2), also justifying the uniform moment growth needed below.

## 2. The spin regenerated by an odd product

Group an odd number $m$ of insertions at points $x+\epsilon v_i$. For each fixed choice of distinct offsets, expansion of (1) shows that after multiplying by $\epsilon^{(m-1)/8}$ the group fuses to one spin at $x$, with multiplier
$$
 A_m(v)=\kappa^{m-1}
 \left(2^{-(m-1)/2}\sum_{\sum\mu_i=1}
       \prod_{i<j}|v_i-v_j|^{\mu_i\mu_j/2}\right)^{1/2}.
$$
In fact the group exponent before normalization is $((\sum\mu_i)^2-m)/8$. Only total charges $\pm1$ survive. They give identical internal factors, and their outer factors are just those of a single sign. Powers of $r(x)$ reduce to the single-spin power. For two groups at distinct centers the two multipliers factor. These statements pass through the probe integrals by the same permutation bound as (2), retaining the integrable internal factors. The resulting two-center bound $C|x-y|^{-1/4}$ is integrable.

Consequently for every odd monomial in the $Z$'s,
$$
 \epsilon^{-1/8}\int f(x)\prod_{i=1}^m Z_{b_i}(x)\,dx
 \longrightarrow a_m\Phi(f)\quad\text{in }L^2,
 \quad a_m=\int A_m(v)\prod_i b_i(v_i)\,dv_i \tag{3}
$$
for real smooth compact tests $f$. Use two groups of size $m$ for the second moment, then sizes $m,1$ with a mass-one smooth probe for the mixed moment. The latter mollified field paired against $f$ converges in second mean by (1). This proves the claim by expanding the squared difference.

For three offsets at pair distances $a,b,c$, $A_3/\kappa^2=\sqrt{(a+b+c)/2}/(abc)^{1/4}$. Use three probes given by the difference of two copies of a unit-integral nonnegative smooth bump, centered respectively at pairs of real-axis points
$$
 (0,1),\qquad(2,4),\qquad(5,12).
$$
In the point limit the alternating sum of $A_3/\kappa^2$ lies between $0.0018$ and $0.0019$, by the attached rational check. By continuity at these separated triples, fix a sufficiently small positive bump radius so $a_3\ne0$. All three probes integrate to zero.

## 3. Lipschitz decoder

Replace the cubic in (3) by $F_t(Z)=\prod_{j=1}^3\sin(t Z_{b_j})$. For small fixed $t$ the same conclusion holds with a constant $a(t)=t^3 a_3+O(t^5)$, hence nonzero for sufficiently small positive $t$. To justify the substitution, the $L^2$ norm of the normalized integrated degree-$m$ monomial is bounded by $C_f A^m\sqrt{(2m)!}$ by (2), and the absolute Taylor weights at this degree sum to at most $(3|t|)^m/m!$. Since $\sqrt{(2m)!}\le2^m m!$, this gives uniform convergence in second mean for sufficiently small $|t|$. At each fixed mesh of the probes the series is also the pointwise integrated sine product, since the smoothed fields are continuous on compacts. Thus the limit follows termwise. For nonzero $f$ the coefficient series may equivalently be identified using a mixed test with positive variance. One can choose $t$ separately on successive compacts.

The normalized integrated sine product computed from $\Phi+h$ differs from the one computed from $\Phi$ by at most
$$
 |t|\|f\|_\infty\sum_j\int_{\operatorname{supp} f}
 \left|\int b_j(v)(h(x+\epsilon v)-h(x))\,dv\right|dx .
$$
This tends to zero **for every** $h\in L^1_{\rm loc}$ by continuity of translation in local $L^1$. The bound contains no sample-dependent constant. The use of a bounded Lipschitz function here is essential to this argument with only one power of integrability.

For a countable separating dense family of compact tests choose deterministic subsequences giving almost sure convergence in (3) with the sine product and divide by $a(t)$. Countable intersection produces one full event on which every contamination has exactly the same limiting coordinates. These operations are Borel, for example via Riemann sums at each fixed probe scale. The coordinates reconstruct a distribution measurably on the image of the field space, by the standard Borel injection theorem (one can work in a separable local negative Sobolev space, using (1) for local membership). Define a default output off that image or on failed limits. Apply Huang and Xia’s Borel map on the clean coordinates. This proves the stated simultaneous recovery, including every nesting depth.

## 4. Singular defects and singularity of translations

The same decoder works on $\Phi+h+U$ for any distribution $U$ supported on a relatively closed $E\subset D$ such that for every interior compact $K$,
$$
 |\{x\in K:\operatorname{dist}(x,E)\le r\}|=o(r^{1/8}).
$$
Indeed only centers within $C\epsilon$ of $E$ can see $U$. The absolute change in the normalized integrated sine product is at most twice the volume of that set in the test support times $\epsilon^{-1/8}\|f\|_\infty$. No bound on the order or strength of the defect is needed. This covers local upper Minkowski dimension strictly below $15/8$, in particular distributions carried by a finite union of smooth compact arcs. No countability requirement on the possible supports enters the full event.

There is a consequence for the law of the field itself. The Borel set of inputs agreeing with the clean-field output of the decoder in every separating coordinate has probability one. For any almost surely nonzero error of the allowed form, the contaminated input belongs to that set with probability zero, since the decoder outputs the original field. Hence the two laws are mutually singular, even when the error depends measurably on the sample.

## Reproduction

Use Python 3 with the standard library. In this directory run `python -B -X utf8 check.py`. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). This tests selected steps only.
