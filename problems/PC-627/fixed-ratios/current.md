# Fixed coupling ratios through finite susceptibility levels

This note addresses the susceptibility in [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/). It gives tests for comparing **two fixed coupling ratios** without knowing either critical temperature. The finite-volume estimates and the random-current identities below are unconditional. The comparison of the tests between genuinely different ratios remains open.

## 1. Conventions and inputs

Consider the zero-field nearest-neighbour Ising ferromagnet on the simple cubic lattice with log weight $\sum_{xy}K_{xy}\sigma_x\sigma_y$, counting each edge once, $\sigma_x=\pm1$ and $K_{xy}=\beta J_i$ along axis $i$. Fix $J_i>0$. Constants in estimates may depend on this fixed $J$. Write $B_R=[-R,R]^3\cap\mathbb Z^3$, and use free boundary conditions. Define

$$
 \chi_R(\beta)=\sum_{z\in B_R}G_{B_R}(0,z),\qquad
 G_D(a,b)=\langle\sigma_a\sigma_b\rangle_D,\qquad
 \chi(\beta)=\lim_{R\to\infty}\chi_R(\beta).
$$

The standard sharpness and divergence facts used here are $\chi<\infty$ below $\beta_c$ and $\chi(\beta)\uparrow\infty$ as $\beta\uparrow\beta_c$. See [Duminil-Copin and Tassion, Theorem 2.1 and Proposition 2.2](https://arxiv.org/pdf/1502.03050). Correlations increase under domain enlargement and increasing couplings by Griffiths' inequalities. Susceptibility is continuously differentiable with positive derivative in the subcritical interval, as verified below. Set $\chi=\infty$ at and above the transition for the reciprocal estimates.

Let $b(M)$ be the unique inverse temperature at which $\chi=M$, for $M>1$. Set $b(1)=0$. Define $b_R(M)$ similarly using $\chi_R$ for $1\le M<|B_R|$. The latter exists by finite-volume continuity, strict increase and the zero-temperature limit. Write

$$
 d(M)=\beta_c-b(M),\qquad
 \underline\gamma=\liminf_{\beta\uparrow\beta_c}
    \frac{\log\chi(\beta)}{\log(1/(\beta_c-\beta))},\qquad
 \overline\gamma=\limsup_{\beta\uparrow\beta_c}
    \frac{\log\chi(\beta)}{\log(1/(\beta_c-\beta))}.
$$

The same definitions using reduced temperature give identical powers. No power-law limit is assumed.

The only upper-power input needed for the transfers is $d(M)\le C M^{-a}$ for some $a>0$ at the indicated shape. An upper bound $\overline\gamma\le2$ suffices for every $a<1/2$. The relevant three-dimensional susceptibility bound is the application of [Aizenman and Fernández, Appendix A, Lemma A.1, (A.9)](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=50). We separate the use of the upper-power estimate so that none of the finite comparisons depends on a proposed value of $\gamma$. In particular the nearest-neighbour Fourier energy at fixed positive ratios is comparable to $|k|^2$ near zero, and each coordinate reflection preserves the interaction.

## 2. A reciprocal estimate uniform in the coupling ratios

For every integer $R\ge1$,

$$
 \boxed{0\le\frac1{\chi_R}-\frac1\chi
      \le \frac3R\left(1-\frac1{\chi_R}\right)\le\frac3R.}       \tag{1}
$$

In particular $\chi_R(\beta_c)\ge 1+R/3$. The center in the definition of $\chi_R$ is important.

**Proof.** For a finite graph $\Lambda$ write $Z_\Lambda^A$ for the sum of current weights $\prod_e K_e^{n_e}/n_e!$ over nonnegative integer multiplicities with odd-degree set $A$. Then $Z_\Lambda^A/Z_\Lambda^\varnothing$ equals the corresponding spin moment, with repeated vertices cancelled in pairs. We use the elementary switching operation of [Duminil-Copin and Tassion, Lemma 2.5](https://arxiv.org/pdf/1502.03050). With two currents of fixed total, label the edge copies and count the choices of their two colors. Toggling the colors on a path chosen solely from the total changes the two source sets by the path endpoints and preserves the counting measure. If one current is restricted to a smaller graph the path must lie in the common graph. The factorials in the weights give precisely the binomial copy counts.

For $B_r\subset\Lambda$ and any $z\in\Lambda$, the Simon–Lieb cut inequality in the needed form is

$$
 G_\Lambda(0,z)\le
 \mathbf1_{\{z\in B_r\}} G_{B_r}(0,z)
 +\sum_{\substack{x\in B_r,\ y\in\Lambda\setminus B_r\\x\sim y}}
   G_{B_r}(0,x)\tanh K_{xy}\,G_\Lambda(y,z).                    \tag{2}
$$

Indeed, take currents on $\Lambda,B_r$ with sources $0,z$ and $\varnothing$, respectively. The odd edges of the first contain a path from $0$ to $z$. Choose a simple such path deterministically from the parities alone, allowing the empty path if $z=0$. When the path stays inside $B_r$, keep just the connection event in the sum inside $B_r$ and switch $0,z$. Dropping that event after the switch yields the first term. Otherwise choose its first exit $x,y$. Summing over the odd multiplicities of $xy$ in the first current and replacing them by the sum over even multiplicities costs $\sinh K_{xy}/\cosh K_{xy}$. The outside edge has no copies in the second current. For the specified exit, the parities at all other edges determine the original selection, so no multiplicity is lost. The resulting first sources are $0,z,x,y$ modulo two. Keep just the connection of $0$ to $x$ in the sum inside $B_r$, switch these endpoints and drop the connection constraint. This gives the second term after division by the two empty-source partition sums. This argument also counts excursions leaving and reentering $B_r$ when $z$ is inside.

Sum (2) over $z$, then exhaust $\Lambda$ at fixed subcritical $\beta$. Each $x$ on the shell $\|x\|_\infty=r\ge1$ has at most three outgoing neighbours. For $1\le r\le R$,

$$
 \chi\le\chi_R+3\chi\sum_{\|x\|_\infty=r}G_{B_R}(0,x).
$$

Averaging over $r$ gives $\chi\le\chi_R+3\chi(\chi_R-1)/R$, proving (1). Take the limit to the critical point by finite-volume continuity, then use monotonicity above it.

**Consequences for inversion.** If $R\ge6M$ then $\chi_R\ge\chi/2$ whenever $\chi\le2M$. In particular

$$
 b(M)\le b_R(M)\le b(2M)<\beta_c.                              \tag{3}
$$

The estimates do not use a correlation length or any fitted scale.

## 3. Finite windows for both lower and upper powers

For $n=1,2,\ldots$ take $M_n=2^n$, $R_n=24 M_n$ and form the positive number

$$
 W_n(J)=b_{R_n}(4M_n)-b_{R_n}(M_n).
$$

Each window uses only two finite-volume susceptibility tests in the same cube. By (3),

$$
 b(4M_n)-b(2M_n)\le W_n\le b(8M_n)-b(M_n).
$$

Consequently, for $S_N=\sum_{n\ge N}W_n$,

$$
 d(2^{N+1})\le S_N\le 3d(2^N).                                \tag{4}
$$

The inequalities imply the exact identities

$$
 \underline\gamma=\liminf_N\frac{N\log2}{\log(1/S_N)},\qquad
 \overline\gamma=\limsup_N\frac{N\log2}{\log(1/S_N)}.             \tag{5}
$$

Indeed inversion makes the thermal ratios $\log M/\log(1/d(M))$. Monotonicity of $d$ brackets arbitrary $M$ between consecutive dyadic tests, whose numerators have ratio tending to one. The fixed shift and multiplicative factor in (4) do not change either envelope.

**Transfer theorem.** Suppose $d_0(M)\le C M^{-a}$ for some $a>0$ at one fixed shape $J^{(0)}$. At a second fixed shape $J^{(1)}$, suppose

$$
 \log(W_n(J^{(1)})/W_n(J^{(0)}))=o(n).                          \tag{6}
$$

Then the two lower powers agree and the two upper powers agree. Existence of the susceptibility exponent transfers in either direction.

To prove this, let $0<\theta<1$ and choose $0<\eta<a\theta\log2$. By (4) and (6), for all sufficiently large $N$,

$$
 S_N^{(1)}
 \le \sum_{n\ge N} e^{\eta n} W_n(J^{(0)})
 \le (S_N^{(0)})^{1-\theta}(3C)^\theta
                      \sum_{n\ge N}e^{-(a\theta\log2-\eta)n}.
$$

Thus $S_N^{(1)}$ also decays at least exponentially, allowing the reversed estimate. Sending $\theta$ to zero gives a ratio of the two logarithms tending to one and proves the assertion. The proof does not require lower bounds on individual windows. Closely spaced susceptibility levels could be crossed unusually rapidly.

This moves the level argument of [#5389, §3](https://github.com/fykuang02/PC-627/blob/465a412d89dd289be4a3969f1df768d729098a6f/levels.md) to cubes of explicit linear size in the target susceptibility. The [thermal estimate](thermal.md) verifies the power input for every fixed positive shape. Equation (6) is still an estimate to prove. The use of finite volumes does not by itself make large values of $n$ computationally tractable.

## 4. A random-current interpretation

For a subcritical coupling vector $K$ write $G(a,b)$ for the infinite-volume two-point function. The switching rule gives

$$
 0\le\operatorname{Cov}(\sigma_y\sigma_z,\sigma_a\sigma_b)
 \le G(y,a)G(z,b)+G(y,b)G(z,a).
$$

Indeed the covariance retains the configurations with sources $y,z,a,b$ and $\varnothing$ in which $a,b$ are disconnected in the sum. Each must have one of the two cross pairings. Switch the endpoints of one pair and drop disconnection for an upper bound. The argument starts in finite free volume and includes coincident vertices by parity cancellation. Summing over $z$ and over translated edges $a,b=a+e_i$ at $y=0$ bounds $\partial_{K_i}\chi$ by $2\chi^2$. For local uniform domination use the upper corner of a small closed subcritical coupling box and Griffiths monotonicity. Fixed finite spin moments converge locally uniformly there by uniqueness and compactness, or by sandwiching between finite free and plus moments. Thus the differentiated series converges locally uniformly. Strict positivity follows from the single term $a=y=0,\ z=b=e_i$ of variance $1-G(0,e_i)^2>0$.

Take independent random currents rooted at $a=0$ and $b=e_i$. Choose the first sink $y$ with probability $G(a,y)/\chi$ and the second sink $z$ independently with probability $G(b,z)/\chi$. The current sources are respectively $a,y$ and $b,z$. Define

$$
 A_i(K)=\Pr(a\not\leftrightarrow b\text{ in the sum of the currents}),\qquad
 A_J(u)=\sum_i J_i A_i\big(b(e^u)J\big).
$$

The sum graph, including all its components, is used here. Checking whether the two separate source components overlap could miss paths which alternate between the two currents.

Retaining disconnection in the preceding switching calculation and translating the edge to $0,e_i$ yields exactly

$$
 \partial_{K_i}\chi=2\chi^2 A_i(K),\qquad
 \frac{d\chi}{d\beta}=2\chi^2 A_J(\log\chi).                    \tag{7}
$$

The factor two comes from the two cross pairings after summing over ordered sinks. For infinite-volume passage one can first restrict the sinks to a fixed finite set by summability of $G$. For fixed sinks the connection event is approximated by its version in a large box. Switching $a,t$ gives

$$
 G(a,y)G(b,z)\Pr^{ay,bz}(a\leftrightarrow t)
 \le G(y,t)\langle\sigma_a\sigma_b\sigma_z\sigma_t\rangle
 \le G(y,t).
$$

The same upper estimate holds before exhaustion with the infinite-volume bound on the right, and the distant sum vanishes. For fixed sources, current laws on any finite set of edges converge by the expansion of the probabilities of specified copy counts as partition-sum ratios with those edges removed. Equivalently, the joint factorial moment of orders $k_e$ is $\prod_e K_e^{k_e}$ times the ratio of the spin moment with sources toggled by the boundary of $k$ to the original source moment. These moments converge and have exponential generating functions bounded on compact sets for fixed sources at positive couplings. At $u=0$ use the right limit in (7).

**Bridges.** Alternatively choose a single sink $x$ with probability $G(0,x)/\chi$ and use two currents with sources $0,x$ and $\varnothing$. Let $C$ be the cluster at zero in their sum and $P_i$ the number of individual copies parallel to axis $i$ whose removal disconnects $0,x$. For $x=0$ use $P_i=0$. Then

$$
 \mathbb E|C|=\chi,\qquad
 \mathbb E P_i=K_i\partial_{K_i}\log\chi,\qquad
 \frac{d\log b(e^u)}{du}=\frac{1}{\mathbb E\sum_i P_i}.          \tag{8}
$$

For the first formula switch $0,t$ on the event $0\leftrightarrow t$. After switching the sources are $x,t$ and $0,t$, so this event is automatic. Summing the resulting $G(x,t)G(0,t)/\chi$ over $x,t$ gives the claim. For a separating bridge $a,b$, there is exactly one copy on its edge, of the first color by parity across the cut. Its removal leaves the four sources $0,x,a,b$ in the first current and $a,b$ disconnected in the sum. Conversely those configurations become precisely the marked separating bridges on adding one first-color copy, costing $K_{ab}$. Summing the covariance identity proves the second formula. The local switching and copy-removal identities hold in finite boxes. For the first equality in (8), one needs the constant row sum as well. More precisely, in a finite free graph let $\chi_\Lambda(t)=\sum_x G_\Lambda(t,x)$ and choose the sink with denominator $\chi_\Lambda(0)$. The same switch gives

$$
 \mathbb E_\Lambda |C_0| =
 \frac{\sum_t G_\Lambda(0,t)\chi_\Lambda(t)}{\chi_\Lambda(0)}.
$$

For example, on a three-site path with the middle site as root and $s=\tanh K$ on each edge, the middle and end row sums are $1+2s$ and $1+s+s^2$. The difference from the middle row sum is $-2s^2(1-s)/(1+2s)$. In the translation-invariant infinite-volume model the row sums all equal $\chi$. Each fixed edge event passes to the limit by the same connection-tail bound. The series are nonnegative and summable by (7). Differentiation gives the last formula at $u>0$.

## 5. A forward integral with a converse

Define

$$
 H_J(U)=1+\int_0^U\frac{dv}{A_J(v)}
       =1+2\int_0^{b(e^U)}\chi(\beta)\,d\beta .
$$

The equality follows from (7). Only levels **at or below** the specified target occur, and neither integral requires $\beta_c$. The exact identity and an equivalent finite test are

$$
 \limsup_{U\to\infty}\frac{\log H_J(U)}{U}
       =1-\frac1{\overline\gamma},\qquad
 H_J^{\rm fin}(U)=1+2\int_0^{b_R(e^U)}\chi_R(\beta)\,d\beta,
 \quad R=\lceil 6e^U\rceil.                                    \tag{9}
$$

If $\overline\gamma<\infty$, the limit of $\log H_J(U)/U$ exists if and only if the thermal susceptibility exponent exists. In that case the limit is $1-1/\gamma$. All these statements hold unchanged with $H_J^{\rm fin}$ in place of $H_J$. Thus a ratio of the finite forward integrals equal to $\exp(o(U))$ at two fixed shapes suffices for agreement of their upper powers, and transfers existence and the value of any finite exponent. If finite exponents exist at both shapes, this comparison is also necessary for equality.

**Proof.** Put $F=1/A_J$ and $D(U)=2d(e^U)$. Then $F\ge1/\sum_i J_i$ and

$$
 D(U)=\int_U^\infty e^{-v}F(v)\,dv.
$$

Consequently $\lambda=\liminf(-\log D(U))/U=1/\overline\gamma\in[0,1]$. If $D(U)\le C e^{-aU}$, each unit interval $[k,k+1]$ contributes at most $e^{k+1}D(k)$ to $H$. Taking $a<\lambda$ gives $\limsup\log H(U)/U\le1-\lambda$. Conversely, if $H(U)\le C e^{pU}$ with $p<1$, summing unit intervals from $U$ to infinity gives $D(U)\le C' e^{-(1-p)U}$. These two bounds prove (9), including the endpoint cases.

When $D(U)=\exp(-\lambda U+o(U))$ with $\lambda>0$, for every $0<\delta<1$,

$$
 H(U)\ge e^{(1-\delta)U}\big[D((1-\delta)U)-D(U)\big].
$$

This gives the matching lower limit as $\delta\downarrow0$. Conversely, if $H(U)=\exp(pU+o(U))$, $0<p<1$, use

$$
 D(U)\ge e^{-(1+\delta)U}\big[H((1+\delta)U)-H(U)\big].
$$

For $p=0$ the lower bound on $F$ suffices instead. Finally (1) and (3) imply

$$
 H_J(U)/2\le H_J^{\rm fin}(U)\le H_J(U+\log2).
$$

The reverse bracketing follows by shifting $U$ in these inequalities. They give the same lower and upper logarithmic growth rates for the two functions. This proof requires no regularity of the instantaneous rate $F$.

A consequence for testing a putative failure is particularly simple. If the two finite exponents exist and $p_j=1-1/\gamma_j$ with $p_1>p_0$, then for every $0<\delta<1$,

$$
 \liminf_{U\to\infty}\frac1U\log
 \sup_{(1-\delta)U\le v\le U}\frac{A_{J^{(0)}}(v)}{A_{J^{(1)}}(v)}
 \ \ge\ p_1-p_0 .
$$

Indeed, the numerator integral of $1/A_{J^{(1)}}$ on this window has rate $p_1>0$, and the denominator integral of $1/A_{J^{(0)}}$ is bounded above by $H_{J^{(0)}}(U)$. Thus different exponents would force an exponentially large separation of the current disconnection rates somewhere in every sufficiently large such band of log levels. The locations may vary with the band.

## 6. What local response comparisons miss

An analytic diagnostic shows why a comparison of the **relative** directional responses at each shape alone cannot prove the missing cross-shape estimate. For $K_i>0$ and $q=\sum_i K_i<1$ put

$$
 g=2-\tfrac12\sum_i K_i^2,\qquad X=(1-q)^{-g}.
$$

This symmetric function has $X(0)=1$, $\partial_i X(0)=2$ and

$$
 B_i=\frac{\partial_i X}{2X^2}
   =\frac{(1-q)^{g-1}}2
     \left[g-K_i(1-q)\log\frac1{1-q}\right].
$$

Since $3/2\le g\le2$ and $s\log(1/s)\le1/e$ on $(0,1)$, with $c=(3/2-1/e)/2$ one has $cX^{-1/2}\le B_i\le1$ and $B_i/B_j\ge c$. Even the weights $K_i\partial_i X/\sum_j K_j\partial_j X$ converge to $J_i/\sum_j J_j$ along $K=\beta J$, the exact critical-temperature elasticities in this example. Yet the power is $2-\sum_i J_i^2/(2(\sum_i J_i)^2)$, which varies with the fixed shape. This function is an example about the logical strength of the inequalities. It does not claim to be an Ising susceptibility or to have a current representation.

For the Ising model, a remaining step is to exploit the actual interaction of the two currents to compare their disconnection rates across different fixed shapes, or to prove the finite-window comparison (6). Neither follows from the reciprocal estimate alone. No simulation, bootstrap estimate or fitted exponent enters the argument.
