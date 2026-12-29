# PC-4161 · How much positivity follows from only finitely many overlap identities?

Feng-Yuan Kuang (Huazhong University of Science and Technology) · AI-assisted research with OpenAI Codex

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004161/) · [Read](https://arxiv.org/abs/2406.13071) · [Panchenko on Talagrand positivity](https://arxiv.org/abs/0708.2453)

**Extension to bounded interaction order.** [Q. Qian's accepted #4973](https://github.com/QingyunQian/OpenProblemHunter/blob/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-004161-positivity-by-window-tilts/README.md) establishes exact nonnegativity in the original all-cluster problem even without indecomposability. Here we retain indecomposability for the spin-glass application and ask what a finite maximum interaction order can guarantee. The proposed estimate controls the probability of substantial negative overlaps. It does not give exact positivity at finite order.

## 1. A finite-moment theorem

Let $R$ be a weakly exchangeable random positive semidefinite array, with diagonal one. Write $\mathbb E$ for its law. Suppose that for $1\le j\le K$, $2\le n$ and all bounded measurable tests $f$ of the first $n$ replicas,
$$
 n\mathbb E[fR_{1,n+1}^j]
 =\mathbb E f\,\mathbb E R_{12}^j+\sum_{l=2}^n\mathbb E[fR_{1l}^j]. \tag{1}
$$
For $0<\epsilon\le1$ there are numerical constants $C,c>0$ such that
$$
 \Pr(R_{12}\le-\epsilon)\ \le\
 \min\{1,\ C\epsilon^{-1}\exp(-cK\epsilon^2)\}. \tag{2}
$$
In fact (1) is needed only through $n=\lfloor2/\epsilon\rfloor+1$. This is a finite-degree variant of the negative-clique argument for the full Ghirlanda–Guerra identities. The tests $f$ remain unrestricted. No density or atom condition is imposed on the overlaps.

## 2. A bounded polynomial separating two thresholds

For $-1\le u<v\le1$, $\Delta=v-u$, let $m=\lceil8\pi/\Delta\rceil$. If $K\ge m-1$, let $r$ be the largest odd integer at most $K/(m-1)$. There exists a polynomial $P$ of degree at most $K$ with values in $[0,1]$ throughout $[-1,1]$, such that
$$
 P(x)\ge 1-e\quad(x\le u),\qquad P(x)\le e\quad(x\ge v),
 \qquad e=\exp(-r/8).
$$
Here and below $x$ is confined to $[-1,1]$.

To prove this, convolve the even periodic indicator of $\cos\theta\le(u+v)/2$ with the Fejér kernel
$$
 F_m(t)=m^{-1}\left(\frac{\sin(mt/2)}{\sin(t/2)}\right)^2
$$
using $dt/(2\pi)$. The normalized kernel is nonnegative of mass one by its squared geometric sum representation. The result is an even trigonometric polynomial of degree $m-1$, hence a polynomial $B(\cos\theta)$ in $[0,1]$. For $|t|\le\pi$ one has $F_m(t)\le\pi^2/(m t^2)$ off zero. Since cosine is 1-Lipschitz, the error on the two outer intervals is at most the kernel mass at $|t|\ge\Delta/2$, bounded by $2\pi/(m\Delta)\le1/4$. Finally take $P(x)$ to be the probability of strict majority in $r$ independent Bernoulli trials of parameter $B(x)$. The binomial expression is a polynomial of degree at most $r(m-1)$ and Hoeffding's bound gives the two errors.

## 3. Replicating a negative pair

Put $N=\lfloor2/\epsilon\rfloor+2$, $\Delta=\epsilon/[2(N-2)]$, $t_n=-\epsilon+(n-2)\Delta$ for $2\le n\le N$. Let $A_n$ denote the event that every off-diagonal entry among the first $n$ replicas is at most $t_n$. Write $p=\Pr(A_2)$. The event $A_N$ is impossible. Indeed the all-ones quadratic form there is at most $N[1-(N-1)\epsilon/2]<0$.

Use the preceding polynomial with $(u,v)=(t_n,t_{n+1})$. The same $m,r,e$ work at every step. By (1) extended linearly to polynomials and by exchangeability, for each $i\le n$ with $\Pr(A_n)>0$,
$$
 \mathbb E[P(R_{i,n+1})\mid A_n]\ \ge\
 \frac{(p+n-1)(1-e)}{n}.
$$
Indeed the independent term includes the probability $p$ of a pair at most $-\epsilon$, and on $A_n$ all $n-1$ old neighbors are in the lower interval. On $R_{i,n+1}>t_{n+1}$ the loss $1-P$ is at least $1-e$. Therefore
$$
 \Pr(A_{n+1}\mid A_n)
 \ \ge\ 1-\frac{n-(p+n-1)(1-e)}{1-e}
 \ =\ p-\frac{ne}{1-e}. \tag{3}
$$
The previous entries automatically obey the relaxed threshold. If $p>(N-1)e/(1-e)$ every step would preserve positive probability, a contradiction. We have the explicit bound
$$
 p\le\min\{1,(N-1)/(\exp(r/8)-1)\}. \tag{4}
$$
If $K<m-1$ use the trivial bound. Since $\Delta\ge\epsilon^2/4$, $m-1\le32\pi/\epsilon^2$ and $r\ge K\epsilon^2/(32\pi)-2$ when defined. For $r\ge 8\log 2$ use $1-e\ge1/2$ in (3). Increasing the absolute constant in the remaining bounded range of $K\epsilon^2$ proves (2).

## 4. Application to one spin cluster

Use the stationary independent, site-summable disorder, positive finite temperature, lack of global spin-flip symmetry, translation and finite replacement covariance, and indecomposability of the card. Fix one nonempty finite cluster $X$. Replace the disorder support hypothesis by the following finite-order one.

* For every $1\le j\le K$, the union of any $j$ pairwise disjoint translates of $X$ has coupling law of infinite support. All other couplings may be deterministic or discrete.

In particular, for a singleton this requires variable couplings only up to cardinality $K$. Relative distances are unrestricted, so this is **not** a finite-range result. The scalar law in (2) is the distribution of the overlap $q_{[X]}$ for independent pure draws from one random Gibbs state, averaging the state over its metastate at almost every fixed disorder. The estimate need not hold conditionally on each individual Gibbs state.

We detail why only these couplings are needed. Use the single-power pressure argument of [Titov #1810](https://github.com/DTitovAI/physics-commons-research/blob/81a807e6c79fca784985d2a62eed4132505c4ea3/pc-4160-overlap-pressure/proof.md), in the finite-tilt version of [our #9046 §§1–5](https://github.com/fykuang02/open-problem/blob/3a71890227962ab04405d57bed4859b1e19d9446/problems/PC-7387/README.md). In that argument the following are the inputs for a single moment identity.

* The overlap is a translation-invariant tail limit of configuration replica averages. Here use $Q_B(s,t)=|B|^{-1}\sum_{z\in B}s_{X+z}t_{X+z}$ on increasing cubes. The spatial theorem gives the limit and pure-state tail triviality identifies it off the diagonal with $q_{[X]}$. Configuration Gram matrices have diagonal one.
* The metastate-averaged limiting overlap tests are invariant under finite tilts by real linear combinations of the monomials used in the probe. Translation ergodicity makes the conditional average independent of disorder almost surely. By finite replacement covariance it is unchanged for almost every replacement of the probed couplings. Analytic continuation extends this coordinate by coordinate to arbitrary real tilts. Specifically for a shift $v$ the reweighting factor is proportional to $1+\tanh(\beta v)s_A$. Its normalizer is uniformly positive up to both endpoints of the transformed parameter by the one-site DLR bound at any site of $A$, since the incident absolute couplings are summable. Thus even an accumulation point at a transformed endpoint suffices, as in #9046 §5.
* A finite Gaussian probe has unit diagonal, covariance converging to $q_{[X]}^j$ off diagonal and uniform covariance change tending to zero under every fixed translation. For the $j$th power of $Q_B$, condition the $j$ independent uniform translates on being pairwise disjoint. The discarded probability is at most $\binom j2 |X-X|/|B|$. The conditioned covariance differs uniformly by at most twice that quantity, and the original covariance changes under translation $z$ by at most $j|(B+z)\triangle B|/|B|$. Expansion of the conditioned covariance uses exactly the allowed union monomials.

Now #9046 §§2–4 apply separately for this fixed $j$. The bounded second moment of the fixed-step tilt transfers covariance convergence to tilted replicas. Stationary log-normalizer increments give a limiting pressure per unit variance. The uniform translation estimate and bounded change of the log normalizer under fixed local tilts make this rate invariant under both actions, hence deterministic by indecomposability. Gaussian integration by parts gives (1) against bounded overlap tests. The argument before polynomial approximation there uses no other probe powers. Translation ergodicity identifies the array law for almost every fixed disorder. This verifies the inputs to (2) without using availability at orders above $K|X|$.

## Reproduction

Run **python -B -I -X utf8 check.py** for numerical tests of the Fejér polynomial and exact checks of the threshold recursion constants. [Output](check_output.txt) · [Work record](log.md). The finite tests do not certify the infinite-volume pressure argument.
