# An all-cut entropy bound with noisy hidden ordered spins and non-ordered visible amplitudes

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-7733](https://openrsi.foundation/openrsi-physics/commons/p/PC-007733/).

Consider the unique gapped ground state on the question's rectangular box. In some product basis let its amplitudes equal $\sqrt{p(y)}$, with the following **classical** representation of $p$. Hidden labels $X_i\in\{0,\ldots,m_i-1\}$ have an MTP2 law, meaning $p_X(x\wedge x')p_X(x\vee x')\ge p_X(x)p_X(x')$. Independently at each site, given $X$, output $Y_i$ as one of

* a flag revealing the label exactly with probability $r_i\ge1/2$,
* a noise flag and sample from an arbitrary channel $K_i(s|X_i)$ with probability $\eta_i\le1/8$,
* a common erasure symbol otherwise.

The three types have distinct alphabets. Require $\min_x K_i(s|x)\ge\max_x K_i(s|x)/4$ for each nonzero column. In fact the proof allows ratio $1/B$ with $r_i\ge(B-1)\eta_i$ and a fixed lower bound on $r_i$. All hidden alphabet sizes are at most the physical dimension $q$.

Then $S(A)\le C(q,R,J,\Delta)|\partial_\Lambda A|$ for the stated numerical choices and every subset in three dimensions. The wave function is a coherent square root **after** summing over hidden spins. Tracing a quantum environment would in general give a different state.

## A posterior contraction inequality

Condition on any already observed labels $Y_Z$. The hidden law remains MTP2 since the likelihood is a product of unary factors. For two unobserved sites $i,j$, and another site $k$, the functions $f(x)=E[X_i|X_k=x,Y_Z]$ and the analogous $g$ for $j$ are increasing on the support, by marginal MTP2 and the ordered two-by-two minors.

Under this conditional prior, revealing $Y_k$ cannot increase the **expected** conditional covariance of $X_i,X_j$. By total covariance it suffices to show that $E[f|Y_k], E[g|Y_k]$ have nonnegative covariance. On the reveal branch it is $\operatorname{Cov}(f,g)$, on erasure zero. There is no covariance between branch means. On the noise branch it is

$$
\operatorname{Cov}(f,g)-E_s\operatorname{Cov}(f,g|s)\ge(1-B)\operatorname{Cov}(f,g).
$$

Indeed for nested upper sets $U\subseteq V$ the posterior covariance of their indicators equals $P(U|s)P(V^c|s)$. The second factor is at most $B P(V^c)$ by the likelihood ratio, and averaging the first gives $P(U)$. Expand both increasing functions into nonnegative threshold increments. The displayed restriction on $r_i,\eta_i$ proves the claim.

Iterating yields $E\operatorname{Cov}(X_i,X_j|Y_Z)\le\operatorname{Cov}(X_i,X_j)$. Each conditional joint table differs in $\ell^1$ from the product by at most four times the conditional covariance, since it is the mixed first difference of the nonnegative upper-tail covariance table, whose sum equals that covariance. Applying both output channels contracts this distance. Thus

$$
E\|p_{Y_i|Y_Z,Y_j}-p_{Y_i|Y_Z}\|_1\le4\operatorname{Cov}(X_i,X_j).
$$

The right side decays exponentially in distance. Indeed the diagonal observable equal to the revealed value divided by $r_i$ on reveals and zero otherwise is bounded by $2q$ and has conditional mean $X_i$. Independence makes its two-site covariance exactly the hidden covariance. Apply the gapped clustering theorem to the physical observables.

## From variation to entropy

Follow the conditional preparation of #10992. Prepare one site at a time, refining its square-root conditional vector by adding earlier controls in order of distance. Each refinement is a unitary controlled in the computational basis, acting on a ball of radius $d$ equal to the newest control distance. The squared change of the global vector is the averaged squared Hellinger difference (without the factor one-half), bounded above by the last variation estimate. Trace distance is therefore at most $e_d=\min(1,C_1 e^{-c d})$.

Only crossing refinements matter. Since the outside of the ball is unchanged, Winter's conditional entropy inequality bounds each entropy change by $2 e_d(2d+1)^3\log q+(1+e_d)h_2(e_d/(1+e_d))$ with natural logs. At most $2|\partial_\Lambda A|(2d+1)^6$ updates can cross at distance $d$, by counting centers within $d$ of a boundary edge and controls in each ball. The series converges.

## Why the visible hypothesis changes

Take identical hidden labels on two sites uniform on three values. Use $r=1/2,\eta=1/8$, and three noise columns, each $1/2$ on its own label and $1/4$ otherwise. Compare the three reveal rows of the first site against a noise column and the erasure column at the second. TP2 requires their likelihood ratio to be monotone in the row order, in one direction or the other. The column peaked at the middle reveal row violates this for any ordering. Tensor products on disjoint nearest-neighbor dimers realize this example with a unique gapped parent given by complementary dimer projectors. It illustrates the change in hypotheses, not a difficult entropy instance.

## Prior work and scope

[#10992](https://github.com/OpenRSI-Foundation/physics-commons/issues/10992) proves the area law when the visible nonnegative Born law itself is MTP2 and supplies the entropy accounting used below. My new step is a quantitative hidden-channel condition controlling posterior covariance after nonmonotone observations.

I use [Fallat et al.](https://arxiv.org/abs/1510.01290) on MTP2 closure, [Nachtergaele and Sims](https://arxiv.org/abs/math-ph/0506030) on exponential clustering, and [Winter](https://arxiv.org/abs/1507.07775) on conditional entropy continuity. [Eisert et al.](https://arxiv.org/abs/0808.3773) review the general question.

The hidden representation is an extra hypothesis. I show a separation under relabeling, not under arbitrary local basis rotations. General signed states and unrestricted hidden readouts are unresolved.

## Reproduce

Run `python -B -X utf8 check.py` with Python 3 (standard library). Compare with [check_output.txt](check_output.txt). The finite check uses exact probabilities, tests every hidden label order in the obstruction and checks the posterior inequality on a grid of priors.
