# PC-7388 · A truncated bond criterion excluding both infinite types

**Exclusion theorem for a subclass.** Under the assumptions of [the mixed-spin question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007388/), put $h_X=\beta J_X$ and
$$
 b_X=(\log 2)\Pr(|h_X|>1)
       +8\mathbb E[h_X^2 1_{\{|h_X|\le1\}}]
       +|\mathbb E[h_X 1_{\{|h_X|\le1\}}]| .
$$
Write $X\pitchfork B$ when $X$ meets both $B$ and its complement. If along some increasing finite exhaustion
$$
 \sup_B\sum_{X\pitchfork B} b_X<\infty,                                      \tag{1}
$$
then almost every Gibbs state sampled from **any** such metastate is pure. In particular neither type II nor type III can occur, even in a dispersed metastate. No second moment of the couplings is required. The condition allows an infinite expected absolute interaction across a half-line cut. An explicit example follows below.

[Read's complexity bounds](https://arxiv.org/pdf/2108.11849) use mutual information and, for centered bonds, sums of variances across cuts. [Read's structural analysis, Theorem 4 (NS07)](https://arxiv.org/pdf/2406.13071#page=42) explains the constraint on atoms of the metastate-average state. We combine a different cut estimate, charging large interactions by the rank of their inside spin parities, with a direct atom argument so there is no finite-variance requirement hidden in the application of a structural theorem. This concerns realizability, independently of any cascade classification.

## 1. One bit can shield a large interaction

At fixed disorder $J$ let $\rho=\int\Gamma\,\kappa_J(d\Gamma)$ be the metastate-average Gibbs state. Write $S$ for spins in $B$, $O$ for all outside spins, and $a_X(S),d_X(O)$ for their respective products on the two parts of a crossing set. For each strong crossing $|h_X|>1$, reveal $a_X(S)$. Denote the vector of these parities by $A$. There are almost surely only finitely many strong crossings for a finite $B$ by absolute summability. Their incidence vectors inside $B$ have binary rank $r_B$, so $H_\rho(A)\le r_B\log 2$.

Given $A$ and $O$, every strong term is constant as a function of the remaining spin choices. In the DLR conditional law on $S$ the dependence on $O$ is therefore only through $\sum_{\rm weak} h_X a_X d_X$, where weak denotes the remaining crossings. We claim
$$
 I_\rho(S;O)\le r_B\log 2+\sum_{\rm weak} h_X F_X(J),\qquad
 F_X=\mathbb E_\rho[\operatorname{Cov}_\rho(a_X,d_X\mid A)] .                  \tag{2}
$$
Indeed $I(S;O)=I(A;O)+I(S;O\mid A)$. Given $A$, use an independent copy $O'$ from the conditional marginal. Convexity in the second argument bounds the remaining information by the average relative entropy between the conditional spin laws at $O$ and $O'$. The two log partition functions cancel upon averaging. The linear terms give exactly the conditional covariances in (2). Absolute summability justifies the sum. In particular $|F_X|\le1$.

## 2. Cancelling the weak contributions in the disorder average

Fix $X$ and all couplings except $h_X$. Throughout the weak interval the list defining $A$ is fixed. By covariance, for almost every base value the metastate at almost every replacement $t$ is obtained by tilting **each** sampled Gibbs state by the change in $t$ times $a_X d_X$. Interpolate using this same tilt even if the marginal support has gaps. The average law $\rho_t$ has a signed derivative dominated in absolute value by $2\rho_t$, because each tilted state's logarithmic derivative is $a_Xd_X-\Gamma_t(a_Xd_X)$.

This implies $|F_X'(t)|\le8$. The derivative of $\mathbb E_{\rho_t}a_Xd_X$ costs at most two. In the subtracted term
$$
 \sum_c \frac{\rho_t(a_X 1_{\{A=c\}})\,\rho_t(d_X 1_{\{A=c\}})}
                  {\rho_t(A=c)}
$$
each numerator derivative and the denominator derivative cost at most $2\rho_t(A=c)$ after the quotient rule. Zero-probability patterns stay null. This proof does not tilt the average state as though it were one sampled Gibbs state.

Write $F_X(0)$ for the interpolated value at zero, which is fixed conditional on the other bonds (the reference base can be fixed on a full-measure slice). Independence and the Lipschitz bound give
$$
 \mathbb E[1_{\{|h_X|\le1\}} h_X F_X(h_X)]
 \le |\mathbb E[h_X 1_{\{|h_X|\le1\}}]|
      +8\mathbb E[h_X^2 1_{\{|h_X|\le1\}}].
$$
The absolute first moments permit termwise averaging for each finite $B$. Thus $\mathbb E I_\rho(S;O)\le\sum_{X\pitchfork B} b_X$. One can keep the sharper $\mathbb E r_B\log 2$ in place of the sum of strong-bond costs.

## 3. From bounded information to purity

Let $Y$ be the pure component in the decomposition of $\rho$. It can be read from the tail of a sample: the finite-volume conditional Gibbs laws given the exterior converge on every cylinder by reverse martingale convergence, and the resulting tail-conditioned state is extremal almost surely. In particular every finite partition $Z$ of $Y$ is determined by $O$. Therefore
$$
 I_\rho(S;Z)\le I_\rho(S;O),\qquad I_\rho(S;Z)\longrightarrow H_\rho(Z).
$$
The second assertion uses that the increasing inside spins eventually determine $Z$. Take nested finite partitions from a countable separating family of cylinder tests on $Y$, common to all disorder realizations. Condition (1), Fatou and monotone convergence bound the expected limiting partition entropy. For each $Y$ its cell probability decreases to the probability of its singleton, so this forces the law of $Y$ to be purely atomic with finite entropy almost surely. Denote its atoms at fixed typical $J$ by $\Psi_i$. The unique decomposition of $\rho$ is the average of the decompositions of $\Gamma$. Consequently almost every sampled $\Gamma$ has weights $w_i$ on this same countable list.

Finite entropy alone still permits infinitely many such weights. The following step is essential.

## 4. A collision identity eliminates mixing on the list

Draw two Gibbs states independently from $\kappa_J$ and one spin configuration from each. Consider the event that their tail-conditioned pure states coincide. This event is translation covariant and unchanged under finite changes of couplings for the same two configurations. Indeed the conditional laws in all sufficiently large boxes are then related by a fixed local normalized tilt. Their limits are carried bijectively to each other by this tilt. One may declare the event false when a limit fails. For translation covariance one may use almost-sure agreement of the martingale limits over the countably many translated exhaustions.

The conditional probability of coincidence is thus constant in almost every $J$ by translation ergodicity of the independent disorder. At fixed typical $J$ the same probability remains unchanged upon tilting each Gibbs state by any common finite spin potential $V$. To justify this last assertion, disintegrate in the finite list of couplings of the monomials of $V$. For almost every outside realization and typical base values, coupling covariance and the invariant event give constancy at product-almost every replacement vector. Its probability calculated by tilting from the base is real analytic in all shifts, because denominators are bounded away from zero on compact real sets uniformly in the states. Continue one coordinate at a time by Fubini and the identity theorem, using the marginal supports without isolated points. Intersect over the countably many finite monomial lists. No Gaussian component is used.

For any bounded real sequence $v_i$, approximate the tail function $v_Y$ in $L^1(\rho)$ by its bounded conditional expectations on finite inside spins. The identity extends to this tilt: integrated over $\kappa_J$, the variation of a normalized tilt is bounded by a constant depending only on $\|v\|_\infty$ times the $L^1(\rho)$ approximation error. Apply this twice to the product. On a pure component the tilt is constant. Thus with
$$
 p_i(v)=\frac{w_i e^{v_i}}{\sum_j w_j e^{v_j}},\qquad
 m_i(v)=\int p_i(v)\,\kappa_J(d\Gamma),
$$
the quantity $\sum_i m_i(v)^2$ is constant over bounded $v$.

Differentiate at $v$ in the fixed direction $m(v)$. The derivative divided by two is
$$
 \int \operatorname{Var}_{i\sim p(v)}[m_i(v)]\,\kappa_J(d\Gamma)=0.
$$
All sums can be differentiated by domination since the direction is bounded and the weights sum to one. Thus two indices co-occurring with positive probability must have equal $m_i(v)$ and $m_j(v)$ at both $v=0$ and $v=1_{\{i\}}$. But increasing only $v_i$ strictly increases $m_i$ when co-occurrence has positive probability, and cannot increase $m_j$. This contradiction excludes each pair. Countability proves purity, and then the overlap representation has only one point per sampled Gibbs state.

## 5. An admissible example outside both cut sums

On $\mathbb Z$ take independent pair couplings at separation $r\ge1$ distributed as $r^{-3/2}Y$, where $Y$ has a fair sign and $\Pr(|Y|>u)=u^{-3/2}$ for $u\ge1$. For every other nonempty shape $X$ use a centered independent Gaussian with standard deviation $2^{-4(1+\operatorname{diam}X)}$, including single-site fields. This breaks global spin reversal. All supports have no isolated points. The first moments through a site are summable, using at most $(r+1)2^{r+1}$ clusters of diameter $r$ there. Pair variances are infinite. The expected sum of absolute pair couplings across a half-line cut diverges as $\sum_r r\,r^{-3/2}$.

Nevertheless for any fixed $\beta$ the pair cost is $O_\beta(r^{-9/4})$ by integrating the truncated Pareto second moment and using symmetry. At most $2r$ translates cross an interval boundary for each shape of diameter $r$. The other shapes contribute a convergent exponential series. Thus (1) holds at every positive temperature. The result also applies to other dimensions when (1) holds, but a uniform cut condition is restrictive and generally fails for growing boxes in higher-dimensional nearest-neighbor systems. The existence or exclusion of either type in the full class remains open here.

Run `python -B -I -X utf8 check.py` with NumPy. The [check](check.py) tests the conditional entropy inequality with dependent parity constraints, the derivative for a mixture of separately tilted states, and the collision obstruction. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
