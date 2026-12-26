# PC-6420 · What can remember the initial condition after a deep quench?

**Partial result at positive temperature.** For the nearest-neighbor Edwards–Anderson heat bath started from fair independent signs, the mean of a late spin loses sensitivity to a growing, arbitrarily translated finite set of initial spins, when the two inputs share all other initial spins. The bound averages over that common fair complement and the disorder. At the same time its initial-spin Fourier expansion has an exponential degree tail uniformly in time. Together these bounds force a specific alternative. Any nonvanishing two-copy memory must be carried by bounded-degree, spatially dispersed initial-spin functions. It would survive independent resampling of any fixed fraction less than one, but yield decorrelation between sufficiently separated observation times.

These conclusions do not decide whether the total memory vanishes. I do not assume that late-time limit points are Gibbs states. For context see [Newman and Stein on equilibrium states and dynamical chaos](https://arxiv.org/abs/cond-mat/9809375), [the pure-state question](https://arxiv.org/abs/0710.0633) and [the zero-temperature twin experiment](https://arxiv.org/abs/1601.00105). Positive temperature matters in the information estimate.

## Statement

Take $d\ge2$, fixed $0<\beta<\infty$ and independent identically distributed symmetric bonds with $\mathbb E e^{a|J|}<\infty$ for some $a>0$. This includes Gaussian and bimodal bonds. At independent rate-one clocks replace the spin by its conditional Gibbs draw. Write $\xi$ for the initial product signs and
$$
 f_t(J,\xi)=\mathbb E_{\rm clocks,draws}[\sigma_0(t)\mid J,\xi],\qquad
 q(t)=\mathbb E f_t^2.
$$
For finite sets $A$ put $w_t(A)=\mathbb E_J|\widehat f_t(J,A)|^2$, using the orthonormal Walsh basis $\prod_{i\in A}\xi_i$. Only odd sets contribute, and $\sum_A w_t(A)=q(t)$. With constants depending on the law, dimension and temperature, put $b(t)=C(\log t)^{-1/(d-1)}$ for large $t$. Then
$$
 \begin{aligned}
 \sum_A e^{c|A|}w_t(A)&\le1\qquad(t\ge1),\\
 \sum_{A:\ A\cap W\ne\varnothing}w_t(A)
 &\le C' u\log(e/u),\qquad u=\min(1,|W|b(t)). \tag{1}
 \end{aligned}
$$
The second bound holds uniformly in the location and shape of any nonempty **deterministic** finite set $W$. Its left side is half the mean squared change of $f_t$ on independently redrawing $\xi_W$ and keeping the rest. It tends to zero for $|W|=o((\log t)^{1/(d-1)})$. The same qualitative vanishing for fixed sets holds with only a finite first moment.

## 1. Initial information per site

First use periodic tori with $V$ sites. Write $\eta_s=\sigma(s)$ and
$$
 i_V(s)=V^{-1} I(\xi;\eta_s\mid J)
$$
in nats, averaged over the disorder. Data processing makes it nonincreasing. I show $i_V(t)\le b(t)$ for arbitrarily large tori tiled by cubes of a length chosen as a function of $t$. This suffices for fixed-time local limits.

For fixed $J,\xi$ let $\rho_s$ be the law at time $s$ and $\pi$ the Gibbs measure. The relative entropy loss is the sum over sites of the reversible heat-bath dissipation. Explicitly for $h=\rho_s/\pi$ and off-diagonal transition rates $r(x,y)$ the dissipation is
$$
 \mathcal E(h,\log h)=\tfrac12\sum_{x,y}\pi(x)r(x,y)
 (h(y)-h(x))(\log h(y)-\log h(x)).
$$
Here $x,y$ are spin configurations. The identity follows by differentiation and detailed balance for $s>0$, then integration down to zero. The initial entropy cost is at most $V\log 2+2\beta\sum_e |J_e|$. Thus for some $s\in[t/2,t]$ the expected dissipation per site is at most $C/t$. For a block $B$, the terms at its sites equal the average, over $\rho_s$ on the exterior, of the block dissipation of the conditional law relative to the Gibbs law with this exterior. Indeed the common exterior density cancels in the log difference.

Tile by cubes of side $l$. Entropy subadditivity and the chain rule with enlarged conditioning give
$$
 V i_V(s)\le\sum_B
 [H(\eta_B\mid J)-H(\eta_B\mid J,\xi,\eta_{B^c})].
$$
The subscripts here refer to the time-$s$ configuration. In each block the difference is bounded by the average relative entropy of the second conditional law to **any** reference depending only on $J$ (the excess is the relative entropy of the first law to that reference). This bound and the trivial bound $|B|\log2$ can also be used separately at each fixed $J$. Take the free-boundary Gibbs measure on $B$ for the reference. Replacing it by the exterior-conditioned Gibbs measure in this upper bound costs at most $2\beta\sum_{e\in\partial B}|J_e|$ in log density.

### A block estimate that pays for the cut, not the volume

Order the sites of $B$ lexicographically. Call the block good when every prefix cut has sum of absolute couplings at most $K l^{d-1}$, each incident star (including boundary edges) has the same bound, and the total incident absolute weight is at most $K l^d$. Here $K$ is a large fixed constant. A prefix cuts at most $d l^{d-1}$ bonds, by looking on coordinate lines. Exponential moments and a union bound over cuts and stars give failure probability $\le C e^{-c l^{d-1}}$ for $d\ge2$.

On a good block, uniformly in exterior signs, with $\pi_B$ the conditional Gibbs law and $h$ a probability density relative to it,
$$
 \operatorname{Ent}_{\pi_B}(h)\le e^{C_0 l^{d-1}}\mathcal E_B(h,\log h). \tag{2}
$$
Here are details to specify the dependence on $l$. Connect a pair of configurations $x,y$ by replacing differing spins in the given order. For a directed transition $z\to z'$ at position $j$ of this path, $z$ consists of the processed prefix of $y$ and the suffix of $x$. The complementary splice $z^*$ determines the starting pair given $z,j$. Thus
$$
 \pi_B(x)\pi_B(y)\le\pi_B(z)\pi_B(z^*)e^{4\beta K l^{d-1}},
$$
since only the cut contributes and the external linear fields cancel. The flip rate is at least $\tfrac12 e^{-2\beta K l^{d-1}}$. Telescoping a function along paths, squaring with a factor at most $l^d$ and summing with weights $\pi_B(x)\pi_B(y)/2$ yields the variance bound with constant $2 l^d e^{6\beta K l^{d-1}}$ times its Dirichlet form. Put the function equal to $\sqrt h$. The scalar entropy integrand $v^2\log v^2-v^2+1$ on $0\le v\le\pi_{\min}^{-1/2}$ is bounded by $(2+\log(1/\pi_{\min}))(v-1)^2$ by its second derivative, with $\pi_{\min}=\min\pi_B$. The mean of $(\sqrt h-1)^2$ is at most twice the variance of $\sqrt h$. Now $\log(1/\pi_{\min})=O(l^d)$, and the log dissipation dominates four times the Dirichlet form of $\sqrt h$. Absorbing polynomial factors proves (2).

For bad blocks bound the entropy difference trivially. Summing, averaging and using data processing at the chosen time gives
$$
 i_V(t)\le C/l+C e^{-c l^{d-1}}+C e^{C_0 l^{d-1}}/t .
$$
Choose $l$ the integer part of $(\log t/(2C_0))^{1/(d-1)}$ for large $t$. With just a finite first moment take a fixed $l$, then a large cutoff $K$ to make the bad probability small, then $t$ large, and finally increase $l$. This proves the qualitative version.

## 2. Early erasure controls degree

Expose all clocks and draws during $[0,1]$, using uniform marks independent of $\xi$ to implement updates. A site whose first clock rings in that interval before all its neighbors' first rings has its initial spin erased without any other site having read it. Its own heat-bath update ignores its old value. The chance is $p=(1-e^{-(2d+1)})/(2d+1)$. A deterministic packing in any set $A$ finds at least $|A|/B_d$ sites with disjoint closed neighborhoods, where $B_d$ bounds the size of a radius-two ball. Hence the chance no coordinate of $A$ is erased is at most $e^{-c|A|}$ for $c=-\log(1-p)/B_d$.

For the random function $g(\xi)$ obtained by fixing this early history and averaging later draws, $\widehat g(A)$ is zero if a coordinate of $A$ was erased. Cauchy–Schwarz on the remaining event gives $|\widehat f_t(A)|^2\le e^{-c|A|}\mathbb E_{\rm early}|\widehat g(A)|^2$. Sum and use Parseval and $|g|\le1$. This proves the first line of (1) without a uniform bound on the local fields.

## 3. Small individual influence even with side information

Reveal independently each initial spin with probability $r<1$, with revealed set $R$. For fixed $R$, conditional independence of the unrevealed spins and the information chain rule give
$$
 \sum_{i\notin R} I(\xi_i;\eta_t\mid J,\xi_R)
 \le I(\xi_{R^c};\eta_t\mid J,\xi_R)\le V i_V(t).
$$
The second inequality is for fixed coordinate subsets under the fair initial law. On the left keep only the output spin at $i-x$ for each $i$, with any fixed displacement $x$. Average over masks and use translation invariance. For one fair input bit, conditional mutual information bounds half the mean square change in the conditional expectation of the output when revealing that bit, by Pinsker's inequality applied to the two output laws before and after the extra observation. Walsh orthogonality therefore gives
$$
 \frac{1-r}{2}\sum_{A\ni x}r^{|A|-1}w_t(A)\le i_V(t). \tag{3}
$$
Indeed the extra prediction contains exactly the characters using the bit and otherwise supported on revealed sites. This side-information step is needed because memory could be stored in products with far-away bits.

At fixed time the graphical construction couples the torus and the infinite lattice on every fixed finite observable, with failure bounded by the tail of the ordered clock-path sum $\sum_{j\ge m}(2dt)^j/j!$ for a separating distance $m$. Thus every fixed Walsh coefficient converges in mean square under coupled disorder. Pass the nonnegative sums in (3) and the degree bound by finite truncation. Take $r=1-1/(k+1)$ for positive integer $k$. Up to degree $k$ the total weight touching $W$ is at most $2e(k+1)|W| b(t)$. Above it the global bound is $e^{-ck}$. Choosing $k$ of order $1+c^{-1}\log(1/u)$ proves (1).

## 4. Implications for two independent dynamical histories

If the initial states have independent site pairs of correlation $\rho\in(0,1)$ with fair marginals, their averaged twin correlation is $q_\rho(t)=\sum_A\rho^{|A|}w_t(A)$. For $q=q(t)>0$, Jensen applied twice to the probability weights $w_t(A)/q$ gives
$$
 q^{\,1+|\log\rho|/c}\le q_\rho(t)\le \rho q .
$$
The first inequality uses the exponential degree moment to bound the mean degree by $\log(1/q)/c$. In particular vanishing at any one positive correlation is equivalent to vanishing for identical initial states. Resampling the extra set $W$ so its two inputs are independent changes this shared memory by at most the second line of (1).

Moreover $\mathbb E f_s f_t\to0$ for each fixed $s$ as $t\to\infty$. Approximate $f_s$ by its conditional expectation on $J$ and a finite initial ball. All its characters are nonempty, so (1) and Cauchy–Schwarz suffice. The conclusion also holds when $s=s(t)\to\infty$ and $s^d=o((\log t)^{1/(d-1)})$, using the clock-path estimate on a ball of sufficiently large constant times $s$. There is no corresponding uniform statement at comparable times here.

If $\limsup q(t)>0$, $f_t$ cannot converge in mean square, by the preceding fixed-$s$ decorrelation. Boundedness also precludes convergence in probability. Almost-sure local convergence of the full conditional laws is then impossible, and in fact its event has probability zero by translation ergodicity of $(J,\xi)$. If instead $q(t)\to0$, this alone gives no convergence of even local observables or almost-sure convergence. A response built out of increasingly remote, low-degree initial characters remains compatible with (1). This is the unclosed part of the spin-glass question.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The test uses the full finite heat bath, evaluates information and Walsh quantities independently, checks the side-information identity by summing over masks and tests the erasure and twin bounds. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
