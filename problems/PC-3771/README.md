# Polarizing a subcritical dipole chain cannot restore a dominant component

**[2027-01-02 · Subcritical rate calculation](review-18399/README.md)** · [Reproduction record](review-18399/log.md)

The rate calculation spells out how the density margin enters the disjoint-interval bound. The enumeration checks the vacancy certificates. The proof assumes strictly subcritical filling and interior limiting polarization.

For [PC-3771](https://openrsi.foundation/openrsi-physics/commons/p/PC-003771/) let $q=k-2$. For every fixed limiting filling $0<\nu<1/q$ in the question and every interior limiting polarization, there is a constant $c>0$ such that for all sufficiently large $L$
$$
       \max_{\mathcal K} |\mathcal K|/D_{N,X}\le e^{-cL}.
$$
In fact a uniformly sampled state of that sector lies, with exponentially high probability, in a component with a positive fraction of permanently empty sites. No component with that property can be dominant. Constants may deteriorate near the boundary of allowed parameters.

[Universal Freezing Transitions of Dipole-Conserving Chains, Appendix E.2](https://arxiv.org/pdf/2408.10321) establishes strong fragmentation for some atypical sectors and poses the possible polarization transition. The proof below works directly in the polarized ensemble. It uses an integer family of invariants and only needs one dilute end, even if the other end is locally supercritical.

## 1. A certificate of permanent emptiness

List particle positions with multiplicities as $1\le x_1\le\cdots\le x_N\le L$. For every **integer** $a$ set
$$
 y_i=x_i-q(i-1),\qquad F_a(j)=\sum_{i=1}^j(y_i-a),
 \qquad I_a=\min_{0\le j\le N}F_a(j).
$$
Each $I_a$ is invariant. A move changes a contiguous block of the list in an interval of diameter at most $q+1$. Prefix values before and after the block stay put by charge and dipole conservation. The minimum on the block including its two endpoints is always attained at an endpoint. Otherwise, for its first and last minimizing interior cuts $i\le j$, strict inequality to the adjacent outside values gives
$y_i\le a-1$ and $y_{j+1}\ge a+1$. This forces
$x_{j+1}-x_i\ge q(j+1-i)+2>q+1$, impossible. This uses no decomposition into elementary hops.

Suppose a site $r$ is empty. Test every adjacent interval of length $h\ge1$ lying in the chain on either side:
$$
 q\sum_{u=r-h}^{r-1}n_u<h,\qquad
 q\sum_{u=r+1}^{r+h}n_u\le h.                                     \tag{1}
$$
If these tests pass, $r$ is empty throughout its component. To see this, let $s$ be the number of particles left of $r$, $a=r-qs$. For each $i\le s$, taking $h=r-x_i$ gives $q(s-i+1)<r-x_i$, hence $y_i\le a-1$. For $i>s$, taking $h=x_i-r$ gives $q(i-s)\le x_i-r$, hence $y_i\ge a+1$.

It follows that $I_{a+b}=F_a(s)-bs$ for $b=-1,0,1$. In any state with the same three invariants take any minimizer $j$ at slope $a$. Then $I_{a+b}\le I_a-bj$ forces $j=s$ using both signs. The same cut consequently minimizes at both adjacent slopes as well. Thus $y_s\le a-1$ if $s>0$, and $y_{s+1}\ge a+1$ if $s<N$. These force $x_s<r<x_{s+1}$ with absent endpoints omitted, as required.

## 2. Conditioning a smooth product measure

Use independent occupations with
$$
 \Pr(n_i=b)=\exp(b(\alpha+\beta i/L))/Z(\alpha+\beta i/L),\quad
 Z(u)=\sum_{b=0}^{d-1}e^{bu}.
$$
Choose the parameters so the means of the two charges are exactly $N,X$. They are uniformly bounded for the sequences considered. Indeed minimize
$$
 \frac1L\sum_{i=1}^L\log Z(\alpha+\beta i/L)-\alpha N/L-\beta X/L^2.
$$
The limiting feasible body consists of $(\int f,\int xf)$ for $0\le f(x)\le d-1$ on $[0,1]$. At fixed first coordinate the extreme second coordinates come from packing at either end, by moving mass towards that end. The hypotheses therefore put the limiting charge pair in the interior. The support function of this body at $(a,b)$ is $(d-1)\int_0^1(a+bx)_+\,dx$. On the unit circle it exceeds the target linear functional by a uniform positive margin. Its discrete Riemann sums converge uniformly. Since $\log Z(u)\ge(d-1)u_+$, the objective grows at least linearly in the parameter norm, uniformly for large $L$. Its positive Hessian and stationarity give the desired tilt. All single-site probabilities now have a uniform positive lower bound $\rho$.

Conditioning on the specified charges gives exactly the uniform sector. For clarity, the conditioning event has probability $\Theta(L^{-2})$. Here are details to control the lattice issue. In Fourier inversion use angles $u,v$ for the two integer charges. By the probabilities of 0 and 1, the modulus of the integrand is at most
$$
 \exp\left[-c_0\sum_{j=1}^L(1-\cos(u+jv))\right].
$$
For $1/L\le |v|\le\pi$ the sum is at least $c_1L$. This follows from the geometric sum, bounded in modulus by $\pi/|v|$ above $4\pi/L$, and from the uniform bound strictly below one for $|\sin(w/2)/(w/2)|$ on $1\le|w|\le4\pi$ with $w=Lv$ in the remaining range. For $|v|\le1/L$ put $u'=u+(L+1)v/2$ reduced modulo $2\pi$. The sum is bounded below by $c_2(L|u'|^2+L^3v^2)$ by symmetry about the midpoint and the quadratic cosine bound there. Explicitly it equals $L-B+B(1-\cos u')$ where $B=\sum_j\cos((j-(L+1)/2)v)\asymp L$.

Rescale by $(\sqrt L\,u',L^{3/2}v)$. On bounded sets the linear phases cancel by the chosen means, and the log integrand is
$-\tfrac12\sum_j\operatorname{Var}(n_j)(u'+(j-(L+1)/2)v)^2+O(L^{-1/2})$.
The quadratic forms are uniformly positive definite and bounded in rescaled coordinates. The preceding integrable Gaussian majorant controls the tails. Integration gives positive upper and lower constants times the Jacobian $L^{-2}$.

## 3. A fixed extensive empty set has exponentially small probability

Reflect if needed to make the mean occupations nondecreasing. For all sites $r$ in the first $\delta L$ positions, with $\delta>0$ sufficiently small, every interval immediately to either side in (1) has mean $q$ times its total occupation at most $(1-\epsilon)h$ for fixed $\epsilon>0$. On the right the average is at most that of the entire remaining suffix, bounded by $N/(L-r)$. The left averages are no larger. This is the only use of subcritical filling.

For each tested interval the probability of failure is at most $e^{-c_3 h}$ by the bounded independent variable tail bound. Fix a large integer $R$ and initially test only lengths up to $R$, also requiring $n_r=0$. The chance of passing these short tests has a lower bound $p_0>0$ independent of $R$. Require vacancies within distance $B_0$ of $r$, with $B_0$ fixed so $2\sum_{h>B_0} e^{-c_3h}<1/2$. The event costs at most a factor $\rho^{-(2B_0+1)}$ in inverse probability. Conditional on these vacancies every longer failure probability can only decrease by monotonicity. Thus one can use $p_0=\rho^{2B_0+1}/2$.

With probability $1-e^{-\Omega_R(L)}$, at least $\gamma L$ sites pass, for instance $\gamma=\delta p_0/3$. Indeed changing one independent variable affects at most $2R+1$ indicators, so bounded differences gives this estimate for fixed $R$.

If at least $\gamma L/2$ of those sites fail a longer test, associate a failed interval to each and include its test site. These enlarged intervals cover at least $\gamma L/2$ sites. Select disjoint ones greedily by decreasing length. Each interval removed lies within a triple enlargement of the selected one it meets, so the selected total length is at least $\gamma L/6$. Stripping the test sites leaves total length at least $\gamma L/12$. The failure probabilities of any specified disjoint family multiply, giving at most $\exp(-c_3\gamma L/12)$. There are at most $L/R$ intervals. Recording ordered endpoints and sides gives at most
$$
        \sum_{s\le L/R}2^s {L+2s\choose 2s}
        =\exp\big(O(L\log R/R)+o(L)\big)
$$
possibilities. Choose $R$ sufficiently large and fixed. The union bound shows that, except on an exponentially small event, at least $\gamma L/2$ sites pass **all** tests.

The conditioning factor from Section 2 preserves exponential smallness. Any component containing no such successful configuration is covered by that small event. Otherwise choose one successful configuration in it. Its certified sites are a fixed vacant set for the entire component. The independent probability of emptiness on that particular set is at most $(1-\rho)^{\gamma L/2}$, still exponentially small after conditioning. No union over components is required to bound the largest one. The same argument excludes a dominant component with a positive fraction of fixed vacancies at any interior charge pair, even without subcritical filling.

## Check

Run `python -I -B -X utf8 check.py`. The [output](output.txt) reports exhaustive small-chain component searches. The code constructs moves using just the two conservation laws, then checks invariants and vacancy certificates on every component.
