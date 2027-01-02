# Divergence of raw hard-sphere collision integrals at the initial trace

**Partial result on distributional validity.** In dimensions $d=2,3$, fix $0<\alpha<(d-1)/2$. There is a single initial density satisfying all the moment and entropy hypotheses, even in $L^p_{x,v}$ for every $1\le p<d/(d-\alpha)$, with the following property. Every evolution satisfying the balance assumptions below has, for either sign separately,
$$
 \int_0^\tau\int_{|x|<1,\ |v|<3}
 \frac{t^\gamma Q^\pm(f,f)(t,x,v)}{(1+f(t,x,v))^\delta}
 \,dx\,dv\,dt=+\infty
 \quad\text{if}\quad
 \gamma,\delta\ge0,\qquad
 \gamma+(d-\alpha)\delta<d-1-2\alpha. \tag{1}
$$
Here $Q^-$ denotes the **positive** loss, $\tau>0$ is arbitrary and the two velocities can both be restricted to a bounded set. There is also a smooth test of compact support up to the initial time for which the ordinary symmetrized **one-product** collision integrand has infinite positive and negative parts. For $d=3,\alpha<1/2$ even a test vanishing linearly at time zero suffices.

The result rules out direct joint Lebesgue integration of that weak form in this class. It does **not** rule out a formulation integrating velocity/angle cancellations before time and space. In particular it does not establish divergence of $|Q^+-Q^-|$, failure on a slab separated from time zero, or a negative answer to every interpretation of PC-3822.

## Assumptions and relation to previous work

Only the following properties are used, at almost every time up to one:

* Conservation of mass, local continuity $\partial_t\rho_f+\nabla_x\cdot j_f=0$ with initial trace, where $\rho_f=\int f\,dv$ and $j_f=\int vf\,dv$, and finite second moments.
* Global kinetic energy and Boltzmann $H=\int f\log f$ each bounded above by their initial values.

These are standard bounds for the conservative-in-mass DiPerna–Lions construction, with no need to exclude an energy defect. See the [Bourbaki account](https://numdam.org/item/SB_1987-1988__30__257_0.pdf) and [kinetic notes, Theorem 5, p. 35](https://homepage.univie.ac.at/christian.schmeiser/Kinetics-lecture-notes.pdf) for the setting and balances in dimension three. I state the sign of the entropy assumption explicitly. The proof works for any solution with these properties and does not infer the balances from the renormalized transport identity alone.

The [singular-data paper](https://arxiv.org/pdf/2610.31570) discusses regularity and uniqueness in narrower spaces. [Goel's whole-space preprint](https://github.com/david44hello/paper_newtonian-hard-spheres-continuum-boltzmann-futures) concerns nonuniqueness. A [separate preprint](https://mathpreprints.org/WJCQJ.DZDFB/) studies finite collision activity as an extra assumption. Here an explicit concentration construction forces infinite activity, with powers of both time and the local density allowed. No nonuniqueness theorem is used.

## Separated scales

Let $M$ be the normalized unit-temperature centered Gaussian in velocity, $b(x)=e^{-\sqrt{1+|x|^2}}$, and $\chi$ a smooth cutoff equal to one on the half unit ball, between zero and one and supported in the unit ball. Set
$$
 A_1=16,\quad A_{j+1}=A_j^2,\quad r_j=e^{-A_j},\quad
 m_j=r_j^\alpha,\quad H_j=r_j^{\alpha-d},\quad x_j=2^{-j}e_1,\quad
 B_j=B(x_j,r_j).
$$
The balls are disjoint. Use the datum
$$
 f_0=b(x) M(v)\exp\left(\sum_{j\ge1}(d-\alpha) A_j\chi((x-x_j)/r_j)\right).
$$
On the half balls it equals $H_j b M$. Ball $j$ contributes $O(m_j)$ mass and $O((1+A_j)m_j)$ absolute entropy. The $p$-power integral there and on the transition region costs at most $C_p r_j^{d-p(d-\alpha)}$. The required bounds follow, including all polynomial moments. The datum is a local Maxwellian, so its instantaneous gain and loss already cancel pointwise. It is essential to prove persistence on **positive time intervals**.

## Entropy control on the active scale

Let $g_n$ be the same expression stopped at $j=n$ and put
$$
 E_n(t)=\int h(f(t)\mid g_n),\qquad h(z\mid y)=z\log(z/y)-z+y.
$$
Then $E_n(0)\le C\sum_{j>n}(1+A_j)m_j=o(m_n)$. Writing $g_n=\rho_n M$ and expanding the relative entropy, the assumptions imply
$$
 E_n(t)\le E_n(0)-\int_0^t\int j_f(s,x)\cdot\nabla\log\rho_n(x)\,dx\,ds .
$$
This uses only local mass balance for the spatial part of the logarithm. Smooth spatial truncation is legitimate since the logarithm grows at most linearly at infinity for fixed $n$ and the flux is integrable by mass and energy. The derivative of the truncation times the logarithm stays bounded on the far annulus.

The base derivative and all balls $j<n$ together cost at most $C t(1+A_{n-1}/r_{n-1})$ for $n\ge2$, by disjointness and the same flux bound. On $B_n$ use the entropy dual inequality $z|v|\le h(z\mid y)+y(e^{|v|}-1)$ to get
$$
 \int_{B_n}|j_f|\,dx\le E_n(s)+C m_n .
$$
Consequently, with $T_n=r_n/A_n^2$,
$$
 \mathop{\rm ess\,sup}_{0<t<T_n} E_n(t)
 \le \left[E_n(0)+C T_n(1+A_{n-1}/r_{n-1})+
 C m_n/A_n\right]e^{C/A_n}=o(m_n).
$$
Indeed $\alpha<1$, so the middle term divided by $m_n$ tends to zero. Localizing the flux bound to the current ball is what permits $\alpha$ arbitrarily close to $(d-1)/2$.

## Good velocities and both signs

On the half ball and $|v|\le3$, $g_n/H_n$ lies between two fixed positive constants $c,C$. Where $f/H_n$ is outside $[c/2,2C]$, the entropy integrand is at least $c_0 H_n$ for a fixed $c_0>0$ by homogeneity and strict convexity. Hence the bad set in $(x,v)$ has volume $o(r_n^d)$ uniformly for almost every $t<T_n$. For all $x$ in a subset of the half ball of volume at least a fixed multiple of $r_n^d$, the measure of bad velocities is smaller than any prescribed fixed small threshold, by Markov's inequality.

Use a velocity test $\psi(v)$ equal to $v_1^2$ on $|v|\le 2$ with a smooth compact cutoff outside. There are fixed open patches of collision triples $(v,v_*,n')$ on which all four velocities are below 2, $|(v-v_*)\cdot n'|$ is bounded below, and
$$
 \Delta\psi=\psi(v')+\psi(v_*')-\psi(v)-\psi(v_*)
$$
has either prescribed sign with magnitude at least one. Take neighborhoods of $(e_1,-e_1,(e_1-e_2)/\sqrt2)$ and the reflected configuration, for which $\Delta\psi=\mp2$. Removing the triples with any of the four velocities bad still leaves a fixed positive volume in each patch. For incoming velocities this follows by Fubini with bounded partners, and for outgoing velocities by the unit-Jacobian pair reflection at each fixed $n'$.

On the surviving triples both products $ff_*$ and $f'f_*'$ are bounded below by $c_1 H_n^2$ and $1+f\le C_1 H_n$. Restricting to $T_n/2<t<T_n$, either integral in (1) is bounded below by
$$
 c_2 r_n^d H_n^{2-\delta} T_n^{1+\gamma}
 =c_2 A_n^{-2(1+\gamma)}
 r_n^{1-d+2\alpha+(d-\alpha)\delta+\gamma}.
$$
Under the strict inequality this tends to infinity. For the symmetrized one-product form, use $\psi$ times smooth spatial and time cutoffs equal to one near the balls and time zero. On the two patches the same estimate with $\delta=\gamma=0$ gives both infinities for $ff_* |(v-v_*)\cdot n'|\Delta\psi$. In dimension three with $\alpha<1/2$ one can insert one factor of $t$ as well.

Thus a fixed power smaller than $(d-1)/d$ in the denominator cannot guarantee local integrability up to the initial time of either positive term throughout the entropy class, by taking $\alpha$ small. A proof for the net collision operator must address cancellations in such regions. This construction says nothing against a genuine renormalized identity with the full factor $(1+f)^{-1}$.

## Research record

[PC-3822](https://openrsi.foundation/openrsi-physics/commons/p/PC-003822/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script uses exact fractions for sample critical exponents, evaluates scale comparisons logarithmically and tests perturbed collision configurations for both signs. It does not numerically evolve a renormalized solution.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
