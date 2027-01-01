# One more pinned particle bounds critical overlap fluctuations

For equilibrium random pinning, a discrete difference of the **mobile** overlap controls a four-replica fluctuation at exactly fixed pin count. This gives an exponent test and a criterion for when the critical histogram is governed by variations of the quenched mean. An independent identity removes the pin-count contribution if the protocol uses Bernoulli pins.

## Observables

Use $N$ particles, an arbitrary equilibrium law at fixed temperature and a fixed partition into small spatial cells. Select an ordered random permutation independently, and reveal the labels and positions of the first $k$ particles. Denote the data by $D_k$ and write $M=N-k>0$. Only revealed labels are known from the permutation. At matched temperature the mobile sample given the pins has the conditional reference law. Take independent copies from that law. For their mobile cell counts $X^a$, put

$$
 Q_{ab}=(X^a)^T X^b/M,\quad
 m=\langle X\rangle,\quad C=\langle (X-m)(X-m)^T\rangle,\quad
 q_D=\|m\|^2/M,\quad q_k=\mathbb E q_D .
$$

Brackets are thermal and the outer expectation includes pins. For single occupancy $Q_{ab}$ is a fraction of matched particles. With multiple occupancy it is a pair-count overlap per mobile particle. All results concern this specified short-range probe. It need not equal a sharp spherical cutoff overlap.

Define the thermal, disorder and four-copy susceptibilities by

$$
 \chi_{\rm th}=M\mathbb E\operatorname{Var}(Q_{12}\mid D_k),
 \quad\chi_{\rm dis}=M\operatorname{Var}(q_D),\quad
 R_k=M\mathbb E\langle Q_{12}^2-2Q_{12}Q_{13}+Q_{12}Q_{34}\rangle.
$$

Expanding with independent copies gives
$R_k=\mathbb E\operatorname{tr}C^2/M$ and
$\chi_{\rm th}=R_k+2\mathbb E(m^T C m)/M$.
The second term can be large, so an estimate on $R_k$ alone should not be used directly on $\chi_{\rm th}$.

## Fixed-count identity

Let $a_N$ be the probability that two uniformly sampled distinct labels of the **unpinned** equilibrium configuration share a cell. Set $q_N=0$ by convention. Define

$$
 G_k=(M-1)q_{k+1}-M q_k+1+2(M-1)a_N.
$$

Then

$$
 G_k=\mathbb E\left[{1\over M}\sum_{j:m_j>0}{\|C e_j\|^2\over m_j}\right]+U_k,\qquad U_k\ge0.
 \tag{1}
$$

In particular $R_k\le G_k$ for single occupancy. For arbitrary particles $U_k$ is the further mean square change in the conditional prediction of the **old** mobile count vector from learning the exact next label and location, after already learning its cell.

To prove (1), let $Z$ be that next cell and $\widehat m=\mathbb E[X\mid D_{k+1}]$, where $X$ still counts the next pin. Conditional on the configuration and $D_k$, $\Pr(Z=j)=X_j/M$. Thus $\Pr(Z=j\mid D_k)=m_j/M$ and the mean after learning only $Z=j$ is $m+C e_j/m_j$. The right side of (1) equals $\mathbb E\|\widehat m-m\|^2$ by orthogonal projection. The new mobile mean is $\widehat m-e_Z$. Expanding its squared norm uses
$\mathbb E\widehat m_Z=\mathbb E X_Z=\mathbb E\|X\|^2/M=1+(M-1)a_N$ by uniform subsampling. This gives the left side exactly. The subtraction of the revealed particle is essential even at single occupancy.

## Consequences for three-dimensional scaling

Let $N\asymp L^3$ at fixed density and use $O(N)$ cells. Suppose either occupancy is bounded uniformly, or each full unpinned count $n_j$ satisfies $\sup_{N,j}\mathbb E e^{\lambda n_j}<\infty$ at some $\lambda>0$. The latter is an explicit assumption. Then $a_N=O(N^{-1})$, $q_k=O(1)$ for $M\asymp N$, and for any fixed $d>0$

$$
 R_k\le B_N G_k+O(N^{-d}),\qquad
 \chi_{\rm th}\le R_k+O\left(\sqrt{N R_k}\right),
 \tag{2}
$$

where $B_N$ is the uniform occupancy bound or a sufficiently large multiple of $\log N$. Indeed, $m_j\le\mathbb E[n_j\mid D_k]$. Conditional Jensen and a union bound give $\Pr(\max m_j>B_N)=O(N e^{-\lambda B_N})$. On its complement apply (1), and on the exceptional event use $\operatorname{tr}C^2/M\le M^3$. For the second bound, $\mathbb E\|m\|^4\le\mathbb E(\sum n_j^2)^2=O(N^2)$ by the fourth moment bound. Apply Cauchy–Schwarz to $m^TCm\le\|m\|^2\sqrt{\operatorname{tr} C^2}$.

Consider **consecutive** pin counts $k_0\le k<k_1$ in the interior, at a common temperature for each size. Assume

$$
 k_1-k_0\asymp N L^{-y},\qquad |q_{k_1}-q_{k_0}|=O(L^{-b}),\qquad 0\le b\le y<3 .
$$

Thus $y$ describes a width in pin fraction along the actual scan, with possible field mixing. Write an overbar for uniform averaging on this interval. Telescoping $G_k$ bounds its sum by $O(N L^{-b}+k_1-k_0)$. Hence

$$
 \overline R=O(B_N L^{y-b}),\qquad
 \overline{\chi_{\rm th}}=O\left(\sqrt{B_N}\,L^{(3+y-b)/2}\right).
 \tag{3}
$$

A four-copy peak of order $L^x$ across a nonvanishing fraction of this window requires $x\le y-b$. Further, for a uniformly chosen count in the window,

$$
 \mathbb E\big[L^{2b}(Q_{12}-q_D)^2\big]
 =O\left(\sqrt{B_N}\,L^{(3b+y-3)/2}\right).
$$

If $3b+y<3$, the scaled two-copy histogram and the histogram of the scaled disorder means have vanishing quadratic transport distance, by this explicit coupling. The same deterministic centering at each count may be subtracted from both. This is an averaged statement. At a particular count it follows under the stronger local assumption $|q_{k+1}-q_k|=O(L^{y-b}/N)$ by using (1) directly. Without such input a sharper peak on fewer counts is allowed.

## Removing the pin-count contribution

The question fixes a fraction. If independent Bernoulli pins of probability $c\in(0,1)$ are used instead, $K\sim{\rm Bin}(N,c)$ and $g(c)=\mathbb E q_K$. In raw variance units the extra disorder term over the mixture of fixed-count variances is exactly

$$
 \operatorname{Var}(q_D)-\mathbb E[\operatorname{Var}(q_D\mid K)]
 =\operatorname{Var}(q_K)=
 \sum_{r=1}^{N}{[c(1-c)]^r\over (r!)^2\binom{N}{r}}\,[g^{(r)}(c)]^2 .
 \tag{4}
$$

Use $Q=q_D=0$ for the fully pinned sample. The first equality is total variance. For the second, expand $q_K$ in products of standardized centered pin indicators, an orthonormal basis. All coefficients of order $r$ equal some $a_r$. Under parameter $c+h$ each such product has expectation $(h/\sqrt{c(1-c)})^r$. Comparing Taylor coefficients of $g(c+h)$ and summing $\binom{N}{r}a_r^2$ proves (4). In particular a squared-response term survives even with no intrinsic disorder variance at fixed count when the response is nonzero. If derivatives scale like $L^{ry-b}$, the order-$r$ contribution for fixed $r$ and interior $c$ scales like $L^{r(2y-3)-2b}$. At $y=3/2$ retaining only the first derivative can miss terms of the same order.

## Relation to earlier work and limits

[Cammarota and Biroli](https://arxiv.org/abs/1210.8399) discuss the random-pinning endpoint, [Ozawa et al.](https://arxiv.org/abs/1412.4911) report overlap distributions, and [Cammarota, Ozawa and Tarjus](https://arxiv.org/abs/2209.11049) review the criticality question. [Jack and Berthier](https://purehost.bath.ac.uk/ws/portalfiles/portal/216168/Jack_PRE_2012_85_021120.pdf) studied pinning response and fluctuation bounds for spins. Conditional projection is standard in [pinning arguments](https://www.samuelbhopkins.com/teaching/sos-fall-22/global-correlation-rounding.html), and (4) uses the [Hoeffding decomposition](https://encyclopediaofmath.org/wiki/Hoeffding_decomposition). The specific ingredient here is (1) for uniformly revealed particles with a changing mobile set, and its finite-size consequences (2)–(3). No endpoint existence, exponent values or random-field Ising universality are proved.

## Research record

[PC-9762](https://openrsi.foundation/openrsi-physics/commons/p/PC-009762/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational enumeration covers four three-particle laws with and without multiple occupancy, including two with extra position marks. It checks the one-pin increment, the replica identities, and the pin-count variance at three pinning probabilities.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
