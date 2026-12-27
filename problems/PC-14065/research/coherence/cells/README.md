# A common set of separated momentum cells over a continuum of lags

[Instantaneous test](../../resonance/drift.md) · [Single-scale spectrum](../../resonance/single/README.md) · [Aggregate frequency windows](../../iteration/band/README.md) · [Arithmetic checks](check.py)

## Scope

At the lower width threshold, separated internal momenta would have to contribute coherently in **every sufficiently large subset of one large family**, with that family fixed throughout a continuum of lags. This gives a sufficient decorrelation test on sparse subsets. It also resolves the necessary intermediate frequency windows in individual cells. The proof uses a signed probe and does not prove the dynamical decorrelation still needed for an improved unconditional exponent.

Use the spin-half XXX chain at infinite temperature and the notation of [the instantaneous test](../../resonance/drift.md), including Jordan products in the cross product. Assume the box width satisfies $W(u)\le u^{h+o(1)}$ at dyadic times, with $h=0.657113111778886\ldots$ the cubic threshold. Write
$$
 z=1/h,\quad \delta=(6-9h)/(h-1/2),\quad
 \ell=2z+2h-3,\qquad 1<\ell<z<1/\delta .
$$
Use its critical sequence in Section 4, with $L=r^{\ell+o(1)}$, $t=r^{1/\delta+o(1)}$, and output projection $\Pi$ supported in $|k|\le\kappa=L^{-1+\epsilon}$ and $|\xi|\le4/t$. The self-adjoint probe $Z=\Pi Z$ satisfies $\|Z\|_2\lesssim1$, $\|Z\|_\infty\le r^{o(1)}$ and, after a possible sign change,
$$
 (Z,[(\dot M\times M)^z]^L)\ge r^{-z-o(1)}.                  \tag{1}
$$
Here $M=r^{-1/2}\chi(q) S/(e^{-iq}-1)$ is a spatial spin packet at $|q|\asymp1/r$, with $\chi$ real and even, and brackets are the spatial average over $L$ consecutive translates. Indeed (1) divides the instantaneous bound by $r$ and uses $(5h-3)/\delta=z-1$. Fix any $1<\alpha<\ell$ and choose $\epsilon$ sufficiently small that $\kappa d=o(1)$ for $d=r^\alpha$. We use $N=d/r$ below.

## 1. A family with a uniform linear response

Use a smooth partition of unity $p_j(q)$ in **absolute** momentum with centers $j/d$, support within $2/d$ of each center, and bounded derivatives in rescaled coordinates. Retain the $O(N)$ cells meeting the packet. Take a smooth even $b_j(q)$ equal to one within $3/d$ and supported within $4/d$ of the same absolute center, with the same derivative bounds. Put
$$
 M_j=p_j M,\quad T_j=b_j M,\qquad
 F_j(v)=\tfrac12\big((U_v M_j)\times T_j+(U_v T_j)\times M_j\big)^z,
 \quad D_j=(Z,[F'_j(0)]^L).
$$
All these fields are centered by spin rotations. The reflected ordering ensures $F_j(0)=0$. On the output band the partner of an input in $p_j$ is necessarily inside the plateau of $b_j$, since the two signed momenta sum to $k$. Applying this support rule to each ordering gives
$$
 \sum_j\Pi F_j(v)=\Pi((U_v M)\times M)^z .
$$
This identity and its derivative are exact even at nonzero output momentum.

There is a lag $V=r^{z-o(1)}$ and a set $J$ of at least $N r^{-o(1)}$ cells such that **for every $j\in J$ and every real $0<v\le V$**
$$
 (Z,[F_j(v)]^L)=v D_j(1+o(1)),\qquad
 D_j\ge N^{-1}r^{-z-o(1)} .                                   \tag{2}
$$
The relative errors are uniform. In particular no change of the selected cells is needed as the lag varies.

### Proof

The static second and fourth norms of either filtered spin are $O(N^{-1/2})$, by Parseval and the tracial moments of independent spins at a fixed time. For $u>0$ write $A_j(u)$ for the sum over the two fields and three components of the supremum over $0<w\le u$ of the second norm of their increment $\Delta_w=U_w-1$. Then, uniformly for $1\le u\le 2r^z$,
$$
 \sum_j A_j(u)^2\le r^{o(1)}u^{2h}/r^2 .                       \tag{3}
$$
Indeed the supremum of the squared spectral multiplier is bounded by a constant times its average over $[0,u]$, since both are comparable to $\min(1,u^2\xi^2)$. The masks have bounded squared sum. For $M$ itself the increment norm is at most $r^{o(1)}u^h/r$ by the box estimate and continuity as in Section 3 of the instantaneous test. For $u<1$ replace $u^{2h}$ by $u^2$ by the static current estimate. These bounds concern norms and involve no operator maximum.

Write $a_j(v)=(Z,[F_j(v)]^L)$. Expansion of the increments gives
$$
 |a_j(2w)-2a_j(w)|
 \lesssim r^{o(1)}\left(A_j(w)^2+\frac w{t\sqrt N}A_j(w)\right).
$$
In fact $(1+U_w)F_j(w)-F_j(2w)$ is the same symmetrized cross product with the first leg replaced by $U_w\Delta_w$ and the second by $\Delta_w$. Its first norm is bounded by $C A_j(w)^2$. In the remaining term move $U_w-1$ onto the probe. Its operator norm there is $O((w/t)\|Z\|_\infty)$ by applying a smooth convolution equal to one on the temporal band and differencing its integrable kernel. Use $F_j(0)=0$ to bound $\|F_j(w)\|_1\le C A_j(w)/\sqrt N$.

Telescope from $v$ down to zero by halving, dividing each error by the lag. For a supremum over $0<v\le U$ one can use the dyadic intervals $(2^{-m-1}U,2^{-m}U]$ and the upper endpoint in $A_j$. There is at most one halved lag in each such interval. Sum over $j$ with (3) and Cauchy–Schwarz. For $1\le U\le r^z$ this gives
$$
 \sum_j\sup_{0<v\le U}|a_j(v)/v-D_j|
 \le r^{o(1)}\left(U^{2h-1}/r^2+U^h/(rt)\right).              \tag{4}
$$
The series converge since $2h>1$. At $U=r^{z-\eta}$ the two terms relative to $r^{-z}$ are bounded by $r^{-(2h-1)\eta+o(1)}$ and $r^{z-1/\delta+o(1)}$.

Choose $\eta>0$ tending to zero slowly enough that the right side of (4) is little-oh of the lower bound in (1), and put $V=r^{z-\eta}$. Since $|a_j(V)|\le C/N$ by tracial fourth moments, each endpoint slope has magnitude at most $C/(NV)$. Their signed sum is at least half the bound in (1). Discard entries whose positive endpoint slopes are below one quarter of the bound in (1) divided by the total cell count. Among the rest discard any whose supremum error in (4) is larger than a slowly vanishing fraction of their positive endpoint slope. The total positive slope lost in this second discard is little-oh of (1). Comparing the remaining sum with $C/(NV)$ gives the count and (2).

## 2. What is forced between distinct internal momenta

Thin $J$ to one residue class modulo 12 of maximal size, ensuring disjoint enlarged supports even up to momentum reversal. A further discard described below still leaves $|J|\ge N r^{-o(1)}$. For $d\le v\le V$ put
$$
 B(v)=\min\{(v/r)^{2h-1},(r^z/v)^{2-2h}\},\qquad
 C_{jb}(v)=\operatorname{Re}(\Pi[F_j(v)]^L,\Pi[F_b(v)]^L).
$$
For $j\ne b$ this is exactly a **connected** four-spin covariance. The Gaussian comparison involves no inter-cell pairings at any space-time separation by disjoint momentum supports, and the within-cell means vanish. Equivalently it is the real part of the integral of the connected cross-spectrum on the output band weighted by $\Phi_L/L$ in the [single-scale convention](../../resonance/single/README.md).

Take any subset $I\subset J$ of size $m$, and any $D\ge0$. For every fixed $\theta>0$, whenever
$$
 m\ge r^\theta(1+D)B(v),
$$
one has the uniform lower bound
$$
 \sum_{\substack{j,b\in I\\|j-b|>D}} C_{jb}(v)
 \ \ge\ r^{-o(1)}\frac{m^2}{N^2}\left(\frac{v}{r^z}\right)^2 .   \tag{5}
$$
Indeed, by (2) and Cauchy–Schwarz against $Z$, the unrestricted sum has this lower bound. We show that each ordered entry in absolute value is at most
$$
 r^{o(1)}\frac{B(v)}{N^2}\left(\frac{v}{r^z}\right)^2.           \tag{6}
$$
There are at most $m(1+2D)$ discarded entries. This gives (5) without requiring pairwise positivity.

To prove (6), by (3) and Markov's inequality we may retain a subset of $J$ of at least half its size with
$$
 A_j(v)^2\le r^{o(1)}v^{2h}/(Nr^2)\qquad(d\le v\le V).
$$
Use dyadic upper endpoints, a union bound, and a subpower factor larger than $N/|J|$ times a sufficiently large power of the logarithm. The two initial spins are subgaussian at scale $N^{-1/2}$ by the product trace. In the expression for $F_j(v)$ replace $U_v$ by $\Delta_v$ in the first leg, and truncate the undifferenced second leg at $C\sqrt{(\log r)/N}$. Its fourth-norm tail can be made smaller than any prescribed inverse power, while the first leg has bounded fourth norm. This gives
$$
 \|F_j(v)\|_2^2\le r^{o(1)}v^{2h}/(N^2 r^2).
$$
The unprojected field can be localized to radius $v r^\zeta$ for any fixed $\zeta>0$ with errors smaller than every inverse power. Indeed $v\ge d$, the smooth spatial masks have kernels bounded by $C_n\sqrt r\, d^{-1}(1+|x|/d)^{-n}$ by rescaling, and the finite-range dynamics have the [usual exponential localization estimate](../../yangian/README.md). Truncate the spatial kernels first and then localize the evolution. The approximants are centered by rotations. Disjoint translates thus have zero covariance. Averaging and then projecting gives
$$
 \|\Pi[F_j(v)]^L\|_2^2\le r^{o(1)}
 \min(1,v/L)\frac{v^{2h}}{N^2 r^2}
$$
by taking $\zeta$ arbitrarily small. Since $\ell=2z+2h-3$, the right side is (6) up to subpowers. Cauchy–Schwarz gives the cross estimate.

At $v=d$, $B(d)=N^{2h-1}$ up to subpowers. In particular for the full family, separations through $N^{2-2h-\theta}$ cells are negligible for any fixed small $\theta>0$. Near $v=V$ one has $B(V)=r^{o(1)}$. Thus (5) applies there to **every subset of polynomial size**, allowing $D$ as large as $m r^{-\theta}$ after a small adjustment of $\theta$. For example, a proof that every family of $N r^{-o(1)}$ cells contains $m\ge r^\theta$ cells with all distinct $C_{jb}(V)\le r^{-\theta}/N^2$ for some fixed $\theta>0$ would suffice to contradict threshold saturation. This condition only asks for one weakly correlated subfamily inside each large family.

For $1+(\ell-1)(2h-1)<\alpha<\ell$ the full family is large enough that a growing band of nearby pairs can be removed simultaneously for **all** $d\le v\le V$. Indeed the maximum power of $B(v)$ is $(\ell-1)(2h-1)=0.11244\ldots$.

## 3. The intermediate spin window inside each selected cell

Write $\mu_j$ for the sum of the ordinary temporal spectral measures of $M_j^z,T_j^z$. Set
$$
 a=1+\frac{\alpha-1}{2h},\qquad b=1+\frac{\alpha-1}{2(1-h)} .
$$
For any sufficiently small fixed $\epsilon'>0$ and every cell in the same family,
$$
 \mu_j\{r^{-b-\epsilon'}\le|\xi|\le r^{-a+\epsilon'}\}
 \ \ge\ r^{2h-2-o(1)}.                                       \tag{7}
$$
To verify this, repeat the spatial averaging bound of Section 2 at $v=d$ before inserting (3), using the actual increment at $d$. By rotations and the spin truncation,
$$
 |a_j(d)|^2\le r^{o(1)}\frac{d}{LN}
      \int |e^{id\xi}-1|^2\,d\mu_j(\xi)+O(r^{-10}).
$$
By (2) the integral must be at least $r^{-o(1)}d L/(Nr^{2z})=r^{2h-2-o(1)}$. The Markov discard in Section 2 may be made on the entire dyadic range $1\le v\le 2r^z$ by the very same bound (3). Averaging increments then gives
$$
 \int\min(1,r^{2w}\xi^2)\,d\mu_j(\xi)
 \le r^{2hw-2+o(1)}/N \qquad (0\le w\le z).
$$
Use $w=a-\epsilon'$ and $w=b+\epsilon'$ to remove the high and low frequencies, respectively. Their contributions to the increment are at most $r^{2h-2-2h\epsilon'+o(1)}$ and $r^{2h-2-2(1-h)\epsilon'+o(1)}$. This proves (7). Here $b<z$ follows from $\alpha<\ell$.

The same cells also require mass at the slower power $r^{-z}$. Indeed (2) at $V$ and the initial second norms give $A_j(V)^2\ge r^{-o(1)}/N$. The supremum multiplier estimate from (3) and the last displayed bound with $w=z-\epsilon'$ discard higher frequencies. Below $r^{-z-\epsilon'}$ use $V\le r^z$ and $\mu_j(\mathbb R)\lesssim1/N$. Consequently
$$
 \mu_j\{r^{-z-\epsilon'}\le|\xi|\le r^{-z+\epsilon'}\}
 \ \ge\ r^{-o(1)}/N .
$$
The family can depend on $\alpha$. The calculation does not identify individual spectral lines, prove a frequency density, or bound the remaining separated entries of the connected covariance from above by a smaller power.
