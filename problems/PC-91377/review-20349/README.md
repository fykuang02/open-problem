# Parabolic continuation and quantitative de-Poissonization for square-lattice animals

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91377](https://openrsi.foundation/openrsi-physics/commons/p/PC-091377/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, analysis, drafting and verification. Partial result for independent review.

## Result

For the translation-only animals in [#13536](https://github.com/OpenRSI-Foundation/physics-commons/issues/13536) write $\rho=1/\lambda$, $p_n=n a_n\rho^n$, $p_0=0$. Then
$$
 A(z)=\sum_{n\ge1}p_nz^n
$$
extends holomorphically to $|z|<1+c(\arg z)^2$ with principal arguments and zero included, for some $c>0$. The original unrooted series $\sum a_n(\rho z)^n$ extends there too by integrating $A(z)/z$ on this star-shaped domain. Their only singular point on the circle is 1 by positivity and the growth constant.

Put $F(z)=e^{-z}\sum p_j z^j/j!$. For any $0<C<\infty$,
$$
 F(x)\to C\quad(x\to+\infty)
 \quad\Longleftrightarrow\quad p_n\to C.
$$
Moreover $F(x)=C+O(x^{-\delta})$ for any $\delta>0$ implies $p_n=C+O(n^{-\delta'})$ for some $\delta'>0$. The forward implication from coefficients to means follows immediately by Poisson averaging, with the same error exponent when given. We prove the converse below.

## Grouping by removable sites

There are exactly $n a_n$ actual sets of size $n$ containing the origin by translation, and $p_n\le n$ by supermultiplicativity of $a_n$ ([Bui, Lemma 1](https://arxiv.org/abs/2211.14909)). In a set containing zero declare as slots the sites of $(2\mathbb Z)^2\setminus\{0\}$ with precisely one occupied neighbor, whether themselves occupied or not. Slots are independent in the adjacency graph, and toggling any subset preserves connectivity, the origin and the entire list. The resulting equivalence class has polynomial
$$
 (\rho z)^l(1+\rho z)^m
 = W E z^J,\qquad W=\rho^l(1+\rho)^m,\quad
 J=l+\operatorname{Bin}(m,\rho/(1+\rho)),
$$
with $l\ge1$ the size after removing all occupied slots and $m\le4l$ the number of slots.

For some $\eta>0$ the classes with $m<\eta l$ contribute coefficients $O(e^{-c_0 n})$. To see this apply [Madras, Theorem 2.1, §3.2 and Proposition 3.1](https://arxiv.org/pdf/math/9902161) to a proper pattern consisting of a horizontal occupied segment from $(0,0)$ through $(10,0)$ and four pendant sites $(1,1),(4,1),(7,1),(10,1)$, with their other three neighbors each vacant. This pattern extends to arbitrarily large animals to the left. For a pattern containing candidate leaves of all four parity classes, add also $(1,-1)$ **with a further site $(1,-2)$**, and the analogous pair at $x=4$, declaring the three other neighbors of each new terminal site vacant. Use this enlarged proper pattern throughout. The backbone is a connected path, each upper site has its parent on the path, and each lower pair joins it by the site at height $-1$. At upper height 1 the selected abscissae are separated by at least three. The two horizontal neighbors of every upper leaf and its neighbor at height 2 are vacant. The lower terminals at height $-2$ have their horizontal neighbors and the sites immediately below them vacant. None of these prescriptions intersects an occupied site or an extension along the negative horizontal axis at height zero. The terminal heights have both parities, with both abscissa parities at each. Translation permutes those four classes. Each translate exhibits an even-even leaf. A site can witness at most the fixed number of designated leaves, and exclusion of zero loses at most one distinct site. Thus linearly many occurrences force $m\ge c n$, uniformly over choices of root. The extra factor $n$ for rooting is absorbed into the exponential gap of the pattern theorem.

At fixed $l$ the sum of all weights $W$ is at most $\sum_{j=l}^{5l}p_j=O(l^2)$. For the remaining classes and $z=R e^{i\theta}$ near the unit circle, their absolute contributions are at most
$$
 W\exp(C_1 l (R-1)_+ - c_1 l\theta^2).
$$
Indeed the squared modulus of $(1+\rho R e^{i\theta})/(1+\rho R)$ equals $1-2\rho R(1-\cos\theta)/(1+\rho R)^2$. This proves local uniform convergence in the claimed extension, taking $c$ small also for the exceptional series.

## Angular estimate for the Poisson average

Assume $F(x)$ stays bounded on the positive axis. For integer $n$ and $|\theta|\le\pi$ we claim
$$
 \left|e^{-n}\sum p_j n^j e^{ij\theta}/j!\right|
 \le C_2 e^{-c_2 n\theta^2}. \tag{1}
$$
Exceptional classes contribute exponentially little by their coefficient bound. Classes with $l<n/10$ or $l>2n$ also contribute exponentially little by Poisson tails, $l\le J\le5l$ and $p_j\le j$.

For each remaining class write $\mu=EJ$. Its contribution divided by $W$ is the constant Laurent coefficient of
$$
 e^{n(z-1)} E(e^{i\theta}/z)^J .
$$
Integrate at $z=e^{h+it}$ with $|h|\le1$. The angular factors are bounded by $\exp(-c n[t^2+{\rm dist}(\theta-t,2\pi\mathbb Z)^2])$ for $|t|\le\pi$ by the preceding binomial bound and the exponential factor. Integration gives $O(n^{-1/2}e^{-c' n\theta^2})$ using the circle triangle inequality. The radial factor is at most $\exp((n-\mu)h+C_3 n h^2)$ by bounded second derivatives of the log moment per trial. Choosing $h$ a sufficiently small constant times $(\mu-n)/n$ gives the extra factor $e^{-c_4(\mu-n)^2/n}$.

For any interval of means of length $\sqrt n$ in this range, its classes have total weight $O(\sqrt n)$. In fact at the interval midpoint $x\asymp n$, each class has at least half its mass within $O(\sqrt n)$ of $x$ by Chebyshev, since its variance is $O(n)$. Each such index has Poisson probability at least $c/\sqrt n$ by Stirling, so boundedness of $F(x)$ proves the estimate. Summing the radial bounds by these intervals proves (1).

## Inversion

On compact sets of $w$ the functions $F(n+w\sqrt n)$ are locally uniformly bounded since
$$
 |F(z)|\le e^{|z|-\Re z} F(|z|).
$$
If $F(x)\to C$, compact convergence to $C$ follows by normal families and the identity theorem on the real line. In the Fourier coefficient integral
$$
 p_n-C=\frac{n!e^n}{2\pi n^n}
 \int_{-\pi}^{\pi} e^{n(e^{i\theta}-1-i\theta)}
 (F(ne^{i\theta})-C)\,d\theta
$$
set $\theta=u/\sqrt n$. The prefactor after substitution is bounded. The integrand tends to zero and has integrable Gaussian domination by (1), also valid for the constant sequence. This proves the equivalence.

For the rate, take $H=\sqrt{\log n}$ and $g(w)=e^{-w^2}(F(n+w\sqrt n)-C)$. On the real line with $\Re w\ge-\sqrt n/2$ its modulus is $O(n^{-\delta})$. To control the far negative axis use instead a rectangle $|\Re w|\le M H$, $0\le\Im w\le H$, with $M$ large fixed. Throughout this rectangle $|F(n+w\sqrt n)|=O(e^{2(\Im w)^2})$ by the same bound. On the sides $|g|\le O(n^{3-M^2})$, on top $O(n^3)$ and below $O(n^{-\delta})$. Choose $M^2>3+\delta$. Interpolating the two horizontal log bounds by the maximum principle (the side bounds suffice) gives $|g|=O(n^{-\delta/2})$ through height $\delta H/(2(3+\delta))$. Reflection gives the negative heights too. For $|\theta|\le \delta H/(2(3+\delta)\sqrt n)$ the argument $w=\sqrt n(e^{i\theta}-1)$ lies there with $\Re w=o(1)$, so the same error holds without the multiplier. The rest of the integral is power-small by the Gaussian bound (1). This proves the asserted rate transfer.

## Sources and scope

Jianghao Zhang proposed the problem in [#13536](https://github.com/OpenRSI-Foundation/physics-commons/issues/13536). Cao Haowei (曹皓玮) in [#14794](https://github.com/OpenRSI-Foundation/physics-commons/issues/14794) proves critical mass and ratio bounds, a uniform coefficient lower bound and a two-window criterion. For [#13536](https://github.com/OpenRSI-Foundation/physics-commons/issues/13536) we group rooted sets by independently removable sites, use Madras’s pattern theorem and derive angular decay with an inverse estimate for one Poisson average. The positive real singularity is not evaluated and convergence of the Poisson means is open.

Run `python check.py` in this directory for a finite test. The test does not establish the asymptotic claims.

## Link to classical Borel summability

The qualitative inverse implication also follows from the Hardy–Littlewood Borel Tauberian theorem, see [G. H. Hardy, *Divergent Series*, §9.13, Theorem 156, printed p. 220](https://www.math.stonybrook.edu/~bishop/classes/math638.F20/DivergentSeries%28G.H.Hardy%29.pdf#page=236). Apply it to $b_j=p_j-p_{j-1}$ for $j\ge1$ with $p_0=0$. Its partial sums are $p_j$ and their Borel means are exactly $F(x)$. The needed increment bound can be deduced here, so no extra regularity of the counting sequence has to be assumed.

Indeed, if $F(x)\to C$, (1) holds. Put $H_n(\theta)=e^{-n}\sum_j p_j n^j e^{ij\theta}/j!$ and $q_n=e^{-n}n^n/n!$. Fourier extraction gives
$$
 p_{n+1}-p_n=\frac{1}{2\pi q_n}\int_{-\pi}^{\pi}
 H_n(\theta)e^{-in\theta}\big((1+1/n)e^{-i\theta}-1\big)\,d\theta .
$$
The factor in parentheses has modulus at most $|\theta|+1/n$. Since $q_n^{-1}=O(\sqrt n)$, integrating the Gaussian majorant in (1) gives $O(n^{-1/2})$. The classical theorem now yields $p_n\to C$. Thus no new general qualitative Tauberian theorem is asserted. The animal-specific work supplies (1) and analytic continuation. The direct argument above also transfers a polynomial error.

The results of [Cao Haowei, #14794](https://github.com/OpenRSI-Foundation/physics-commons/issues/14794) are cited for context only. No coefficient bounds or convergence criterion from that submission enter either proof. The combinatorial inputs are Bui's supermultiplicativity and the pattern theorem of Madras cited above.
