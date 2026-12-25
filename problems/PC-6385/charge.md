# A current bound in a joint limit of large detuning and long time

We prove Theorem 3 of [the main argument](solution.md). Throughout, take volume to infinity first and use the trace per physical site for inner products of translation sums. We may work on open segments and drop operators supported on a bounded number of sites at the ends. Such operators have vanishing norm in this convention. Every commutator used below has fixed finite depth, so the same observation applies to their boundary errors.

## 1. The charge equation

Split $V=T_++T_-$ into legal creations and removals, so $[N,T_\pm]=\pm T_\pm$. Put $D=[T_+,T_-]$. Its diagonal is particle count minus number of legal creations. Its off-diagonal action is a hop with amplitude one along any blockade edge for which the final state is legal. Hops farther away cancel between orderings. This is the familiar second-order operator on a blockade graph, see [Eqs. (6)–(8) here](https://arxiv.org/pdf/2610.40771). We need no approximation of the time evolution by that operator.

Let $Q_0$ be a number-conserving sum of local terms satisfying $[D,Q_0]=0$ in the bulk. Let $\Pi$ extract charge zero under $\mathrm{ad}_N=[N,\cdot]$, and let $I$ divide each nonzero charge component by its signed integer charge and annihilate charge zero. Form

$$
 Q_j=-I[V,Q_{j-1}]\quad(1\le j\le3),\qquad Y=\sum_{j=0}^3\delta^{-j}Q_j .
$$

The operation $I$ can be implemented on each local matrix by sorting its transitions by particle-number change, so all these translation sums are local. Terms with $j>0$ have zero overlap with $J$ since $[N,J]=0$. For $j=1,3$ the commutator defining $Q_j$ has only odd charge. For $j=2$ the omitted component is

$$
 \Pi[V,Q_1]=[T_+,[T_-,Q_0]]-[T_-,[T_+,Q_0]]=[D,Q_0] .
$$

Consequently $[H_\delta,Y]=\delta^{-3}[V,Q_3]$ up to boundary terms. This is an exact polynomial identity for $\delta\ne0$. Every norm here is finite by finite support and clustering, with zero trace for the current-like densities and commutators. By the lower inequality (3) of the main argument,

$$
 P_R(s,\delta)\ge
 \frac{|\langle J,Q_0\rangle|^2}
 {Z\left(\|Y\|^2+s^{-2}|\delta|^{-6}\|[V,Q_3]\|^2\right)} . \tag{5}
$$

There is a direct time-domain version. The change in $Y$ has norm at most $|t|\|[H,Y]\|$. Pair the average current over $[0,t]$ with $Y$, use stationarity to put the time on $Y$ and integrate this error. It gives

$$
 B_R(t)\ge
 \frac{\left(|\langle J,Q_0\rangle|-t\sqrt Z\,|\delta|^{-3}\|[V,Q_3]\|/2\right)_+^2}{Z\|Y\|^2}.
$$

## 2. Construction for radius one

In a sector with $n$ particles at $x_1<\ldots<x_n$ on $L$ sites, put $y_j=x_j-(j-1)$. This is an exact bijection to ordinary hard-core particles on $M=L-n+1$ sites. Equivalently append a final zero and parse into tokens $10$ and $0$, encoded by one and zero. Each fixed local number-conserving substitution of tokens has a local lift. Its two sides consume the same physical length and the start is a token boundary precisely when the previous physical site is empty or absent. This proves locality for the translation sum, with no dependence of the support size on $L$.

In the bulk the diagonal of $D$ is $4n-L$ minus the number of consecutive particle gaps of length two, by counting the union of radius-one exclusion intervals. The latter count becomes $\sum n_i n_{i+1}$ on the squeezed chain. Allowed hops become ordinary nearest-neighbor hops. Thus, up to constants in each number sector and end terms, $D$ is the sum of the following squeezed densities with $v=-1$,

$$
 h_i=A_i+A_i^\dagger+v z_i z_{i+1},\qquad
 A_i=\sigma_i^+\sigma_{i+1}^-,\quad z_i=n_i-1/2 .
$$

Here $\sigma^+=|1\rangle\langle0|$. The physical $J$ becomes $\sum_i j_i$ with $j_i=i_{\rm im}(A_i-A_i^\dagger)$, where $i_{\rm im}=\sqrt{-1}$ distinguishes the imaginary unit from the site index.

Use the squeezed XXZ energy current $Q_0=i_{\rm im}\sum_i[h_i,h_{i+1}]$ and lift it as above. To check conservation, multiplication on three sites gives

$$
 [h_i+h_{i+1},[h_i,h_{i+1}]]=b_{i+1}-b_i,\qquad
 b_i=(1+v^2/4)(A_i+A_i^\dagger)+2v z_i z_{i+1}.
$$

The four-site terms cancel in pairs by Jacobi and $[h_i,h_{i+2}]=0$. The displayed differences telescope. The polynomial identity is also checked on the eight-dimensional space by [check_charge.py](check_charge.py).

For the overlap, at fixed $n$ all squeezed words with $n$ ones have equal weight. In the physical trace $n/L\to\rho$ in probability by the primitive transfer process. Thus $M/L\to1-\rho$ and local squeezed occupations converge to independent Bernoulli variables of mean $p=\rho/(1-\rho)=(3-\sqrt5)/2$. All overlaps below reduce to local averages since unmatched exchanges have zero trace. The common conversion factor per physical site is $1-\rho$.

Explicitly, put $k_i=i_{\rm im}(\sigma_i^+\sigma_{i+2}^- -\sigma_i^-\sigma_{i+2}^+)$. Expanding gives

$$
 Q_0=\sum_i\{ k_i(1-2n_{i+1})+v j_i(z_{i-1}+z_{i+2})\}.
$$

Each exchange is active with probability $b=2p(1-p)$. The spectator sum has mean $2p-1$ and second moment $p^2+(1-p)^2$. Therefore, per squeezed site, the three inner products $JJ,JQ_0,Q_0Q_0$ are $b$, $bv(2p-1)$ and $b[1+v^2(p^2+(1-p)^2)]$. The overlap fraction is

$$
 \frac{(2p-1)^2}{1+p^2+(1-p)^2}=\frac{7-3\sqrt5}{8}.
$$

This static calculation is the standard current overlap of the [XXZ or spinless fermion chain, Eqs. (12)–(14)](https://arxiv.org/pdf/cond-mat/9611007).

For $|\delta|\to\infty$ and $s|\delta|^3\to\infty$, (5) gives at least this fraction in the limit inferior. The time-domain version gives the same lower limit for $t=o(|\delta|^3)$ with $t>0$. If also $s|\delta|\to0$, the [uniform two-site ceiling](twosite_low.md) tends to zero because $C=O(1+\delta^2)$. For instance $s=|\delta|^{-2}$ lies in the joint limit. No fixed-detuning positive Drude weight follows.

## 3. A specific obstruction at radius two

Now squeeze by $y_j=x_j-2(j-1)$. The off-diagonal part of $D$ allows a nearest hop and a distance-two hop with an empty intervening site. The second restriction follows from preservation of particle order before squeezing. In contrast, the $k_i(1-2n_{i+1})$ part of the candidate $Q_0$ hops over an occupied site with reversed sign.

For all $v$ in the above family, take the matrix element of $[D,Q_0]$ from squeezed positions $\{0,1\}$ to $\{1,4\}$ in an empty neighborhood. The net right displacement is four. Both moves must be length-two right hops, so no diagonal or $v$ term can contribute. Only $Q_0$ moving $0\to2$ over the occupied site, followed by $D$ moving $2\to4$, works. The entry is $+i_{\rm im}$. Translation gives a positive density of such witnesses in the uniform trace by imposing fixed empty buffers around the pattern. A spectator changed on a remote site cannot realize these two required hops. Thus the leading charge equation fails for this family. Other candidate charges and the possibility of diffusion remain open.

## Relation to previous work

[Alcaraz and Bariev](https://arxiv.org/pdf/cond-mat/9904042) studied the constrained XXZ chain. Related constrained XXZ mechanisms occur in [tilted Ising dynamics](https://arxiv.org/pdf/2108.04845) and [Rydberg dynamics](https://arxiv.org/pdf/2403.13790). [Numerical work on the detuned projected chain](https://arxiv.org/pdf/2304.05553) reports ballistic behavior in a large-field regime. The result here combines the overlap with an exact, finite-order charge identity for the microscopic energy current and compares it with a uniform restriction on the trials. It does not extrapolate the effective Hamiltonian to infinite time.
