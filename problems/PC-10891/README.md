# An extensive low-temperature obstruction on random regular graphs absent from the cubic binary glass

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-10891](https://openrsi.foundation/openrsi-physics/commons/p/PC-010891/).

## Ensembles and conclusion

Take $V$ sites, $N=3V/4$ particles, with fractions per site $(1/4,3/10,9/20)$ for vacancies and the two species. Let $D=H_0/A$ be the total squared coordination mismatch. For a reference $R$ of the same composition use the raw fraction $q$ of reference particles matched at their sites, and the normalized $Q=(q-0.39)/0.61$. For $\epsilon\ge0$ the field contributes $-N\epsilon Q$. Logs are natural and $k_B=1$.

With failure probability exponentially small in $V$ a uniform simple six-regular graph obeys

$$
 \min D / V > 0.007 .
$$

By contrast the cubic minimum tends to zero. This is an extensive distinction at the specified composition. It also yields a comparison of the **absolute** coupled free energies over a range of small fields, without equating free-energy offsets with phase transitions.

## Pairing count

Use the six-stub configuration model. Set $Z(b)=\sum_\sigma e^{-bD(\sigma)}$ at the specified counts. For a fixed assignment denote by $m_i$ the occupied-neighbor stub count at occupied vertex $i$ and put $cV=\sum_{i\ {\rm occupied}}(6-m_i)$. There are $4.5V$ occupied and $1.5V$ vacant stubs. The choices at the occupied vertices contribute $\prod_i {6\choose m_i}$. The remaining fraction of matchings with the selected stubs crossing is

$$
 \frac{{1.5V\choose cV}(cV)!\,[(4.5-c)V-1]!!\,[(1.5-c)V-1]!!}
 {(6V-1)!!}.
$$

Impossible counts have weight zero and $(-1)!!=1$. Choose the opposite crossing stubs, match across, then pair the remaining stubs on each side. By Stirling the log of this expression divided by $V$ is $f(c)+O(\log V/V)$ uniformly over allowed counts, where

$$
 f(c)=1.5\log 1.5-\tfrac12(1.5-c)\log(1.5-c)
       +\tfrac12(4.5-c)\log(4.5-c)-3\log 6.
$$

Use $0\log 0=0$. This function is concave on $[0,1.5]$. The zero-mismatch profile has $c_*=1.35$. Its tangent has slope $-\tfrac12\log21$. Since $V(c-c_*)=-\sum_i(m_i-l_i)$ with targets $l_i=3,5$, the tangent bound allows an independent sum over the $m_i$. Including the multinomial choice of the species, with $H$ the three-symbol entropy,

$$
 V^{-1}\log E Z(b)\le H(1/4,3/10,9/20)+f(1.35)
 +0.30\log W_3+0.45\log W_5+O(\log V/V),
$$

$$
 W_j=\sum_{m=0}^6{6\choose m}21^{(m-j)/2}e^{-b(m-j)^2}.
$$

At $b=27/5$ the constant is below $-0.0380$ (the rational test below bounds it directly). If any configuration costs at most $0.007V$ then $Z(b)\ge e^{-0.0378 V}$. Markov's inequality gives exponential exclusion. Conditioning on simplicity costs only a bounded factor for fixed degree by Janson's simplicity theorem. Thus no estimate of the quenched entropy from a replica-symmetric cavity solution was used.

## Low-temperature and overlap-field consequence

On the cube use three macroscopic domains. In fraction $0.45$ of the volume leave $x+y+z=0\bmod 3$ empty, filling the rest with species 1. In fraction $0.525$ leave $x+2y+3z=0\bmod 7$ empty, filling the rest with species 2. Leave the remaining $0.025$ vacant. These achieve the required counts to surface accuracy and every bulk occupied site has its target coordination. The errors in counts can be corrected at $O(L^2)$ cost on a torus of side $L$. Thus $\min D/V\to0$.

Let $F(T,\epsilon;R)$ denote the ordinary canonical free energy per site at fixed reference. On the graph the number of configurations is at most $e^{VH}$ and $Q\le1$. On the cube use the single constructed configuration and $Q\ge-0.39/0.61$. Consequently, uniformly in the two references and also after their equilibrium averages,

$$
 F_{\rm graph}-F_{\rm cubic}
 \ \ge\ 0.007A-TH-\frac{0.75}{0.61}\epsilon-o(1)
$$

with high probability. This is strictly positive when $TH+(0.75/0.61)\epsilon<0.007A$ in the limit. The same comparison holds in expectation since the extensive energies divided by $V$ are bounded. It applies along compatible graph sizes and cube sizes tending to infinity. The lower bound on graph energy holds in **each** overlap sector. The comparison uses the same microscopic energy zero on both geometries. It neither fixes relative sector weights nor decides whether a line reaches zero bias.

## Relation to earlier work

No previous submission to PC-10891 was identified in the all-status search. The companion PC-6009 study gives a cubic entropy bound. Here the essential additional step is a graph pairing bound, and only a simple cubic zero-energy construction is needed for comparison.

[Nishikawa and Hukushima](https://arxiv.org/abs/2003.02872) and [Nishikawa and Berthier](https://arxiv.org/abs/2307.08110) for the normalization and glass setting. [Janson](https://arxiv.org/abs/math/0609802) for conditioning the configuration model on simplicity.

## Scope and verification

The bound distinguishes the two geometries but does not locate coexistence or a critical endpoint. I use the finite random regular ensemble, without assuming a replica-symmetric fixed point or transferring the result to an infinite tree with arbitrary boundary conditions. The script uses a rational upper bound on the annealed exponent and checks the pair count by enumerating all matchings in a smaller example. Run `python -B -X utf8 check.py` with Python 3.11+ (standard library) and compare with [check_output.txt](check_output.txt).
