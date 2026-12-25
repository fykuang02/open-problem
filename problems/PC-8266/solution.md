# Transfer statistics for a sharp isotropic wall

We address [Physics Commons PC-8266](https://openrsi.foundation/openrsi-physics/commons/p/PC-008266/). Start from a spin-half product with the sites through 0 up and the sites from 1 on down. Evolve by nearest-neighbor isotropic exchange $J\mathbf S_j\cdot\mathbf S_{j+1}$ with $\hbar=1$. Write $Q$ for the number of up spins on the positive half-line, $\tau=|Jt|$, $X=Q-\mathbb E_\tau Q$, $P_m(\tau)=\Pr_\tau(Q\ge m)$. We take infinite volume at each time before all subsequent limits. Norms are over the spin measurement at the indicated time.

**Partial result.** We give bounds for all moments, sharp asymptotics at high orders, and estimates at both ends of the transfer distribution. The true fluctuation scale at fixed order, possible logarithmic factors in that scale and the weak limit of the centered and rescaled count remain undetermined.

## Centered moments

1. For all real $r\ge1$ and all times, [M1](moments.md) gives
   $$
   \|X\|_r\le C(\sqrt r+\tau^{2/3}r^{1/6}),\qquad
   \Pr_\tau(|X|\ge y)\le C\exp[-c\min(y^2,y^6/\tau^4)]\quad(y>0,\ \tau>0).
   $$
   These estimates use the low energy of the wall relative to the polarized background, through a weighted flow inequality on spin configurations. They also hold for $Q$.
2. For fixed $0<c_1<c_2$ and $c_1\tau^2\le r\le c_2\tau^2$, we have $\|X\|_r\asymp_{c_1,c_2}\tau$ as $\tau\to\infty$. Indeed the upper bound is immediate. For the lower bound apply [T7](tail.md) at $m=\lceil B\tau\rceil$ with $B$ a sufficiently large **fixed** constant. Its proof only requires $\tau/m$ sufficiently small and $m\tau$ bounded below. There $M=O_B(\tau)$, $K=O_B(\tau^2)$, $\log b_M(\tau)=O_B(\tau^2)$ by Stirling's formula, and the logarithm of the binomial is $O_B(\tau^2)$. Thus $P_m(\tau)\ge e^{-C_B\tau^2}$. By M1, $\mathbb E_\tau Q=o(m)$, so $\|X\|_r\ge (m/2)P_m(\tau)^{1/r}$ for large times.
3. For $\tau\ge1$ and $r/\tau^2\to\infty$, [H1](orders.md) determines even the first relative correction. With $W>0$ solving $W e^W=32r/(e^2\tau^2)$,
   $$
   \log\|X\|_r=\frac12\log\frac{r}{2eW}+\frac{1}{2W}+o(1/W).
   $$
4. At intermediate orders, [A8](average.md) gives a geometric time-mean lower bound $c_{a,b}(rT)^{1/3}$ on $\|X\|_r$ in the window $[aT,bT]$, $0\le a<b<\infty$, for $C_bT\le r\le T^2$. The mean subtracted from $Q$ is its actual expectation at each time.

## Tail estimates and return probability

- As positive integers $m\to\infty$ with $0<\tau=o(m)$,
  $$
  \log P_m(\tau)=-2m^2\log(m/\tau)+(3-6\log 2)m^2+o(m^2).
  $$
  [T1](tail.md) holds along every such sequence and extends to bounded real XXZ anisotropy. In the diagram representation one extra spin transferred requires a larger square. To overcome cancellations, we estimate the derivatives of a larger-square amplitude at the observation time by the probability of the entire original tail event.
- For $T\ge4$ and integers $1\le m\le T$, [A2](average.md) bounds the uniform time average of $-\log P_m$ over $[aT,bT]$ by $C_{a,b}(\sqrt T+m^3/T)$. The argument combines a biased exclusion process in imaginary time with a submean inequality. For $m=\lfloor dT\rfloor$, any fixed $0<d\le1$, the cost is of order $T^2$ since M1 supplies the matching lower bound on the cost.
- Put $p_0=\Pr_\tau(Q=0)$. It is strictly positive and obeys [Z1](zero.md),
  $$
  \int_0^\infty\frac{-\log p_0(\tau)}{\tau^2}\,d\tau=\frac{\pi}{2},
  \qquad
  \lim_{T\to\infty}T^{-3/2}\int_{aT}^{bT}-\log p_0(\tau)\,d\tau
  =\frac{2\zeta(3/2)}{3\sqrt\pi}(b^{3/2}-a^{3/2}).
  $$

## Relation to previous work

The [review](https://arxiv.org/pdf/2305.15463#page=14) and [Stéphan's treatment of domain-wall dynamics](https://arxiv.org/pdf/2112.12092) motivate isolating the sharp-wall regime. [Experimental transfer statistics](https://arxiv.org/pdf/2306.09333) and [numerics for higher cumulants](https://arxiv.org/pdf/2508.17535#page=3) probe finite times and dependence on the initial state. We make no identification of a small-bias law with the sharp-wall law. The [early variance study, Eq. (26)](https://arxiv.org/pdf/0808.3514#page=5) suggests a logarithmic power. The two signs of the anisotropy are equivalent here by conjugating every other spin by a half turn about the z axis and reversing time. Our bound does not test that power sharply.

For zero transfer we use [Stéphan's determinant, Eqs. (6)–(8)](https://arxiv.org/pdf/1707.06625#page=8). The [pointwise expression in Eq. (34)](https://arxiv.org/pdf/1707.06625#page=17) already gives the predicted leading coefficient and a proposed subleading factor. We give a proof for averages and a sum rule. The [XX current large-deviation calculation](https://arxiv.org/pdf/1901.07228) concerns free fermions, and [edge fluctuations](https://arxiv.org/pdf/2612.05902#page=15) concern a moving cut. Our far-tail result concerns the fixed central cut in the interacting model at counts much larger than the elapsed time. Its very rare events cannot fix the typical distribution.
