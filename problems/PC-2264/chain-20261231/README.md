# PC-2264 · A lifetime estimate uniform down to zero bias for trimer quenches

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002264/) · [earlier note #5073](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5073/)

**Partial result.** Keep the [trimer preparation and conventions](../solution.md), but choose any $0<\mu\le1$, including a fixed bias independent of $a=|\lambda|\le1$. For $s=Jt$ the infinite-chain local chirality satisfies
$$
  |m_{a,\mu}(t)-\mu/32|\le C\mu(a+a^2|s|).
$$
In particular there is a common $c>0$ so that the normalized signal stays within half its initial value for $|s|\le c a^{-2}$ for every sufficiently small $a$. This extends the preparation range of the previous result. Its longer $a^{-7/3}$ window for the special shrinking bias $\mu=a^{7/6}$ remains stronger there.

## An entropy estimate valid along the entire trajectory

Take a periodic ring of $L$ sites divisible by three. Mix the three translates of the product of trimer states $(1+\mu q)/8$, with $q=\mathbf S_1\cdot(\mathbf S_2\times\mathbf S_3)$, $\mathbf S=\boldsymbol\sigma/2$. Write $\tau$ for the maximally mixed state on the indicated sites. For one trimer, $\|q\|\le3/4$ and $\operatorname{Tr}(q^2)/8=3/32$. Applying $\log(1+x)\le x$ on each eigenvalue shows
$$
 D((1+\mu q)/8\Vert I/8)\le3\mu^2/32.
$$
Tensor additivity and convexity give $D(\rho_s\Vert\tau_L)\le L\mu^2/32$ at every $s$ by unitarity. Translation invariance is also conserved. Partition the ring into $\lfloor L/r\rfloor$ intervals of length $r$ and a remainder. Entropy subadditivity gives
$$
 \lfloor L/r\rfloor D(\rho_{s,[1,r]}\Vert\tau_r)\le D(\rho_s\Vert\tau_L).
$$
Thus every traceless $r$-site observable $X$ has $|\langle X\rangle_s|\le\mu\sqrt{r/8}\|X\|$ for $L\ge 2r$, by quantum Pinsker with natural logarithms. This step bounds the expectation in the evolved state with a constant independent of the size of its causal cone.

## Almost conservation

In units of $J$ take $H+\lambda V$ with nearest and next-nearest exchange respectively. With $C_{ab}=\sum_j\mathbf S_j\cdot(\mathbf S_{j+a}\times\mathbf S_{j+a+b})$, $Q=C_{11}$, $P=C_{12}+C_{21}$, the [finite Pauli identities (D1)–(D2)](../dressed.md) give
$$
 \frac{d}{ds}\langle Q+\lambda P\rangle_s=\lambda^2\langle i[V,P]\rangle_s .
$$
The identities apply on all sufficiently large rings by summing the local cancellations periodically. Both $P$ and $i[V,P]$ have traceless fixed-range densities. For the latter, group all exchange terms meeting one density of $P$ into its commutator, which fits on eight sites. Hence their expectations per site are each bounded by $C\mu$. Integrating and removing $P$ at both endpoints proves the stated estimate on the ring. Only aligned trimers contribute initially, so $m(0)=\mu/32$. Finite-range dynamics gives the infinite-chain limit at each finite $s$ with the same constants. The estimate also applies to nonnegative normalized time averages in the window.

The reference energy and spin densities are zero, with zero thermal chirality. The bound is a lower bound on the persistence time for this family. It neither proves thermalization nor identifies a lifetime exponent for a general quench.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
