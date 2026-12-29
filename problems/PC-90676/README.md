# Reduced-mass interpolation for hydrogen stability and a one-center pair estimate

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-90676](https://openrsi.foundation/openrsi-physics/commons/p/PC-090676/) · Research note. OpenAI Codex assisted with the derivation, writing and checks. Independent review is pending.

## What changes with the mass ratio

For two spin-half fermionic species of charges $\pm1$, let their respective masses be $m_+>0$ and $m_->0$. Write $\mu=m_-m_+/(m_-+m_+)$, $\lambda=\mu/m_+$, and $N=n+p$ for the total count. Hydrogen binds by $\mu/2$. I derive a mass-uniform comparison, a sharp structural statement about the worst mass ratio, and an improved one-center estimate. My full-range numerical consequence depends on a recent external certificate and is **conditional**.

The issue concerns [Fefferman's stability hypothesis](https://ems.press/journals/rmi/articles/10751) in [Brydges and Martin, (7.33)](https://arxiv.org/abs/cond-mat/9904122). Earlier progress includes [Qian #5642](https://github.com/OpenRSI-Foundation/physics-commons/issues/5642) on minority counts, [Damböck #5944](https://github.com/OpenRSI-Foundation/physics-commons/issues/5944) through five particles, [Chen #6374](https://github.com/OpenRSI-Foundation/physics-commons/issues/6374) for the bulk, and [Ma #13321](https://github.com/OpenRSI-Foundation/physics-commons/issues/13321) on two protons. [Purohit #14027](https://github.com/OpenRSI-Foundation/physics-commons/issues/14027) proposes a computer-assisted full clamped bound of $0.494$, which by simply discarding nuclear kinetic energy yields the strict comparison for nuclear masses above $247/3$ at electron mass 1. Here the clamped argument, **if valid**, yields the same fractional gap for **every** mass ratio, even equal masses. No Lean compilation or verification of the earlier interval certificates is claimed.

## Exact interpolation principle

Let $T_-$ and $T_+$ denote the sums of $-\Delta/2$ in the two groups. Use the full signed Coulomb interaction $V$, including the repulsion of both species. A dilation $x'=\mu x$ changes the Hamiltonian to $\mu$ times

$$
 H_\lambda=(1-\lambda)T_-+\lambda T_++V .
$$

For $n,p\ge1$, $N\ge3$, put $B_{np}(\lambda)=-\inf H_\lambda/(N-1)$ in reduced units. At $\lambda=0$ this means the supremum binding cost with stationary positive particles of arbitrary distinct positions, and at $\lambda=1$ the reversed problem. Denote $b_{np}=B_{np}(0)$. Then

$$
 \frac1{B_{np}(\lambda)}
 = 4(N-1)\inf_{\langle V\rangle<0}
 \frac{(1-\lambda)\langle T_-\rangle+\lambda\langle T_+\rangle}
 {\langle V\rangle^2}
 \ \ge\ \frac{1-\lambda}{b_{np}}+\frac{\lambda}{b_{pn}}. \tag{1}
$$

The infimum uses smooth normalized compact trials with both antisymmetries. To see the identity, take the dilation orbit of each trial, on which the energy is $a^2\langle T_\lambda\rangle+a\langle V\rangle$. Minimize in $a>0$ and take the infimum over trials. Negative trials exist by separating one atom and the remaining charges far apart. More precisely take a compact atom trial with negative energy and dilute the spectators in mutually disjoint distant supports, antisymmetrizing each species. Coulomb forms are continuous in the kinetic form norm by the relative-coordinate Hardy inequality. Finiteness at fixed counts in the clamped problem follows, for example, by dividing each mobile kinetic energy equally among the fixed centers and using the hydrogen ground energy. At interior masses the direct convex combination of the two clamped forms already gives finiteness.

At an endpoint, integrating a clamped inequality over the stationary variables gives one direction. Conversely approximate the fixed-position trial with smooth mobile orbitals and localize the stationary particles in disjoint small balls at those positions, using an antisymmetric product of their packets. Mobile antisymmetry is retained. The stationary kinetic energy has coefficient zero. The nuclear repulsion is continuous there, and each potential averaged against the bounded compact mobile density is continuous in its center by local integrability of Coulomb. Shrinking the packets proves equality of the endpoint infimum and the clamped value. Thus exchanging species gives $B_{np}(1)=b_{pn}$.

The reciprocal in (1) is concave as an infimum of affine functions. This proves the inequality and permits any upper estimates of the two clamped costs in its denominators. Equivalently split $V$ between the two kinetic energies in optimized proportions. The function is upper semicontinuous, and its chord gives the matching lower limit at both endpoints.

More generally take any nonempty set of count pairs closed under interchange and let $B$ be the supremum of the sector costs. Then $1/B$ is again an infimum of affine functions, now symmetric under $\lambda\mapsto1-\lambda$. It is nondecreasing on $[0,1/2]$ by symmetry and concavity. The preceding endpoint argument applies to the supremum as well, using $1/\infty=0$. Thus the **worst ratio to atomic binding over finite positive masses equals the optimal clamped ratio**, approached in the infinite mass imbalance limit, and equal masses minimize the worst ratio. This includes arbitrary cutoffs in $N$ invariant under interchange. The statement uses Fermi symmetry of both species when both clamped inputs require it.

## One mobile center and a pair improvement

For $n\ge2$ mobile electrons around one stationary proton I obtain

$$
 H_{n,1}^{\rm clamp}\ge-\frac5{16}n .
$$

Start with two electrons. If $P$ projects on the product of two spatial hydrogen $1s$ states, with spin unrestricted, the spectral gap gives $h_1+h_2\ge-1+(3/8)(1-P)$. The weighted Cauchy inequality in #5642 gives $1/r_{12}\ge P/\mathbb E_{1s,1s}r_{12}$. It follows directly by inserting $r_{12}^{1/2}$ and $r_{12}^{-1/2}$ on opposite sides of the inner product with the ground product. Instead of bounding the distance by the sum of the radii, average it exactly. Independent radii have density $4r^2e^{-2r}$ and for $r\ge s$ the angular mean is $r+s^2/(3r)$ by integration over the cosine. Therefore

$$
 \mathbb E r_{12}
 =32\int_0^\infty\int_0^r
 r^2s^2 e^{-2r-2s}\left(r+\frac{s^2}{3r}\right)ds\,dr
 =35/16 .
$$

Expanding after $r=s+t$ gives the attached factorial evaluation. Since $16/35>3/8$, the pair energy is at least $-5/8$. Sum the two-electron inequalities over unordered pairs and divide by $n-1$. Each one-electron term occurs once after division, and the unused repulsion has nonnegative coefficient. This proves the estimate. It improves the $-2/3$ two-electron bound used in #5642 and can be intersected with the Pauli bound $-1-(n-2)/8$ at larger counts.

Using the opposite clamped bound $b_{1n}\le0.4995$ from #5642 gives for every $n\ge2$

$$
 B_{n1}(\lambda)\le
 \left((1-\lambda)\frac{16}5+\lambda\frac{2000}{999}\right)^{-1}.
$$

At equal masses this is below $0.385$ in reduced units, hence below $77\%$ of the atomic binding. The reversed orientation replaces $\lambda$ by $1-\lambda$.

## Numerical consequences by provenance

* Invoking #5944 in both orientations gives $H\ge-0.4975\mu(N-1)$ for $3\le N\le5$.
* The clamped inequality $H_{\rm fixed}\ge-(1841/4000)N$ attributed to Chen's argument in §1 of #14027, consistent with the fixed-nuclei reduction in #6374, gives $H\ge-(1841/4000)\mu N$ for both moving species. For $N\ge13$ the fractional cost compared to the atom is at most $23933/24000<1$. This step assumes the fixed-nuclei intermediate bound, stronger in scope than the physical-mass statement alone.
* Conditional on the full clamped estimate in #14027, $H\ge-0.494\mu(N-1)$ at all counts outside the vacuum and the atom. Pure single-species sectors have nonnegative energy. This gives a gap of at least $1.2\%$ of atomic binding in the coefficient. At the card's mass $1836.15$ the coefficient is below $0.49374$ Hartree.

For this last conditional case one may even take distinct chemical potentials $-\mu c_-$ and $-\mu c_+$ with $0.494\le c_\pm<1/2$. Among all nonempty counts the atom uniquely minimizes ground energy minus chemical work in the sense of particle counts. A mixed competitor with $N\ge3$ has excess at least $\mu[0.006+(n-1)(c_--0.494)+(p-1)(c_+-0.494)]$. A one-species competitor has excess at least $\mu(1/2-\max c_\pm)$. This is a cluster comparison only. It establishes no finite-temperature equation of state. Independently verifying the intermediate particle-number certificates remains essential for an unconditional all-count conclusion.

## Reproduction

Run `python -B check.py` and compare with [the recorded output](check_output.txt). See [research log](log.md) for scope and provenance.
