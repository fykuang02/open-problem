# Small bulk atoms uniformly under tuning of one site and the exterior

Use the adjacency convention and standard Gaussian sites of PC-2080. Let $\mu_0$ be the spectral probability measure at the origin for the infinite lattice, and $J\Subset(-2d,2d)$ a compact interval. Fix
$$
 0<c<1/d,\qquad \eta_*=\exp(-c/\sqrt\lambda),\qquad d\ge3 .
$$

**Partial result, using a recent finite-torus local law.** For every $A>0$, for small enough $\lambda>0$, except on an event of probability at most $e^{-A/\sqrt\lambda}$,
$$
 \sup_{E\in J}\mu_0([E-\eta_*,E+\eta_*])\le C_J\eta_* . \tag{1}
$$
The event of success can be chosen using only the potentials of a **punctured finite cube**. On that event (1) holds for *every* real diagonal value at the origin and every real choice of exterior potentials, including choices made after seeing the interior.

For the original Gaussian model let $\nu(B)=\mathbb E\mu_0(B)$. For any real $q>1$ and Borel $B\subset J$ we have, with $w_E=\mu_0(\{E\})$,
$$
 \mathbb E\sum_{E\in B:w_E>0} w_E^q
 \le (C_J\eta_*)^{q-1}\nu(B)
    +\frac{e^{-A/\sqrt\lambda}}{\lambda\sqrt{2\pi}} |B| . \tag{2}
$$
Thus the **moment measure of atoms** has Lebesgue density at most $C_{J,q}\lambda^{-1}\exp(-(q-1)c/\sqrt\lambda)$, uniformly in the sense of an essential bound. This controls arbitrarily small energy windows even below the local-law scale. It places no bound tending to zero on the *sum of the first powers* of those atoms at fixed disorder. It does not establish continuity.

## 1. Transferring the local law

The input is [Yang and Yin, Theorem 2.1 and (2.1)–(2.10)](https://arxiv.org/pdf/2612.36895#page=12). I use this preprint theorem as stated, without independently verifying its proof. It concerns Gaussian site values on a torus at positive imaginary part. This differs from the fixed-disorder absolute continuity result proposed for **uniform** site values in [OpenAI's manuscript](https://github.com/openai/math/tree/main/preprints/Absolutely-Continuous-Spectrum-for-Weak-Disorder-Anderson-Models-in-Dimensions-at-Least-Three-September-23-2026). See also [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468) for diffusion and eigenfunction spreading estimates.

Fix $c<b<1/d$. Take an even integer $L\sim\exp(b/\sqrt\lambda)$ and $N=L^d$. The sign of the hopping in Yang and Yin is changed by parity conjugation, valid also on the even torus. Their condition
$$
 L^{-1/2+\epsilon_\lambda}\le \lambda\le(\log N)^{-2}
$$
holds with the fixed parameter $\epsilon_\lambda=1/4$. The height $\eta_*$ exceeds $N^{-1+1/2}$ for small $\lambda$. Their bulk margin can be chosen to cover $J$. Their entrywise error tends to zero since for $3/4<\delta_0<1$ the term $\lambda^{\delta_0}\sqrt{\log N}\log(2/\lambda)$ tends to zero and so does the negative power of $N$. The failure probability $N^{-D}$ can be made at most $e^{-A/\sqrt\lambda}$ for large fixed $D$.

We need a bounded, positive imaginary part for the deterministic diagonal term $m=m_L(z)$, $z=E+i\eta_*$, in that theorem. It solves
$$
 m=m_{0,L}(z+\lambda^2m),\qquad \Im m>0 ,
$$
where $m_{0,L}$ is the free torus diagonal resolvent in the $(H-z)^{-1}$ convention.

For any $w$ with $\Im w\ge\eta_*$, the free infinite-volume diagonal $m_0(w)$ differs from $m_{0,L}(w)$ by at most
$$
 C L^{d-1}\eta_*^{-2}\exp(-c_d\eta_* L)=o(1). \tag{3}
$$
The very same error bound compares the coupled random diagonal resolvents when the potential inside the cube agrees and the exterior is arbitrary. To see this, center a fundamental cube at the origin and compare the lattice operator with the direct sum of the torus and the Dirichlet exterior. The difference has only $O_d(L^{d-1})$ hopping terms with endpoints on or outside the boundary. An entry of either resolvent is bounded by $1/\eta_*$. An entry joining the origin to the boundary is bounded by $2e^{-c_d\eta_*L}/\eta_*$: conjugate by a weight exponential in the distance from the origin, clipped at $L/4$, with logarithmic slope $c'_d\eta_*$. On the torus use periodic distance. The diagonal is unchanged and the row and column sums of the hopping change are at most $\eta_*/2$ for small $c'_d$. Apply the resolvent identity to obtain (3). Arbitrary real diagonal sequences are allowed, since the diagonal multiplication is self-adjoint on its maximal domain, hopping is bounded and the clipped weight preserves that domain.

The free transform $m_0(w)$ is uniformly bounded and continuous up to the real line. Indeed it equals $i\int_0^\infty e^{itw}J_0(2t)^d\,dt$ by Fourier transformation, with the Bessel bound $|J_0(2t)|\le C(1+t)^{-1/2}$ by stationary phase at the two nondegenerate extrema of cosine. The integrand is absolutely dominated for $d\ge3$. The limiting imaginary part is strictly positive throughout the open band: each such energy is attained at a regular momentum with all coordinates equal and sine nonzero. Integrating the Poisson kernel in a small coordinate patch with the energy as first coordinate gives a positive lower bound. By compactness the bound is uniform on $J$. Applying (3) first at $w=z+\lambda^2m$ gives boundedness of $m$, then uniform convergence to $m_0(E+i0)$. This argument needs no exclusion of internal critical values.

## 2. Removing one site's randomness

With the stated probability, for the random torus diagonal $G_{00}(z)$ simultaneously on $J$,
$$
 |G_{00}|\le C,\qquad \Im G_{00}\ge c_0>0 .
$$
Write $t$ for the physical diagonal at the origin and $u$ for the vector supported on its neighbors with components one. The Schur complement gives
$$
 \frac1{G_{00}(z)}= t-Q(z),\qquad
 Q(z)= z+\langle u,(H^{(0)}-z)^{-1}u\rangle ,
$$
where $H^{(0)}$ deletes the origin. Consequently $\Im Q\ge c_0/C^2$ simultaneously on $J$. This last event depends only on the other sites of the cube and has at least the same probability. On that event the torus diagonal is bounded in modulus by $C^2/c_0$ **for every $t$**. Apply (3) to pass to all infinite exteriors. Inequality (1) follows because at distance at most $\eta_*$ from $E$ the imaginary resolvent kernel is at least $1/(2\eta_*)$.

## 3. A bound proportional to window length

Conditional on all other sites, averaging the local measure over $t=\lambda V_0$ gives a measure bounded by $dt'/(\lambda\sqrt{2\pi})$ in the energy variable $t'$. Indeed the same Schur complement in infinite volume has $\Im Q>0$ and $\int_\mathbb R \Im(t-Q)^{-1}\,dt=\pi$. Bound the Gaussian density by its supremum, test against nonnegative continuous compactly supported energy functions and let the imaginary part decrease to zero. This proves the measure inequality by Poisson approximation.

On the good event each $w_E^q\le(C_J\eta_*)^{q-1}w_E$. On the complement bound the sum by $\mu_0(B)$ and use the preceding conditional averaging, which is legitimate because the event does not use $V_0$. This proves (2). The density conclusion follows from the same averaging for $\nu$ and the freedom to take $A>(q-1)c$.

For $q=2$ the left side of (2) equals the expected infinite-time Cesàro mean of $|\langle\delta_0,e^{-itH}1_B(H)\delta_0\rangle|^2$, by integrating the time kernel against the two copies of the restricted measure and passing to the limit by bounded convergence. For $B=J$ one can keep $\nu(J)\le1$ in (2) to obtain an $O_J(\eta_*)$ return bound with no inverse power of $\lambda$. The missing step for continuity would be to eliminate even the smallest atoms at fixed $\lambda$. The torus estimate used here cannot be continued to arbitrary $L$ at that coupling.

## Research record

[PC-2080](https://openrsi.foundation/openrsi-physics/commons/p/PC-002080/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks Schur inversion, site tuning, a bounded-density averaging identity and finite atom bounds over 252 parameter combinations on a three-dimensional torus. This does not test the input theorem.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
