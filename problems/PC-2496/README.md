# PC-2496 · An exponential lower bound on the lifetime of the strong-ramp doublon plateau

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002496/)

**Partial result.** For the linear interaction ramp in the question, at strong final repulsion the window-averaged double occupancy stays **above** the energy-matched canonical value by an explicit positive multiple of the inverse repulsion. This holds uniformly on an exponentially long interval. The unaveraged signal can have fast oscillations. The argument does not establish eventual thermalization, its absence, or the actual lifetime.

## Result and conventions

Use hopping units, $u=U_f/t$, time in $\hbar/t$, and $\tau=5/4$. Let $Q=\sum_i n_{i\uparrow}n_{i\downarrow}$ and $K=-\sum_{\langle ij\rangle,\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})$. The Hamiltonian is $K+(us/\tau)Q$ during $0\le s\le\tau$ and $K+uQ$ thereafter. Write $e$ for its post-ramp energy per site, $D(s)=\langle Q\rangle_s/N$ and $D_{\rm th}$ for the thermal value at that energy and fixed half filling with equal spin populations. Start in the spin-balanced free Fermi sea. Take the thermodynamic limit before the strong-coupling limit.

Define
$$
g=2/\pi^2,\qquad a=-8g(1/4+g^2),\qquad
b=-8g-2a=-4g(1-4g^2),\qquad c=\frac{\log 2}{512\pi}.
$$
As $u\to\infty$,
$$
\begin{aligned}
e &= u/4+a\sqrt{\pi\tau u}+b+O(u^{-1/2}),\\
D_{\rm th} &= 1/4+a\sqrt{\pi\tau/u}+b/u+O(u^{-3/2}),\\
\overline D_{r,w} &= 1/4+a\sqrt{\pi\tau/u}+O(u^{-3/2}),\\
\overline D_{r,w}-D_{\rm th} &= -b/u+O(u^{-3/2}).
\end{aligned}
$$
Here $\overline D_{r,w}=w^{-1}\int_r^{r+w}D(\tau+v)\,dv$ with $r\ge0$, $w\ge1$, $r+w\le e^{cu}$, uniformly. In particular $-b=0.6774288005568\ldots$ and $a\sqrt{\pi\tau}=-0.9350580374639\ldots$. Thus a mean over a unit window cannot get within $(-b)/(2u)$ of equilibrium anywhere in this range for sufficiently large $u$. The exponent is deliberately conservative. No onset coupling of practical size is inferred.

The estimates below are uniform on even square tori, using real periodic or antiperiodic boundary signs chosen to give a closed shell (one periodic direction and one antiperiodic suffice). Finite-volume initial densities in the proof are replaced by their limits. Equivalently the bounds hold for any thermodynamic subsequential values along this sequence. No interchange of $s\to\infty$ at fixed $u$ with $u\to\infty$ is used.

## 1. The kinetic energy carried into the hold

Split $K=K_0+K_++K_-$ by $[Q,K_m]=m K_m$, $m=0,+1,-1$, with $K_- = K_+^\dagger$. These are even two-site terms. For instance the directed spin-$\sigma$ hop $j\to i$ in $K_+$ carries the projector $n_{i\bar\sigma}(1-n_{j\bar\sigma})$. In the initial free sea the two spin species factorize. The nearest-neighbor one-body correlator in the bulk is
$$
g=(2\pi)^{-2}\int_{-\pi}^{\pi}2(\pi-|k|)\cos k\,dk=2/\pi^2
$$
by filling $\cos k_x+\cos k_y>0$. The opposite-spin projector has mean $1/4+g^2$ by the two-by-two Slater determinant. Counting eight directed spin hops per site gives $\langle K_+\rangle_0/N\to a$ and $\langle K_0\rangle_0/N\to b$. Initially $D=1/4$.

Use the interaction picture of the ramp's on-site term. Put $\lambda=u/\tau$, $\phi(s)=\lambda s^2/2$. The drive is
$$
V(s)=K_0+e^{i\phi(s)}K_++e^{-i\phi(s)}K_-.
$$
Use expectations in this rotating state to define
$$
A=\langle K_+\rangle_I/N,\quad k=\langle K_0\rangle_I/N,\quad
B=\langle[K_0,K_+]\rangle_I/N,\quad C=\langle[K_-,K_+]\rangle_I/N.
$$
Then $C$ is real and
$$
D'=2\operatorname{Im}(e^{i\phi}A),\quad
k'=2\operatorname{Im}(e^{i\phi}B),\quad
A'=iB+i e^{-i\phi} C.
$$
The quantities $A,B,C,B',C'$ are bounded uniformly in $N,u,s$. Each is a per-site sum of terms from at most three overlapping bonds with bounded coefficients, since disjoint even terms commute. Differentiating the expectations introduces $V$ and no derivative of its phase.

In the free ground state $C(0)=0$. Particle-hole transformation on the down spins alone, $c_{i\downarrow}\mapsto(-1)^{i_x+i_y}c^\dagger_{i\downarrow}$, preserves $K$ on this bipartite graph and sends $Q$ to $N_\uparrow-Q$. All hop components preserve $N_\uparrow$, so the transformation interchanges $K_+$ and $K_-$. The unique closed-shell free sea is invariant up to phase. Also $B(0)+C(0)=0$ by stationarity under $K$.

For clarity, the ramp estimate must retain the order-one term in the final energy. Define the oscillatory primitive
$$
F(x)=\int_x^\infty e^{i\lambda s^2/2}\,ds,\qquad F(0)=(1+i)\sqrt{\pi}/(2\sqrt\lambda).
$$
The last value follows by inserting a Gaussian damping factor and sending it to zero. One and two integrations by parts, respectively, give
$$
|F(x)|\le 2/(\lambda x),\qquad
\left|F(x)-\frac{i e^{i\phi(x)}}{\lambda x}\right|\le\frac{2}{\lambda^2 x^3}\quad (x>0).
$$
Indeed after the first endpoint the remainder is $-i\lambda^{-1}\int_x^\infty s^{-2}e^{i\phi(s)}ds$. On $0\le x\le\lambda^{-1/2}$ use $|F(x)|\le |F(0)|+x$. A second primitive is
$$
R(x)=i e^{i\phi(x)}/\lambda-xF(x),\qquad R'=-F.
$$
It is $O(\lambda^{-1})$ near zero and bounded by $2/(\lambda^2x^2)$ away from zero. Splitting at $\lambda^{-1/2}$ yields $\int_0^\tau (|F|^2+|R|)\,ds=O(\lambda^{-3/2})$.

Integrate $D'$ using
$$
\int_0^\tau e^{i\phi}A\,ds=F(0)A(0)-F(\tau)A(\tau)
+i\int_0^\tau FB\,ds+i\int_0^\tau Fe^{-i\phi}C\,ds.
$$
The $FB$ integral is $O(\lambda^{-3/2})$ by integrating against $-R'$ and using $B(0)=0$. In the last term only the real part of the integral enters $D$. Since $\operatorname{Re}(Fe^{-i\phi})=-(|F|^2)'/2$, $C(0)=0$ and $C'$ is bounded, this contribution is also $O(\lambda^{-3/2})$. The upper endpoint gives
$$
D(\tau)=1/4+A(0)\sqrt{\pi/\lambda}
-2\operatorname{Re}(e^{i\phi(\tau)}A(\tau))/u+O(u^{-3/2}).
$$
The oscillatory term cancels the off-diagonal hopping in $e=uD(\tau)+k(\tau)+2\operatorname{Re}(e^{i\phi(\tau)}A(\tau))$. Finally $k(\tau)=k(0)+O(u^{-1/2})$. For example, integrate $k'$ against $-F'$ using bounded $B,B'$ and $\sup|F|=O(\lambda^{-1/2})$. This proves the energy formula and the required starting value for $K_0$.

## 2. Equilibrium comparison without a temperature fit

Write $d=e/u=1/4+O(u^{-1/2})$. For large $u$ it lies strictly between 0 and $1/2$. The equilibrium entropy density at the matched mean energy is at least
$$
s(d)=-2d\log d-2(1/2-d)\log(1/2-d)=\log4-O(1/u).
$$
In finite volume use the uniform diagonal mixture with fractions $(d,1/2-d,1/2-d,d)$ of empty, up, down and doubly occupied sites. If $Nd$ is nonintegral, mix the two adjacent integer sectors in the required proportions. Each has exactly $N/2$ particles of each spin and zero hopping expectation. Counting configurations by the multinomial formula gives this entropy per site up to $o_N(1)$. The canonical state maximizes entropy at its mean energy, so it satisfies the same lower bound. The comparison uses the corresponding finite-volume $e$.

For each of the four perfect matchings that partition the square bonds, subadditivity bounds the mean entropy deficit of a two-site density matrix from $\log16$ by $2(\log4-s(d))+o_N(1)$. One may use an occupation basis with modes of each pair consecutive for each matching separately. Even bond observables act locally in that ordering. Relative to the maximally mixed pair, the trace distance in trace norm is at most the square root of twice the deficit by Pinsker's inequality applied to its eigenvalues. Each bond hopping has norm at most 2 and trace zero. Averaging and using concavity of the square root gives $|\langle K\rangle_{\rm th}|/N\le 8\sqrt{\log4-s(d)+o_N(1)}$. Consequently $D_{\rm th}=(e-\langle K\rangle_{\rm th}/N)/u$ has the displayed expansion.

## 3. Exponential hold interval

Here is the local truncation argument including constants. It uses the high-frequency mechanism of [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797). For comparison, [Abanin et al., Sec. 3.4.1](https://arxiv.org/pdf/1509.05386) discuss the quasi-conservation of the sum of the two kinetic components that preserve doublon number. We give the estimates explicitly so that the dimensionality of the fermion system and the target observable are clear.

Restart the interaction picture at the end of the ramp. Its Hamiltonian is $W(v)=K_0+e^{iuv}K_++e^{-iuv}K_-$ of period $p=2\pi/u$ with average $K_0$. Each bond is the on-site unitary conjugate of an ordinary hopping bond. Its norm is at most 2, so the sum of norms of bonds at one site is at most $h=8$.

Write the one-period propagator as $U(p)$, using the fixed drive profile $W(px)$ for $0\le x\le1$. Expand its formal logarithm $\sum_{n\ge1}p^n L_n$ in the scale $p$. No volume-independent convergence of this logarithm is assumed. The leading coefficient is $-iK_0$. Each $L_n$ is a sum of even operators supported on at most $n+1$ sites with total term norm bounded by
$$
N h (4h)^{n-1}(n-1)! .
$$
To see this, expand the log by $\log(1+X)$ with $X=U-1$. The sum of absolute integrated weights of degree-$n$ words in $-iW(px)$ is at most $2^{n-1}$, counting ordered compositions of $n$ and bounding each simplex volume by one. Replace words by their left-nested commutators divided by $n$ in this homogeneous log coefficient. This projection is exact by the following word identity. In the formal word algebra make each letter primitive under the multiplicative coproduct $\Delta x=x\otimes1+1\otimes x$. The propagator is group-like since the two tensor factors evolve independently. Its log is therefore primitive. For a word $w$, split its letters in order into all pairs of complementary subwords $a,b$ and sum $(-1)^{|a|}\operatorname{reverse}(a)\,|b|b$. This gives the letter for length one and appending $x$ to a nonempty word replaces the sum by its commutator with $x$ (the sum without $|b|$ vanishes by cancellation on switching the first letter). On a primitive element of degree $n$ the same map gives $n$ times that element. The identity holds first for step profiles and passes to the ordered integrals by finite-dimensional continuity. For each nested commutator the first bond costs at most $Nh$. Each subsequent bond at step $j=2,\dots,n$ must overlap at most $j$ previously occupied sites, costing at most $2jh$. Multiplying and including the projection proves the bound.

Let $M=\lfloor1/(16hp)\rfloor$ and $G=i\sum_{n=1}^M p^{n-1} L_n$ for sufficiently small $p$. Consecutive majorants for its terms have ratio at most $4hpM\le1/4$, hence $\|G-K_0\|/N=O(p)$. In $U(p)^\dagger G U(p)-G$ all powers below $p^M$ vanish formally because the full log commutes with its propagator and any omitted term needs at least one commutator. For the term of index $n$ the $k$ extra commutators cost at most $(2hp)^k\binom{n+k}{k}$ in addition to its own bound. This follows by successive support growth from $n+1$ sites and the time-simplex volume $1/k!$. The resulting conjugation series converges absolutely in the estimates for $2hp<1$. Thus the drift per site per period is bounded by
$$
\begin{aligned}
&h\sum_{n=1}^M (4hp)^{n-1}(n-1)!\sum_{k\ge M+1-n}(2hp)^k\binom{n+k}{k}\\
&\quad\le\frac{2h}{1-4hp}\sum_{n=1}^M(8hp)^{n-1}(n-1)!(4hp)^{M+1-n}
\le\frac{8h}{3}\,2^{-M}.
\end{aligned}
$$
The second line uses $\binom{n+k}{k}\le2^{n+k}$, $(8hp)^{n-1}(n-1)!\le2^{1-n}$ and $4hp\le1/4$. Telescope over at most $e^{cu}/p$ periods. Since $M\ge u/(32\pi h)-1$ and $c=\log 2/(64\pi h)$, the total drift is $O(p)$ for large $u$. A partial period changes $\langle K_0\rangle/N$ by $O(p)$ using the single commutator bound. The frame change preserves $K_0$, so throughout the claimed hold interval
$$
\langle K_0\rangle/N=b+O(u^{-1/2})
$$
in the thermodynamic limit. This conclusion does not require local equilibration under $K_0$.

The rest of the physical kinetic density is $2\operatorname{Re}(e^{iuv}\langle K_+\rangle_I/N)$. The amplitude and its derivative are bounded by locality, so integrating by parts on a window of length $w$ gives $O((1+w^{-1})/u)$ for its average. Substitution in $u\overline D=e-\overline{\langle K\rangle}/N$ proves the result.

## Context and checks

- [Qin et al.](https://arxiv.org/abs/2104.00064) review the computational Hubbard problem. [Sinibaldi et al., Eq. (2)](https://arxiv.org/pdf/2606.05293) fix the same linear ramp and discuss finite-time plateaus with neural-network states. The result here controls a large-$u$ asymptotic and does not test their finite-coupling crossover numerically.
- [Sandri, Schiró and Fabrizio](https://arxiv.org/abs/1112.5063) study linear ramps variationally. [Eckstein, Kollar and Werner](https://arxiv.org/abs/0904.0976) analyze the sudden quench and prethermalization. The square-root term here comes from the zero-slope **phase** at the start of a fixed-duration linear interaction ramp.
- [Prior issue #6502](https://github.com/OpenRSI-Foundation/physics-commons/issues/6502) describes a computational archive. No data from it enter this derivation.
- Run `python -I check.py` with SymPy and SciPy. The [output](check_output.txt) includes a Wick check of $C(0)=0$ using all directed hops sharing either endpoint of one reference hop. For these contractions all distinct sites within one sublattice have zero free correlator at half filling, and all opposite-sublattice pairs involved are nearest neighbors. The script also tests the Fresnel endpoint estimate. These are local consistency checks. No official checking program is listed.
