# PC-2230 · Melting of a local plateau in the quantum East chain

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002230/)

**Partial result.** Take the one-dimensional spin-flip East Hamiltonian
$$
 H=N+\lambda V,\qquad N=\sum_j n_j,\quad
 V=-\sum_j n_j X_{j+1},\qquad n=|1\rangle\langle1|,\quad h=1-n.
$$
Use periodic rings or their infinite-chain limit. With the normalization of [Pancotti et al., Eq. (1)](https://arxiv.org/pdf/1910.06616) this is twice the Hamiltonian at $\lambda=e^{-s_{\rm East}}$. Put $s=\lambda^2 t$ in the convention above. I give an error-controlled effective evolution of local occupations on a diverging interval of $s$ and solve the return problem for one vacancy or an adjacent pair in the facilitated background. Two dispersive bound branches contribute a persistent beat to the **coefficient** of the decaying pair-return probability. Separate mobile regions at distance $R$ affect this answer by at most an exponentially small error before an effective light cone reaches them.

The observable for a pair is $h_0 h_1$, a local density correlation. The plateau is the persistence near the initial value on $1\ll t\ll\lambda^{-2}$, up to small virtual corrections. These specific high-density preparations do not address arbitrary glassy states or thermalization at fixed coupling. Other constrained systems have higher orders of freezing, for example the XPX analysis in [arXiv:2510.03159](https://arxiv.org/pdf/2510.03159). For related constrained hopping and collective bound states see [Nicolau et al.](https://research-explorer.ista.ac.at/download/21501/21505/2026_PRXQuantum_Nicolau.pdf). Here the effective model includes an interaction fixed by the **spin-flip** Hamiltonian.

## Local kinetic-scale theorem

Write $b^\dagger=|1\rangle\langle0|$, $b=(b^\dagger)^*$. Define
$$
 D=\sum_j n_j(2n_{j+1}-1)
       -\sum_j n_j(b^\dagger_{j+1}b_{j+2}+b^\dagger_{j+2}b_{j+1}).
$$
For any fixed local observable $O$ commuting with $N$ and any occupation-basis preparation, uniformly in ring size (at least six),
$$
 \left|\langle O(t)\rangle_H-\langle O(s)\rangle_D\right|
 \le C_O\lambda^2(1+|s|)^2.                                               \tag{1}
$$
Here $O(t)$ denotes Heisenberg evolution. The initial state can also be any mixture diagonal in that basis. This is a coherent coarse-grained law: the virtual flips produce facilitated exchange $110\leftrightarrow101$, together with an adjacency energy. The signs and interaction matter for the late-time profile.

To prove (1), split $V=V_++V_-$ by charge under $[N,\cdot]$, with $V_+=-\sum n_j b^\dagger_{j+1}$. Set $S_1=V_+-V_-$. Then $[S_1,N]=-V$ and $[S_1,V]/2=[V_+,V_-]=D$ by multiplication at the same or neighboring sites. The cubic coefficient $C_3$ after conjugation by $e^{\lambda S_1}$ is a finite-range sum with only odd charges. Decompose each local term into charge components by conjugating by $e^{i\theta N}$ and taking Fourier coefficients. With $S_3=\sum_{m\ne0}(C_3)_m/m$ anti-Hermitian, $[S_3,N]=-C_3$. For $S=\lambda S_1+\lambda^3 S_3$ this gives
$$
 e^S H e^{-S}=A+R,\quad A=N+\lambda^2 D,\qquad
 R=\sum_X R_X,\quad \sup_i\sum_{X\ni i}\|R_X\|\le C|\lambda|^4.             \tag{2}
$$
For detail on uniformity, expand each initial local term in nested commutators with $S$. At step $k$ only $C(k+1)$ translated local terms overlap the preceding interval, of length at most $C(k+1)$. The norm per local term of $S$ is $O(|\lambda|)$. Thus the factorial denominator bounds the absolute contribution per starting site at order $k$ by $C(C'|\lambda|)^k$. For a fixed final site there are at most $C(k+1)$ possible starting sites. Terms of degrees below four cancel as above, and the series gives (2) for sufficiently small $|\lambda|$.

For a fixed local $B$, $\alpha_t^A(B)=e^{itA} B e^{-itA}$ is a $D$ evolution for time $s$ of an on-site rotation since $[N,D]=0$. It decomposes into terms on intervals enlarged by $j$ sites, with summed norms weighted by $(1+j)^m$ at most $C_{B,m}(1+|s|)^m$ for $m=1,2$. Indeed take one approximation inside radius $\lceil v|s|\rceil+1$ and telescope successive enlargements beyond it. The exponential finite-range Lieb–Robinson estimate [Nachtergaele, Sims and Young, Theorem 3.1](https://arxiv.org/pdf/1810.02428) gives error $C_B e^{-c(j-v|s|)}$: use conditional expectation onto the interval by averaging unitaries on its complement and sum exponential distance tails. Equivalently this estimate follows by cutting the two boundary bonds in Duhamel's formula and applying the same commutator bound. Constants are independent of the on-site rotation.

It follows from (2) and Duhamel that replacing $A+R$ by $A$ on a fixed local observable costs $C_B\lambda^4|t|(1+|s|)$. Conjugate the initial test as $O+[S,O]+O(\lambda^2)$ in norm. The first correction is still local. Undoing the outer conjugation on $\alpha_t^A(O)$ costs a first commutator and a remainder bounded by $C_O\lambda^2(1+|s|)^2$, using the second weighted estimate and the integral remainder with unitary conjugations. Indeed each commutation against the finite-range sum costs at most $C|\lambda|$ times the current interval length, with at most a constant enlargement. On the first correction a single commutator bound suffices. Both first-order terms have odd charge and vanish in the stated expectation. This proves (1). The infinite-chain statement follows at each finite $t,\lambda$ by locality.

For the same reason, if a configuration agrees with a specified pattern within distance $R$ of the test, its effective answer differs from that pattern's answer by at most $C_O e^{-c(R-v|s|)}$. A ring can be compared to the infinite chain by the same bound when that neighborhood embeds without wrapping. Thus initial positions of other mobile regions enter quantitatively. For random preparations average the estimate, bounding the error trivially on the event of a closer region.

## One vacancy and an adjacent pair

In the infinite facilitated background the sector with a fixed finite number of vacancies has the effective diagonal energy, up to constants,
$2\sum h_jh_{j+1}$. Indeed the full diagonal is length minus three times vacancy number plus this term. Off diagonal a vacancy exchanges with an occupied neighbor only when the site just to the left of the exchanging bond is occupied. These finite-vacancy matrices define bounded operators after the constant subtraction because their row sums are bounded by a constant times vacancy number. Their local dynamics agree with the limiting ring dynamics by the convergent exponential series on finite-vacancy position states.

For a single vacancy at the origin the effective return $\langle h_0\rangle$ is
$$
 P_1(s)=J_0(2s)^2,
$$
by Fourier transforming the nearest-neighbor hopping. For a pair initially at $(0,1)$ use $\langle h_0h_1\rangle$. Its effective return is $P_2(s)=|\mathcal A(s)|^2$ where
$$
 \mathcal A(s)=\int_{-\pi}^{\pi} \frac{dk}{2\pi}
 \left[\sum_{\sigma=\pm,\ c<c_\sigma} w_\sigma(c)e^{-is E_\sigma(c)}
      +\int_0^\pi e^{-2isc\cos\theta} f_c(\theta)\,d\theta\right],           \tag{3}
$$
with
$$
 c=2\cos(k/2),\quad c_\pm=(\sqrt3\pm1)/2,\quad
 m_\pm(c)=\frac{1}{1\pm\sqrt{2-c^2}},\qquad E_\pm=2+m_\pm ,
$$
$$
 w_\pm=\frac{1-c^2m_\pm^2}{1+(1-c^2)m_\pm^2},\qquad
 f_c(\theta)=\frac{2c^2\sin^2\theta}
 {\pi\{((2c^2-1)\cos\theta-2c)^2+\sin^2\theta\}} .
$$
Only evaluate branches in their displayed ranges. Values at isolated integration endpoints are immaterial.

For the derivation write the two positions as $(x,x+d)$, $d\ge1$. Fourier transform $x$. Between $d=1$ and 2 only the left vacancy can move to increase the separation from adjacency. For $d\ge2$ both outward moves occur. By Hermitian symmetry this fixes all inward moves. A diagonal change of phase in the distance variable removes hopping phases. The half-line matrix then has diagonal $(2,0,0,\ldots)$ and hopping magnitudes $1,c,c,\ldots$. At the first site its resolvent in the convention $(z-H)^{-1}$ is
$$
 G_c(z)=\frac1{z-2-m(z)},\qquad
 m(z)=\frac{z-\sqrt{z^2-4c^2}}{2c^2},\qquad m(z)\sim 1/z .
$$
This follows by the tail continued fraction $m=1/(z-c^2m)$. For $c=0$ take $m=1/z$. On the band use $z=2c\cos\theta+i0$ and $m=e^{-i\theta}/c$. The negative imaginary part divided by $\pi$ with the energy Jacobian gives $f_c$. The outside roots obey $(c^2-1)m^2-2m+1=0$ with $|cm|<1$. Substitution gives exactly the two branches and ranges above. Their residues follow by differentiating the continued fraction. At the band endpoints there is no square-summable tail for $c>0$, and the algebraic resolvent has no other singular spectrum. Fourier inversion at the original pair gives (3).

## Lifetime and post-plateau asymptotic

The small-$s$ laws are $P_1=1-2s^2+O(s^4)$ and $P_2=1-s^2+O(s^4)$, the coefficients being the number of allowed moves from the corresponding basis state. Thus for either initial pattern and any sufficiently small fixed drop $\delta>0$, the first time of a drop by $\delta$ is
$$
 t_\delta=\lambda^{-2}\big(s_\delta+o(1)\big)
$$
where $s_\delta$ is the first root $P_i(s)=1-\delta$. Indeed these analytic curves decrease strictly just after zero and the comparison is uniform on compact $s$ intervals. This applies on the infinite pattern or when the agreeing radius tends to infinity as $\lambda\to0$.

The pair has the further asymptotic
$$
 P_2(s)=\frac1s\left|
  \sum_{\sigma=\pm}\frac{w_\sigma(0)}
      {2\sqrt{\pi|a_\sigma|}}\,
   e^{-is(1+\sigma\sqrt2)-i\sigma\pi/4}
               \right|^2+o(s^{-1}),\qquad
 a_\pm=\frac{\pm m_\pm(0)^2}{2\sqrt2}.                                    \tag{4}
$$
Both coefficients are positive and unequal. The beat frequency is $2\sqrt2$ in scaled time. This same leading law holds for the exact local expectation when
$$
 s\to\infty,\qquad s=o(|\lambda|^{-2/3}),\qquad
 s e^{-c(R-vs)}\to0
$$
by (1). For a single vacancy the corresponding leading expression is $\cos^2(2s-\pi/4)/(\pi s)$ by stationary phase. The two initial arrangements thus yield different profiles even after rescaling by their plateau lifetimes.

To prove (4), on each bound branch $E_\sigma$ is strictly monotone in $c^2$, with finite nonzero derivative through its threshold. The weights vanish at the thresholds. The two ends of the momentum interval make one stationary point at $\pi$ modulo $2\pi$, with $E_\sigma=1+\sigma\sqrt2+a_\sigma(k-\pi)^2+O((k-\pi)^4)$. Ordinary stationary phase, and integration by parts off this point, give the amplitudes in (4).

For the band term $0\le f_c\le 2c^2/\pi$. Its total variation in $\theta$ is $O(c^2)$ uniformly: it is a rational function of $\cos\theta$ of fixed degree with a bounded number of monotonicity intervals. Splitting near the stationary endpoints and the nonstationary middle, the oscillatory integral is bounded by $C c^2\min(1,(sc)^{-1/2})$ by the first and second derivative estimates with bounded-variation amplitudes. At each fixed $c>0$ away from the two thresholds the smooth amplitude vanishes at both endpoints, giving $o(s^{-1/2})$. The uniform majorant after multiplication by $\sqrt s$ is $C c^{3/2}$, integrable in momentum. Dominated convergence completes the proof.

Run `python check.py` with NumPy and SciPy for the spin-flip commutator, two-vacancy spectral measure and finite-distance matrix checks.
