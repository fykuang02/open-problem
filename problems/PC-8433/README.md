# PC-8433 · Polynomial control of intensity and local resonance conditions at large peaks

Set the launch site to zero and write
$$
 i\dot\psi_n=J_L\psi_{n+1}+J_R\psi_{n-1}+(V_n+g\rho_n)\psi_n,\qquad
 \rho_n=|\psi_n|^2,\qquad P=\sum_n\rho_n,\quad \pi_n=\rho_n/P .
$$
Take $0<J_L<J_R$, $g>0$, and unit single-site launch as in the question. Write $m_2$ for the variance of the weights $\pi_n$, $M=\max_n\rho_n$ and
$$
 r=J_L/J_R=e^{-\lambda},\qquad J_*=\sqrt{J_LJ_R}.
$$

**Partial results.**

* For every bounded real potential, $M(t)\le C(1+t)^3$ and $P(t)\le C(1+t)^4$. In particular exponential amplification of the total intensity at any positive asymptotic exponent is impossible here. Constants are not uniform as $g\downarrow0$.
* For the independent uniform disorder with any $W>0$ there are deterministic $b<\infty$ and almost surely positive $c_\omega$ such that $P(t)\ge c_\omega(1+t)^{-b}$. Thus $\log P(t)=O_\omega(\log(2+t))$ on both sides. The left part of the normalized packet is confined up to polynomially small errors within a logarithmic distance of the origin.
* A polynomially fast sequence of intensity records requires near-resonances of bounded integer order between the Kerr shifts in a fixed neighborhood of the record sites. Independently, the reviewer showed that $\limsup m_2<1/4$ implies bounded $P$. The new supplement includes eventual equality and the rate condition $m_2(t)\le1/4+o(t^{-2})$.

Section 5 adds a recovery theorem under an all-band Lyapunov exponent condition. All these results include $J_R=1,J_L=0.9,W=6,g=1,2$. They do not decide bounded versus unbounded $P$ or select an asymptotic growth exponent for $m_2$.

## 1. Exact identities

At any finite time all exponential moments of the intensities are finite. In fact the local evolution in $\ell^2$ exists globally because the real onsite frequency drops out of the norm derivative and hopping gives a linear Gronwall bound on the squared norm. For weights $e^{s n}$, first clip the exponent above and below. Adjacent ratios are uniformly bounded, giving finite-time bounds by the same estimate. Pass to the limit using these bounds, or use a slightly larger exponent for domination. With
$$
 c_n=\bar\psi_n\psi_{n+1},\quad I_n=\operatorname{Im}c_n,\quad X_n=\operatorname{Re}c_n,\quad
 \Phi_s=\sum_n e^{sn}\rho_n,
$$
one has
$$
 \dot\rho_n=2J_L I_n-2J_R I_{n-1},\qquad
 |\dot\Phi_s|\le d(s)\Phi_s,\quad
 d(s)=2|J_R e^{s/2}-J_L e^{-s/2}| . \tag{1}
$$
Indeed $\dot\Phi_s=2(J_L-J_R e^s)\sum e^{sn} I_n$ and $\sum e^{sn}|c_n|\le e^{-s/2}\Phi_s$. In particular $\Phi_{-\lambda}=1$. The gauged amplitudes $u_n=r^{n/2}\psi_n$ have unit norm, symmetric hopping $J_*$ and real local Kerr coefficient $g r^{-n}$. Their Hamiltonian is
$$
 H=\sum_n r^n \left(V_n\rho_n+\tfrac g2 \rho_n^2+2J_L X_n\right)
 =V_0+g/2 .
$$
Although this bounds the weighted sum of $\rho_n^2$, it gives only an exponential-in-position pointwise bound on the right. We need higher growth in $\rho$.

## 2. A corrected exponential observable

Let $0<\kappa\le1$, to be chosen small depending on the fixed hoppings and $g$, and set
$$
 E(x)=e^{\kappa((1+x)^{1/3}-1)},\quad h(x)=x E(x),\quad
 D(x,y)=\int_0^1 h''(s x+(1-s)y)\,ds .
$$
The divided difference is smooth through $x=y$. Write $D_n=D(\rho_n,\rho_{n+1})$. Consider
$$
 S=\sum_n r^n h(\rho_n),\qquad
 F=S+\frac{2J_L}{g}\sum_n r^n D_n X_n . \tag{2}
$$
The correction has a precise purpose. The weighted continuity equation yields
$$
 \dot S=2J_L\sum_n r^n D_n(\rho_n-\rho_{n+1})I_n.
$$
Directly differentiating the bond coherence gives
$$
 \dot X_n=-g(\rho_n-\rho_{n+1})I_n+B_n,
$$
where
$$
 B_n=-(V_n-V_{n+1})I_n+
 \operatorname{Re}\,i(J_R\bar\psi_{n-1}\psi_{n+1}
                   -J_L\bar\psi_n\psi_{n+2}).
$$
The terms from $\rho_n$ and $\rho_{n+1}$ in the hopping contribution to $\dot c_n$ are purely imaginary. Consequently the highest-frequency part cancels exactly:
$$
 \dot F=\frac{2J_L}{g}\sum_n r^n(\dot D_n X_n+D_n B_n). \tag{3}
$$

Here are bounds that make this useful at an arbitrarily high local intensity. Differentiation gives for $x\ge0$
$$
 |h''(x)|\le C\kappa E(x),\qquad
 |h'''(x)|\le C\kappa E(x)/(1+x) .
$$
For instance $h'''=3E''+xE'''$, and the largest power at infinity from the three derivatives on the exponential is $x(1+x)^{-2}$. Also
$$
 \sup_{0\le x\le R} E(x)/(1+x)\le C_\kappa E(R)/(1+R),
$$
since the ratio is eventually increasing and has positive minimum. In the correction term take $Y=\max(\rho_n,\rho_{n+1})$. Then $|D_n X_n|\le C\kappa h(Y)$. Summing with the weights costs at most $1+r^{-1}$. Choose $\kappa$ small enough for $S/2\le F\le3S/2$.

In (3) let $R=\max_{n-1\le j\le n+2}\rho_j$. The uncorrected currents, both intensity derivatives and $B_n$ are bounded by $C R$ on this stencil. Thus
$$
 |\dot D_n|\le C_\kappa R E(R)/(1+R),\qquad
 |\dot D_n X_n|+|D_n B_n|\le C_\kappa h(R).
$$
Summing these bounds gives $|\dot F|\le C S\le 2CF$. All differentiation of sums is justified on compact time intervals by (1) and the finite-time norm bound. We conclude $S(t)\le C e^{Ct}$. For every site with $\rho_n\ge1$,
$$
 \kappa((1+\rho_n)^{1/3}-1)\le C(1+t)+\lambda n.
$$
In particular
$$
 \rho_n(t)\le C(1+t+\max(n,0))^3 . \tag{4}
$$

Define $v_+=\inf_{s>0}d(s)/s$. For any fixed $v>v_+$, (1) implies
$$
 \sum_{n>vt}(1+n^2)\rho_n(t)\le C_v e^{-c_v t}.
$$
Choose $s$ with $d(s)<sv$ and absorb the polynomial by giving up a small part of $s$. On the left $\sum_{n\le0}\rho_n\le1$ by the gauge norm. Apply (4) on $0\le n\le vt$ to get
$$
 M(t)\le C(1+t)^3,\qquad P(t)\le C(1+t)^4 . \tag{5}
$$
The same proof after shifting and restarting (2) gives a bound informative on short observation windows. If $M(t_0)=A$, then
$$
 \rho_n(t_0+s)^{1/3}\le (1+A)^{1/3}+C(1+s+\max(n,0)),\qquad s\ge0 ,
$$
since $S(t_0)\le E(A)$ by the fixed gauge norm. This estimate alone cannot distinguish polynomial growth from bounded intensity.

## 3. The opposite inequality for disordered chains

This step and §5 require disorder. Restrict the gauged **linear** operator to the negative half-line with Dirichlet boundary at zero, label sites there by $j=-n\ge1$, and denote its propagator by $U_{jk}(t)$. The one-dimensional localization input is
$$
 \mathbb E\,\sup_t|U_{jk}(t)|\le C e^{-\mu |j-k|},\qquad \mu>0. \tag{6}
$$
This is used for the left half-line alone. It makes no assertion about a non-Hermitian spectral transition.

Here is a derivation to specify the required uniformity. Rescale by $J_*$ and work first on arbitrary finite Dirichlet intervals with eigenpairs $(E_l,v_l)$. For $k<j$, at fixed spectral parameter propagate the normalized left Dirichlet pair at $(k,k-1)$ to $(j,j-1)$. The initial direction is independent of the intervening potentials. By [Bucaj et al., Proposition 3.6 and uniform positivity of the Lyapunov exponent](https://arxiv.org/pdf/1706.06135) growth is at least $e^{a(j-k)}$ except on a random energy set of expected length at most $C e^{-a'(j-k)}$, independent of the potential at $j$. This uses the bounded spectral interval of the uniform-disorder operator. At good eigenvalues
$$
 |v_l(k)|\le e^{-a(j-k)} \|(v_l(j),v_l(j-1))\|.
$$
The sum of $|v_l(k)v_l(j)|$ on these eigenvalues is at most $\sqrt{2}e^{-a(j-k)}$ by orthogonality and Cauchy–Schwarz. At the bad eigenvalues use Cauchy–Schwarz and average the spectral weight at $j$ over its own potential. This average is at most the density bound times the bad-set length, by integrating the imaginary part of the diagonal resolvent $(V_j-z-b(z))^{-1}$ with $\operatorname{Im}b(z)\ge0$ over real $V_j$ and applying spectral inversion. The expectation of the bad overlap sum is therefore at most $C e^{-a'(j-k)/2}$. This proves the finite-interval estimate. Use strong convergence of the bounded operators on finite-support vectors and then Fatou on the supremum over rational times to pass to the half-line.

Fix $0<\sigma<\min(\mu,\lambda)$. By (6) the random constant
$$
 C_\omega=1+\sum_{j\ge1} e^{\sigma j}\left(
 J_*\sup_t|U_{j1}(t)|+
 g\sum_{k\ge1}e^{-\lambda k}\sup_t|U_{jk}(t)|\right)
$$
has finite expectation. In the equation on this half-line the source at $1$ from the missing site is bounded by $J_*$ and the Kerr forcing at $k$ by $g e^{-\lambda k}$ because $|u_n|\le1$. Duhamel, with zero initial data there, yields
$$
 \sum_{j\ge1} e^{\sigma j}|u_{-j}(t)|\le C_\omega t .
$$
For $R=\lceil \log(2 C_\omega(1+t))/\sigma\rceil$ the gauge mass to the left of $-R$ is at most $1/4$. As $P=\sum_n e^{\lambda n}|u_n|^2$ we obtain
$$
 P(t)\ge \tfrac34 e^{-\lambda R}\ge c_\omega(1+t)^{-\lambda/\sigma}. \tag{7}
$$

Together with $\rho_{-j}\le e^{-\lambda j}$, this places the normalized left tail beyond $C_D\log(2+t)$ below any given inverse power $(1+t)^{-D}$ for sufficiently large times, including its second moment. Likewise (1) and (7) give exponentially small normalized second moment beyond $vt$ for $v>v_+$. Clipping to $[-C_D\log(2+t),vt]$ and using the interval variance bound gives
$$
 \limsup_{t\to\infty}\frac{m_2(t)}{t^2}\le \frac{v_+^2}{4}. \tag{8}
$$
Indeed the mean square clipping error is $o(1)$ and standard deviation is Lipschitz in the mean square norm. The exponent two was already known in the question.

One dynamical restriction follows even without measuring the width. The signed coherence responsible for gain must have vanishing time average:
$$
 \left|\int_0^t\sum_n \frac{\operatorname{Im}(\bar\psi_n\psi_{n+1})}{P(s)}\,ds\right|
 =\frac{|\log P(t)|}{2(J_R-J_L)}=O_\omega(\log(2+t)).
$$
A directed front can still result from correlations between position and local current.

## 4. If large records come quickly, they need neighbors

This section is deterministic. Fix an integer $p\ge1$. Let $t_A$ be the first time the largest site intensity reaches $A>2$, and choose a maximizing site $x$ there. Let $s_A$ be the last time before $t_A$ when $\rho_x=A/2$. On this passage set $a_j=\psi_{x+j}/\sqrt A$, $y_j=|a_j|^2$. Thus $1/2\le y_0\le1$ and $y_j\le1$ for all sites.

Suppose $A$ tends to infinity along records with $t_A=o(A^p)$. Then
$$
 \min_{s_A\le t\le t_A}\
 \min_{\substack{k\in\mathbb Z^{2p+1},\ k_0\ne0\\
 \sum k_j=0,\ \|k\|_1\le 2p}}
 \left|\sum_{j=-p}^p k_j y_j(t)\right|\longrightarrow 0 . \tag{9}
$$
This is a finite list of local resonance tests. A small value is necessary along the passage, with no assertion that it suffices for transport. In particular, at some instant another site within $p$ of the peak must have intensity at least $A/(5p)$ for large such records. Otherwise the central contribution has magnitude at least $1/2$ and all others together at most $2/5$.

### Proof by a local approximate integral

Rescale time by $\tau=A(t-s_A)$. In the $a$ variables the Hamiltonian is locally
$$
 H_0+\epsilon H_1,\qquad
 H_0=\tfrac{g}{2}\sum_j r^j y_j^2,\qquad
 H_1=\sum_j r^j(V_{x+j} y_j+2J_L\operatorname{Re}(\bar a_j a_{j+1})),
 \qquad\epsilon=A^{-1}.
$$
Use the Poisson bracket $\{a_j,\bar a_k\}=-i r^{-j}\delta_{jk}$. The common spatial shift factor has canceled. Only brackets of terms on a fixed finite neighborhood are needed, so there is no infinite Hamiltonian sum in the estimates. Equivalently derive the identities on a box of radius $2p+3$ with free ends.

If (9) fails, some subsequence has every indicated divisor bounded below by a fixed $\delta>0$ along the entire passage. We construct on this region
$$
 F_0=y_0+\sum_{h=1}^p\epsilon^h f_h,\qquad
 |F_0-y_0|\le C_{p,\delta}\epsilon,\qquad
 \left|\frac{dF_0}{d\tau}\right|\le C_{p,\delta}\epsilon^{p+1}. \tag{10}
$$
Details of locality and differentiability matter for this step.

Use formal Lie transformations order by order modulo $\epsilon^{p+1}$. The terms have the form $b(y)a^\alpha\bar a^\beta$ with smooth coefficients on the region of division, and phase index $k=\alpha-\beta$. Taking a bracket adds phase indices, including for derivatives falling on the coefficients. Initially each order-one term has index norm at most two and zero index sum. An order-$h$ term has index norm at most $2h$ and support of diameter at most $h$: two interacting supports must overlap, and $H_0$ is onsite. Include the sites of dependence of $b$ in the support. The bracket with $H_0$ is multiplication by $\pm ig\,k\cdot y$. At each order $h$ eliminate just the terms with $k_0\ne0$, dividing by that factor up to the requisite sign. These terms touch the center and involve only sites within $h$ of it. All their divisors are in (9), and the coefficients and finitely many derivatives needed here are uniformly bounded on $|a_j|\le1$ and $|k\cdot y|\ge\delta$. One may smoothly cut off the inverse outside $|k\cdot y|>\delta/2$, agreeing with the exact inverse near $|k\cdot y|\ge\delta$. Pair conjugates to obtain real generators. This construction does not divide by any individual amplitude, so zeros cause no singularity.

The transformed Hamiltonian through order $p$ commutes with $y_0$. Pull $y_0$ back by the inverse formal transformations through that order. The Jacobi identity gives bracket cancellation through order $p$ and the remaining term is $\epsilon^{p+1}\{f_p,H_1\}$. Terms of order $h$ in the pullback can be kept supported on connected sets containing zero of diameter at most $h$, by retaining the original dependency set in each bracket. The remainder therefore uses only sites within $p+1$ of zero. All factors $r^{\pm j}$ and all required derivatives are bounded there independently of $x,A$. This proves (10) for the actual infinite-chain trajectory. Integrating it in scaled time gives
$$
 \tfrac12\le C_{p,\delta}\big(2 A^{-1}+t_A A^{-p}\big),
$$
which is impossible. This proves (9).

### Consequences for sharp localization

The [reviewer of #8783](https://github.com/OpenRSI-Foundation/physics-commons/issues/8783#issuecomment-8098405258) gave the following stronger result, which replaces the previous (11). By taking two independent samples of site position one gets $m_2\ge(1-\max_j\pi_j)/2$. Thus under $\limsup m_2<1/4$ there is a site of mass greater than one half at every sufficiently late time. The open sets of times where individual sites have mass greater than one half are disjoint and cover a connected ray. Hence a fixed site $n_*$ has this property throughout the ray. From the conserved weighted sum,
$$
 P\le r^{-n_*}/\pi_{n_*}<2r^{-n_*},\qquad r=J_L/J_R. \tag{11}
$$
This trajectory-dependent bound supersedes all the previous small-width consequences. The record resonance test (9) is separate. The supplement proves a bound for crossings of half-integer means and extends boundedness to $m_2(t)\le1/4+o(t^{-2})$. For bounded variance it also gives $P,M=O(1+t)$.

[Supplement](supplement.md) · [Check](supplement.py) · [Output](supplement_output.txt) · [Record](supplement_log.md)

Conversely (5) implies a bound in the broad regime. A window of radius $2\sqrt{m_2}$ about the instantaneous mean contains at least $3/4$ of the probability when $m_2>0$, by Chebyshev. Hence
$$
 P(t)\le \tfrac43(1+4\sqrt{m_2(t)}) M(t)
 \le C(1+t)^3(1+\sqrt{m_2(t)}).
$$
For any fixed $B$, $\sum_{|n|\le B}\pi_n\le e^{\lambda B}/P$ by the gauge identity. None of these statements exclude a residual core along subsequences on which $P$ is bounded, or force $P$ to diverge monotonically.

## 5. Recovery near the launch region in the all-band localization regime

A stronger lower conclusion is possible if
$$
 \lambda/2 < L_*:=\min_E L(E), \tag{12}
$$
where $L(E)$ is the Lyapunov exponent per site of the symmetric linear operator of hopping $J_*$ on its almost-sure spectral interval.

**An explicit sufficient condition for (12) is $W>2e J_R$.** In particular it applies to both examples in the question. Indeed start the Dirichlet recursion with $w_0=0,w_1=1$. For each fixed real energy, every subsequent $w_j$ is nonzero almost surely by conditional continuity. Conditional on the past,
$$
 \mathbb E_{V_j}\log|w_{j+1}/w_j|
 =\mathbb E_{V_j}\log |E-J_* w_{j-1}/w_j-V_j|-\log J_*
 \ge\log(W/(2eJ_*)).
$$
The integral of the logarithm of distance over a uniform interval is smallest at its midpoint, by differentiation or symmetry of the distance sublevel sets. The negative part of the log ratio has uniformly bounded conditional expectation, and the positive part is integrable at each finite step by the recursion and the preceding negative-part estimate. Summing gives a lower bound on the expected log norm of the length-$n$ transfer product by $n\log(W/(2eJ_*))$, since its first column contains $w_{n+1}$. Dividing by $n$ and taking the limit proves the bound at every fixed energy with the same constant. Finally $J_*e^{\lambda/2}=J_R$.

For every $\epsilon>0$ there are constants $B<\infty$ and $R>1$ such that almost surely for every sufficiently large dyadic $T$,
$$
 \exists\,s\in[T,T^R],\quad |n|\le\lceil B\log T\rceil
 \quad\text{with}\quad \rho_n(s)>s^{-\epsilon}. \tag{13}
$$
In particular neither $P(t)$ nor $M(t)$ can obey an eventual upper bound by a negative power of time. This is a return somewhere in a logarithmic region, for the **unnormalized** intensity, and does not guarantee a finite share of $P$ at the launch site.

### Finite box and mixed estimates

Use the one-dimensional Dirichlet-box estimates and the finite formal normal form detailed in the companion [PC-8432, §§1–2](../PC-8432/README.md). For precision, take an odd box of length $l=2\lceil B\log T\rceil+1$ centered at zero. For each fixed order $p$, almost surely for all large dyadic $T$ its symmetric linear modes $v_j$ have centers $c_j$ and
$$
 |v_j(n)|\le l^A e^{-\nu|n-c_j|},\qquad
 |k\cdot E|\ge l^{-A}\quad (k\ne0,\ \|k\|_1\le2p,\ k\text{ integral}) ,
 \tag{14}
$$
where $E$ is the vector of eigenvalues and $\lambda/2<\nu<L_*$ can be fixed independently of $p$. The combination estimate follows directly from the companion proof for the additive potential, with $J_*$ rescaled to one. For the stronger decay rate in (14), use the good/bad energy argument of §3 here with $a=\nu$. If $j$ labels a site which is a mode center, that mode's spectral weight at $j$ is at least $1/l$. Thus the probability that **any** mode centered at $j$ sees a bad energy for transfer from $i$ to $j$ is at most $C l e^{-a'|i-j|}$ by averaging at $j$. Use the opposite direction for $i>j$. Sum over all site pairs at distance at least $C_0\log l$ and absorb shorter distances into $l^A$. The failure probability can be made $O(l^{-3})$ and is summable along the stated dyadic sequence. This is why (12) uses the Lyapunov exponent, not the possibly much smaller exponent in the averaged estimate (6).

Write $z_j=\sum_{n\text{ in box}}v_j(n)u_n$ for the gauged mode coordinates and $b_j=e^{\lambda c_j/2}z_j$. Then
$$
 \|z\|_2\le1,\qquad \|b\|_\infty\le l^{A'} \max_{n\text{ in box}}|\psi_n| \tag{15}
$$
by (14). The isolated box has a quartic Hamiltonian with site coefficients $g e^{\lambda n}/2$, so applying a bound with the largest such coefficient would lose a power of $T$ at every step. The following mixed bounds avoid that loss.

In the equation for the mode $j$ the cubic vector-field tensor consists, up to a fixed scalar, of sums of
$$
 e^{\lambda n}v_j(n)v_i(n)v_h(n)v_k(n)
$$
multiplying $z_i\bar z_h z_k$. There are two useful ways to estimate a term.

* Scale the output and **all** inputs to $b$ coordinates. The exponential factor becomes
$$
 \exp\left[\tfrac{\lambda}{2}
 ((c_j-n)-(c_i-n)-(c_h-n)-(c_k-n))\right].
$$
* Keep the output in $z$ coordinates, keep any one input in $z$ and scale the other two to $b$. For instance retaining the $i$ input gives the factor
$\exp[-\tfrac{\lambda}{2}((c_h-n)+(c_k-n))]$.

In either convention the coefficient is bounded by $C l^{A'}$ times $e^{-\gamma \operatorname{diam}(c_j,c_i,c_h,c_k)}$, where $\gamma=\nu-\lambda/2>0$. The same two estimates hold for the linear diagonal field, the normalizing generators as **vector fields**, and the truncated normalizing coordinate map through degree $2p-1$. To verify closure, in a composition of a derivative with a vector field, carry the output scaling down to the inputs. For a mixed output, pass the unscaled designation along the unique branch to the chosen original input. All other branches are fully scaled. Internal factors thus cancel exactly at contracted indices. Diameters add across shared labels as in PC-8432, and index sums cost powers of $l$ only. This applies to each term in a vector-field commutator and hence to Lie transforms. Homological division on Hamiltonian monomials is the same division on their vector fields, since differentiation changes the corresponding signed frequency sum precisely by the output frequency when forming the vector-field divisor. The choice of resonance is unchanged by diagonal scaling. Each divisor costs at most $l^A$. These observations prove the estimates by induction at fixed order, also for conjugate components.

Let $w_j=z_j+\cdots$ denote the transformed amplitudes truncated through degree $2p-1$ as in the companion note. If $\beta_0=\|b\|_\infty\le1$, for the isolated system
$$
 |w_j-z_j|\le C l^{A'}\beta_0^2,\qquad
 \left|\frac{d}{dt}|w_j|^2\right|\le C l^{A'}\beta_0^{2p} . \tag{16}
$$
Indeed each nonlinear correction has at least three factors, one of which can be kept in the bounded $z$ coordinates. In the isolated action derivative the terms through degree $2p$ cancel exactly. Each remaining product has degree at least $2p+2$ and is a product of two unscaled output expressions, each with just one unscaled input. This gives the second estimate. For the coupled system the extra term in this derivative is at most
$$
 C l^{A'}e^{-\gamma \operatorname{dist}(c_j,\partial\Lambda)}
$$
where $\partial\Lambda$ consists of the two end sites. Indeed take the differentiated input of $w_j$ to be the one retained in $z$ coordinates. Its additional forcing has modulus at most $J_*\sum_{x\in\partial\Lambda}|v_i(x)|$ for input mode $i$, since exterior gauge amplitudes are bounded by one. Sum the diameter estimate against (14). All polynomial exponents in this argument are fixed once the order is chosen.

### A cold interval would contradict the persistence of one modal action

At time $T$ at least half the gauge mass lies in $[-D\log T,D\log T]$ for large $T$ with deterministic $D$. On the left this follows from the half-line estimate in §3, and on the right from $\sum_{n>D\log T}|u_n|^2\le T^{-\lambda D}P(T)$ and (5). Choose $R>1$ with $R\epsilon>\lambda(D+1)+1$, then $p$ with $p\epsilon>R+2$, and finally $B>D+2$ with $\gamma(B-D-1)>R+2$. These choices involve no random threshold.

For large $T$, at least one mode with $|c_j|\le(D+1)\log T$ has $|z_j(T)|\ge c/\sqrt l$. Otherwise the modes centered farther away have negligible contribution in the inner interval by (14) and the remaining modes lack the required norm. More explicitly the matrix from the farther modes to the inner interval has Hilbert–Schmidt norm $O(l^{A+1}T^{-\nu})$.

If (13) fails, (15) gives $\beta_0\le l^{A'}T^{-\epsilon/2}$ throughout. Integrating the coupled estimate (16) shows that the chosen mode's squared amplitude changes by $o(1/l)$, including both endpoint coordinate errors. But at the final time (15) gives
$$
 |z_j(T^R)|\le l^{A'} T^{(\lambda(D+1)-R\epsilon)/2}=o(l^{-1/2}).
$$
This contradiction proves (13). All comparisons use a single box for the entire time interval. No matching of eigenvectors across box sizes is needed. The almost-sure statements for all $\epsilon>0$ follow by countable smaller positive rational exponents.

## Context and verification

[Yılmaz, Yuce and Bulutay](https://arxiv.org/pdf/2612.03755) study the disordered equation and the observed crossover to rapid growth on finite windows. [Manda and Achilleos](https://arxiv.org/pdf/2604.02263) consider the nonlinear Hatano–Nelson model with clean broad packets. The proofs here use neither an extrapolation of those finite-size windows nor an assumption on phase mixing. The correction to (2) controls an exponential in the cube root of the **local** intensity under the gauge weight. A bound on the ordinary norm alone or on the gauged quartic energy does not provide that control. The half-line estimate is a linear disordered input to a nonlinear inequality, and the high-record test instead uses the large Kerr frequency as a local perturbative parameter.

Run `python -B -I -X utf8 check.py` with NumPy. The tests use derivatives at explicitly prescribed finite-chain states, including equal neighboring intensities where the divided difference is evaluated by continuity. They check the generating-function cancellation, the gauge energy, the logarithmic norm identity, the first-order local invariant away from resonance and the mixed scaling rule under tensor contraction. [Output](check_output.txt) · [Research log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
