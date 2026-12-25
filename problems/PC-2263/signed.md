# Three-component criteria for the signed spin width

The following reductions at infinite temperature use only local spin algebra, translation, rotations and the ordered two-spin charge. They isolate sufficient conditions for the width exponent $2/3$. The identities and variational formulas are unconditional. Bounds on the shape or compressed response at the growing scale are additional dynamical assumptions.

## 1. The separation variable

Use units $J=1$, that is, time $|J|t$ in physical units. The opposite Hamiltonian sign gives the same second moment by time reversal. Write $\chi=1/4$, $S=\sigma/2$, $D=i[H,\cdot]$ and $\alpha_t=e^{tD}$. The expectations below use the infinite product trace $\omega$. For each component $a$ use
$$
 C^a_{ij}=(\mathbf S_i\times\mathbf S_j)^a,\qquad
 j_i^a=C^a_{i,i+1},\qquad
 DS_i^a=j_{i-1}^a-j_i^a .
$$
Thus the current is the antisymmetric product of the other two components. The construction is covariant under simultaneous proper rotations of all spins.

Use the zero-momentum Hilbert space of centered densities with
$$
 \langle X,Y\rangle_0=\sum_x\omega(X^\dagger\theta_xY).
$$
Translations of the same density represent the same vector. One orthonormal basis consists of the nonempty Pauli words with leftmost letter at zero. This follows by trace orthogonality after quotienting out null vectors. A formal spatial sum denotes a density vector in this convention. Write $U(t)$ for the induced unitary group, and use $D$ also for its skew-adjoint generator.

Here are domain details. For a finite Pauli word, a nonzero term of the bond commutator changes the number of nonidentity sites by exactly one. With two occupied sites, one Pauli letter must match and the other must anticommute, so the matching letter disappears. With one occupied site the bond adds one. The absolute column and row sums after anchoring are bounded by $C(m+1)$ on words with at most $m$ occupied sites, by counting overlapping bonds also for the adjoint. This gives the same bound on operator norm on that subspace. Iteration yields analytic vectors on the finite span, hence essential skew-adjointness there. The local commutator series agrees with the physical evolution for short times. At general fixed times the standard finite-range Lieb–Robinson estimate gives an exponentially small norm error outside an interval growing linearly in time. A centered density on $n$ sites has zero-momentum norm at most $\sqrt n$ times its trace Hilbert norm by grouping words by leftmost site. Therefore the approximation by local truncations also converges in the zero-momentum space. Trace invariance and absolute convergence preserve the inner product. Group composition extends the short-time identification to all times.

Fix $a$ and use the orthonormal sequence
$$
 c_r=\sqrt8\,C_{0,r}^a,\quad r\ge1,\qquad
 I(t)=\int_0^t U(s)c_1\,ds,\qquad G_r(t)=\langle c_r,I(t)\rangle_0 .
$$
The factor follows from $\omega((C^a_{0,r})^2)=1/8$. In real space,
$$
 G_r(t)=8\sum_i\omega\!\left(C^a_{i,i+r}\int_0^t\alpha_s j_0^a\,ds\right).
 \tag{S1}
$$
This is a sum of three-spin matrix elements with one time-evolved current, or by continuity with one time-evolved spin and a static cross product. Explicitly the integral equals $-\sum_{x\le0}(\alpha_t S_x^a-S_x^a)$ in pairings with a fixed local observable, taking the remote endpoint to infinity first. The minus sign comes from current into the right half. The correlations are real. Exponential locality gives absolute convergence with any polynomial spatial weights, uniformly on compact time intervals. For example, to pair with $C^a_{i,i+r}$ a centered truncation must reach both endpoints.

Put
$$
 M(t)=\chi^{-1}\sum_x x^2\omega(S_0^a\alpha_t S_x^a).
$$
The main identities are
$$
 \boxed{\quad M(t)=\tfrac12\|I(t)\|_0^2,\qquad M'(t)=G_1(t),
 \qquad \sum_{r\ge1}G_r(t)=t,\qquad \sum_{r\ge1}G_r(t)^2\le2M(t).\quad}
 \tag{S2}
$$
Indeed stationarity and continuity give
$M''(t)=2\chi^{-1}\sum_x\omega(j_0^a\alpha_t j_x^a)=\langle c_1,U(t)c_1\rangle_0$
by two spatial differences against $x^2$. Integrate with $M(0)=M'(0)=0$ and apply Bessel's inequality. The total over separations is proved below. The signed moment is nonnegative by the first identity, even without any pointwise sign of the spin correlator.

Let $c f=\sum_{r\ge1}f_r c_r$ from $\ell^2(\mathbb N_{\ge1})$ to the shape space. Define $(\nabla f)_r=f_r-f_{r+1}$, with no imposed value at zero. Let $T$ be the column operator with
$$
 T_r=\sqrt8\left[
 (\mathbf C_{0,1}\times\mathbf S_{r+1})^a+
 (\mathbf C_{0,1}\times\mathbf S_{-r})^a\right].
$$
In zero momentum,
$$
 Dc=T\nabla,\qquad T^*T=\operatorname{diag}(1/2,1,1,\ldots),\qquad c^*T=0 .
 \tag{S3}
$$
To verify this, take $f$ of finite support. A current on the bond $(x,x+1)$ with a spectator at $x+1+r$ receives the difference $f_r-f_{r+1}$ by continuity. The spectator at $x-r$ gives the same coefficient with the displayed cross-product order. The internal bond for $r=1$ in $c_r$ contributes $(S_x^a-S_{x+1}^a)/2$ before normalization by the two-site exchange identity, and this vanishes in zero momentum. The columns $T_r$ have different diameters. For $r\ge2$ the two terms have distinct anchored supports. Each unnormalized triple product has four orthogonal terms of squared norm $1/64$, by the vector triple product formula. For $r=1$ the supports coincide after anchoring. Their sum before normalization is
$$
 S_2^a(\mathbf S_1\cdot\mathbf S_0)-S_0^a(\mathbf S_1\cdot\mathbf S_2).
$$
The two terms with all axes $a$ cancel, leaving four words, and hence the squared norm after normalization is $1/2$. The degree bound and closedness extend (S3) to all $f\in\ell^2$.

For $f=\mathbf1_{1\le r\le R}$ one has $Dcf=T_R$. Thus
$$
 \frac{d}{dt}\langle cf,U(t)c_1\rangle_0=-\langle T_R,U(t)c_1\rangle_0.
$$
The right side tends to zero at each fixed time by orthogonality of the columns and is bounded by one. The initial pairing is one. Integrating twice proves the total in (S2). This realizes the ordered spin-area identity without applying an infinite-norm conserved charge.

## 2. Criteria in real time

Set $\ell(t)=\sqrt{1+M(t)}$. For a constant $A$ and some $\epsilon>0$, consider the estimates
$$
 \sum_{r\ge1}\big(1+r/\ell(t)\big)^{1+\epsilon}|G_r(t)|^2
      \le A\ell(t)^2,\qquad
 \sum_{r\ge1}|G_r(t)-G_{r+1}(t)|^2\le A .
 \tag{S4}
$$
If both hold for all sufficiently large times, then
$$
                   \ell(t)\asymp t^{2/3}.
 \tag{S5}
$$
The first alone suffices for the lower bound. By (S2) and Cauchy–Schwarz,
$t^2\le A\ell^2\sum_r(1+r/\ell)^{-1-\epsilon}\le C_\epsilon A\ell^3$.
Even the weaker requirement
$|\sum_{r>L\ell} G_r|\le(1-\delta)t$ for some fixed $L<\infty,\ \delta>0$
suffices, by Bessel on the remaining interval. In particular if $\ell(t)=o(t^{2/3})$ on a sequence then **every** fixed multiple of that width carries an $o(t)$ signed sum.

The second estimate alone suffices for the upper bound. Telescoping squares on the half-line gives
$$
 |M'(t)|^2=|G_1(t)|^2
 \le 2\|G(t)\|_2\|\nabla G(t)\|_2
 \le 2\sqrt{2M(t)}\,\|\nabla G(t)\|_2 .
 \tag{S6}
$$
Consequently $|(\ell^{3/2})'|\le C\|\nabla G\|_2^{1/2}$. A time-integrated bound $\int_0^T\|\nabla G(t)\|_2^{1/2}dt=O(T)$ already suffices, for instance a bound on the time average of the squared gradient. There is no even or odd continuation of $G$ through the contact in (S6).

These are tests of the extent and regularity of the three-spin profile. For example define $g_t(x)=G_{\lfloor\ell(t)x\rfloor+1}(t)/\sqrt{\ell(t)}$ on $x\ge0$. Its squared $L^2$ norm is at most two. If $g_t$ converges in $L^1$ to $g$ with integral $b>0$ and $g_t(0)\to d$, then
$$
 \frac{M(t)}{t^{4/3}}\to b^{-4/3},\qquad bd=4/3 .
 \tag{S7}
$$
The first limit follows from $\int g_t=t/\ell^{3/2}$. For the second, $(\ell^{3/2})'=3g_t(0)/4$ exactly. This gives a normalization check involving both the trace at contact and the total weight.

One exact relation shows the role of higher operators in the gradient test. Let $P_m$ project onto Pauli words of degree $m$. The two-site sector of $I(t)$ is $cG(t)$, since the spin-one component of two vector letters is precisely the antisymmetric tensor, with multiplicity one at each separation. The total-spin selection follows by rotation covariance of $I(t)$. Thus
$$
 T\nabla G(t)+P_3 D P_4 I(t)=P_3 U(t)c_1,\qquad
 \|\nabla G(t)\|_2\le\sqrt2\big(1+\|P_3DP_4I(t)\|_0\big).
 \tag{S8}
$$
Indeed $DI=U(t)c_1-c_1$ and the generator changes the degree by one. Only four-site words with an occupied neighboring pair can contribute to the second term. The operator $P_3DP_4$ is bounded. Hence bounded mean square of the projection of $I(t)$ onto such four-site words is another sufficient condition for the upper bound. This is stronger than controlling their image under $P_3DP_4$, where cancellations are possible.

## 3. Exact compression at positive Laplace parameter

The following alternative avoids a pointwise assumption on either $G$ or its gradient. It formulates two tests on the dynamics **with the two-spin sector removed**.

Let $Q=1-cc^*$ and $D_\perp=QDQ$ on the range of $Q$. It is skew-adjoint there. Indeed the off-diagonal blocks of $D$ relative to $c,Q$ extend to bounded operators by (S3) and skew-adjointness. Subtracting those blocks is a bounded skew-adjoint perturbation with the same domain, and the resulting generator reduces both subspaces. Other spin sectors orthogonal to spin one are immaterial. For $\eta>0$ put
$$
 \lambda=\langle c_1,(\eta-D)^{-1}c_1\rangle_0,\qquad
 R_\eta=T^*\frac{\eta}{\eta^2-D_\perp^2}T,\qquad
 B_\eta=\eta I+\nabla^*R_\eta\nabla .
$$
Then
$$
 \boxed{\quad c^*(\eta-D)^{-1}c=B_\eta^{-1},
 \qquad \lambda=\langle e_1,B_\eta^{-1}e_1\rangle .\quad}
 \tag{S9}
$$
Indeed the blocks of $\eta-D$ in order $c,Q$ are $\eta I,\ \nabla^*T^*,\ -T\nabla,\ \eta-D_\perp$. Solve the second equation and substitute in the first. The compression $T^*(\eta-D_\perp)^{-1}T$ equals $R_\eta$ because the involution $(-1)^{\rm degree}$ anticommutes with $D_\perp$ and acts by $-1$ on the range of $T$.

For constants $c_0,C_0>0$ one has the operator inequalities
$$
 c_0\frac{\eta}{\eta^2+C_0}I\ \le R_\eta\le\eta^{-1}I.
 \tag{S10}
$$
The upper bound is spectral. To justify the inverse used below let $A=\eta I-D_\perp^2/\eta$ in quadratic-form notation. Then
$\langle Ty,A Ty\rangle=\eta\|Ty\|^2+\eta^{-1}\|D_\perp Ty\|^2
 \le(\eta+C/\eta)\|y\|^2$
by the uniform degree-three bound. Form Cauchy–Schwarz for $A^{1/2}$ and $A^{-1/2}$ gives
$\langle y,R_\eta y\rangle\langle Ty,A Ty\rangle\ge\|Ty\|^4\ge\|y\|^4/4$.
This proves (S10). The lower bound weakens as $\eta\downarrow0$. It only ensures a bounded inverse at each positive $\eta$.

For any $u,w\in\ell^2$ the following equivalent variational formulas make the two tests concrete,
$$
 \begin{aligned}
 \langle u,R_\eta u\rangle
 &=\sup_{Z\ne0}\frac{|\langle Tu,Z\rangle|^2}
                  {\eta\|Z\|^2+\eta^{-1}\|D_\perp Z\|^2},\\
 \langle w,R_\eta^{-1}w\rangle
 &=\min_{T^*Z=w}\big(\eta\|Z\|^2+\eta^{-1}\|D_\perp Z\|^2\big).
 \end{aligned} \tag{S11}
$$
Here $Z$ lies in the domain of $D_\perp$. The first follows by form duality, and in the second the minimizer is $A^{-1}T R_\eta^{-1}w$. It belongs to the domain, satisfies the constraint, and is form-orthogonal to its admissible variations.

## 4. Two sufficient tests and an exact equivalence

For any integer $L\ge1$ let $u_r=\mathbf1_{1\le r\le L}$ and $w_r=(1-r/L)_+$. One has
$$
 \frac1{\eta L+L^{-2}\langle u,R_\eta u\rangle}
 \ \le\ \lambda\ \le\
 \frac1{\eta L}+\langle w,R_\eta^{-1}w\rangle .
 \tag{S12}
$$
For the lower bound take $f_r=(1-(r-1)/L)_+$ so $f_1=1$, $\nabla f=u/L$, $\|f\|^2\le L$, and use
$\lambda=\sup_{f\ne0}|f_1|^2/\langle f,B_\eta f\rangle$.
For the upper bound use $e_1=u/L+\nabla^*w$ and Cauchy–Schwarz on the two terms of that quadratic form. Taking $L=\lceil\eta^{-1}\rceil$ in the lower bound, (S10) gives $\lambda\ge1/3$ for $0<\eta\le1$. The general upper bound is $\lambda\le1/\eta$.

Take the length $L=\lceil\sqrt{\lambda/\eta}\rceil$. It is determined by the measured current and equals the rounded square root of the exponential average of $M$, since
$$
 \int_0^\infty\eta e^{-\eta t}M(t)\,dt=\lambda/\eta
 \tag{S13}
$$
by (S2). Suppose for all small $\eta$ with this $L$ that
$$
 \frac1L\langle u,R_\eta u\rangle\le C\lambda,\qquad
 \frac1L\langle w,R_\eta^{-1}w\rangle\le C/\lambda .
 \tag{S14}
$$
The first estimate gives $\lambda^{-1}\le\eta L+C\lambda/L\le C'\sqrt{\eta\lambda}$ by (S12), hence $\lambda\gtrsim\eta^{-1/3}$. The second gives $\lambda\le(\eta L)^{-1}+CL/\lambda\le C'/\sqrt{\eta\lambda}$, hence $\lambda\lesssim\eta^{-1/3}$. The tests compare the compressed three-spin response and its inverse on two specified profiles to the full current response. They insert no power law for $\lambda$. They are sufficient conditions and could be stronger than necessary.

In fact
$$
              \lambda(\eta)\asymp\eta^{-1/3}
              \quad\Longleftrightarrow\quad
              M(t)\asymp t^{4/3} .
 \tag{S15}
$$
The reverse implication follows by (S13). In the forward direction let $\mu$ be the spectral probability measure of $-iD$ on $c_1$. It is even by reality. Then
$$
 \lambda(\eta)=\int\frac{\eta}{\eta^2+\omega^2}\,d\mu,\qquad
 M(t)=\int\frac{1-\cos(t\omega)}{\omega^2}\,d\mu ,
$$
with the continuous value at zero. This gives $M(t)\le C t\lambda(1/t)$. For $0<b<1$, split $\lambda(b/t)$ at $|\omega|=1/t$. The outer part is bounded by $2b\lambda(1/t)$, and the inner part by $(t/b)\mu([-1/t,1/t])$. Under the two-sided bounds on $\lambda$, fixing $b$ sufficiently small forces $\mu([-1/t,1/t])\gtrsim t^{-2/3}$. On this interval the kernel of $M$ is at least $c t^2$, proving the pointwise lower bound. The two-sided comparison here matters for the pointwise conclusion.

## 5. The large-separation response is fixed exactly

The normalizations of both comparisons in (S14) arise from the microscopic chain. For **each fixed** $\eta>0$ and the two sequences $v^{(L)}=u/\sqrt L$ or $w/\sqrt L$ just defined, one has
$$
 \|(R_\eta-\lambda I)v^{(L)}\|_{\ell^2}\longrightarrow0
 \qquad(L\to\infty).
 \tag{S16}
$$
In particular
$$
 \lim_{L\to\infty}\frac{\langle u,R_\eta u\rangle}{L}=\lambda,\qquad
 \lim_{L\to\infty}\frac{\langle w,R_\eta^{-1}w\rangle}{L}
             =\frac{1}{3\lambda} .
 \tag{S17}
$$
The second limit uses (S10) at fixed $\eta$, $\lambda>0$ and $\|w\|^2/L\to1/3$. Thus both tests can be posed entirely in the compressed space. Define $\Lambda_\eta$ by the first limit in (S17), compare the two finite averages to their large-separation limits at $L=\lceil\sqrt{\Lambda_\eta/\eta}\rceil$, and ask that the ratios stay bounded from above. This is exactly (S14) up to a fixed factor three. The uniformity at this moving distance is the additional hypothesis.

Here is a proof. For the rest of this section write $v=v^{(L)}$, extended by zero outside $1\le r\le L$. Its norm is at most one, its entries tend uniformly to zero, and $\|v_{\cdot+d}-v_\cdot\|_{\ell^2(\mathbb Z)}\to0$ for each fixed integer $d$. For centered finite Pauli densities $X,Y$ form the zero-momentum representative
$$
 \mathcal B_L(X,Y)=\sum_{r\ge1}v_r\big[X(\theta_r Y)-\omega(X\theta_r Y)I\big].
$$
For two fixed pairs of inputs one has
$$
 \langle\mathcal B_L(X,Y),\mathcal B_L(X',Y')\rangle_0
 =\|v\|^2\langle X,X'\rangle_0\langle Y,Y'\rangle_0+o(1).
 \tag{S18}
$$
To see this expand into finitely many nonempty words. Bounded separations cost $o(1)$ in norm. At large separations the two clusters are recovered by their unique large gap. Equality up to translation requires separately matching the earlier and later shapes. Each successful match shifts the separation by a fixed integer, so its scalar weight is $\|v\|^2+o(1)$. Summing proves (S18). In particular translating either input by a fixed amount changes the lift by $o(1)$, and an input of zero shape norm gives a vanishing lift. Also
$$
 D\mathcal B_L(X,Y)=\mathcal B_L(DX,Y)+\mathcal B_L(X,DY)
$$
using local representatives for the derivation on the right. These assertions require only fixed finite inputs.

Choose a cyclic ordering $a,b,d$ of the three axes and set $s^i=2S_0^i$, $p^i=\sqrt8 C^i_{0,1}$. Define
$$
 \mathcal Z_L(X^b,X^d)=\tfrac12\big[
 \mathcal B_L(X^b,s^d)-\mathcal B_L(X^d,s^b)
 +\mathcal B_L(s^d,X^b)-\mathcal B_L(s^b,X^d)\big].
$$
The two orientations in $T_r$ give
$T v=\mathcal Z_L(p^b,p^d)+o(1)$
in shape norm. The actual locations of the two spectators give a fixed shift by one in one orientation, covered by (S18). Since $Ds^i$ vanishes in zero momentum, the derivative of $\mathcal Z_L$ equals $\mathcal Z_L(DX^b,DX^d)+o(1)$ for fixed inputs.

Take $X^i$ with no single-site words. Then $\|(1-Q)\mathcal Z_L(X^b,X^d)\|_0=o(1)$, since each separated product has at least three sites. Applying $D$ to this discarded part still gives $o(1)$ by (S3). We also have
$$
 T^*\mathcal Z_L(X^b,X^d)
   =\tfrac12\big(\langle p^b,X^b\rangle_0+\langle p^d,X^d\rangle_0\big)v
     +o_{\ell^2}(1).
 \tag{S19}
$$
Indeed for large separations a match with a column of $T$ must identify its bond with the first or second cluster containing $X^i$ and its single site with $s^j$. Orthogonality of the single-site axes fixes $j$. Each matching coefficient sequence is a fixed shift of $v$. Both orientations contribute $1/4$ per axis, and the remaining bounded-separation coefficients vanish in norm. This proves the vector estimate, including for noncanonical input representatives.

For $i=b,d$ approximate $(\eta-D)^{-1}p^i$ by fixed finite sums $X^i$ in the graph norm of $D$ with error at most $\delta$. They can be chosen without single-site words since the single-site subspace consists of conserved spins in this fiber and $p^i$ is orthogonal to it. By (S18) and the derivative calculation,
$$
 \limsup_{L\to\infty}\|(\eta-D_\perp)Q\mathcal Z_L(X^b,X^d)-T v\|_0
 \le C(1+\eta)\delta .
$$
Apply the resolvent of $D_\perp$, of norm at most $1/\eta$, and then $T^*$. By (S19), and by rotational symmetry of the two diagonal current responses, the limsup of the left side of (S16) is at most $C_\eta\delta$. Let $\delta\downarrow0$ to conclude.

This argument identifies an exact asymptotic eigenvalue at large separation, without a uniform rate as $\eta\downarrow0$. Substituting the factorization directly at the dynamically selected distance $L$ would require a separate estimate. No Bethe spectrum is used, and no claim about a driven reservoir contact follows just from the bulk signed moment.
