# PC-90953 · Unconditional entropy decay from the projected equations

**Proposed completion of the [non-regularized kinetic ABP question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090953/).** For every admissible global solution in the question with $\alpha,\beta>0$ finite,
$$
 \lim_{t\to\infty}H(f_t\mid f_*)=0 .
$$
This argument makes no existence, uniqueness or rate claim. It uses the dissipation inequality (2), velocity-moment estimate (3), and the unconditional weak convergence of positions established in the [first part](../README.md). No bound on the collective-variable Fisher information over late windows is needed.

Write $x=(y,z)=(x_1,x_2)$, $y\in\mathbb T^m$, $v=(v_y,v_z)$, and $r(t,y)=m_t(y)$ for the collective marginal. Use normalized torus volume. The acceleration apart from friction is
$$
 B_t(x)=-\nabla U(x)-(\alpha/\beta)(\nabla_y\log r(t,y),0).
$$
Let $M$ be the Gaussian with covariance $\beta^{-1}I_d$. The preceding results give
$$
 \int_1^\infty D(t)\,dt<\infty,\qquad
 D(t)=\int |W_t|^2 f_t,\qquad
 W_t=\nabla_v\log(f_t/M),
 \qquad r(t)\Rightarrow r_* .
$$
At finite dissipation interpret $f_t W_t=\nabla_v f_t+\beta v f_t$, with score zero on the zero set. The second moments are bounded uniformly for $t\ge1$. Also
$\mathcal E(t)=H(f_t\mid f_*)+\alpha H(r(t)\mid r_*)$
is nonincreasing. We first control the **marginal entropy** on unit intervals and then the **conditional entropy** on their fibres.

## 1. Uniform integrability of the marginal entropy

Let $j(t,y)$ and $P(t,y)$ be the first and second $v_y$ moments, integrating over all velocities and $z$. Put $g(t,y)=\int f_t\nabla_y U\,dz\,dv$. The projected moment equations are
$$
 \partial_t r+\operatorname{div}_y j=0,\qquad
 \partial_t j+\operatorname{div}_y P+(\alpha/\beta)\nabla_y r=-j-g .
 \tag{4}
$$
All terms are distributional. In particular the pressure term is exact because $r\nabla_y\log r=\nabla_y r$. With $E=P-r I_m/\beta$, estimate (3) gives
$$
 \int_{T-1}^{T+2}(\|j\|_1+\|E\|_1)\,dt\longrightarrow0 .
 \tag{5}
$$
The $L^1$ norms of $r,j,P,g$ on these windows are uniformly bounded.

Consider the symmetric space-time tensor of size $m+1$
$$
 A=\begin{pmatrix}
 r & j^\top\\
 j & P+(\alpha/\beta) r I_m
 \end{pmatrix}.
$$
Its row divergence equals $(0,-j-g)$. By conditional covariance, $P-jj^\top/r$ is positive semidefinite. Since $r>0$, the Schur complement proves
$$
 A\ge0,\qquad \det A\ge(\alpha/\beta)^m r^{m+1}.
$$
Translate time by $T$, extend periodically in space to Euclidean coordinates and multiply by a fixed nonnegative smooth cutoff $\chi$ supported in $(-1,2)\times(-2,3)^m$ and equal to one on $[0,1]\times[0,1]^m$. The localized matrix $\chi A$ has uniformly bounded $L^1$ norm and divergence in $L^1$, since the added term is $A\nabla\chi$. It vanishes near the boundary of a fixed ball containing the support, so its normal trace is zero.

Apply [Serre, *Compensated integrability*, Theorem 2.2](https://arxiv.org/pdf/1803.02641#page=6). In dimension $m+1$ this bounds the integral of $(\det(\chi A))^{1/m}$ by a dimensional constant times the total divergence measure to power $1+1/m$ for a positive semidefinite tensor of zero boundary trace. Hence
$$
 \sup_{T\ge2}\int_T^{T+1}\int_{\mathbb T^m} r^{1+1/m}\,dy\,dt<\infty. \tag{6}
$$
Strict positivity of $\alpha$ enters here. This controls the entropy tails without estimates on derivatives of the bias.

## 2. Strong compactness in space-time

Set $c=(1+\alpha)/\beta$. Add the time derivative of the first equation in (4) to the spatial divergence of the second. The resulting **elliptic** equation on space-time is
$$
 (\partial_{tt}+c\Delta_y)r
 =-2\partial_t\operatorname{div}_y j
  -\operatorname{div}_y\operatorname{div}_y E
  -\operatorname{div}_y(j+g). \tag{7}
$$
Here $\Delta_y=\sum_i\partial_{y_i}^2$. It is essential to retain the mixed derivative of $j$.

Localize the translates as in Sec. 1 with the same $\chi$, and put $u_T=\chi r(T+\cdot,\cdot)$ on $\mathbb R^{m+1}$. By the product rule,
$$
 (1-\partial_{tt}-c\Delta_y)u_T
 =h_T+\sum_i\partial_i b_{i,T}
       +\sum_{i,l}\partial_i\partial_l a_{il,T}, \tag{8}
$$
where indices include time. All coefficients on the right have support in a fixed compact set. The $h_T,b_{i,T}$ are uniformly bounded in $L^1$, and $\sum_{i,l}\|a_{il,T}\|_1\to0$. Indeed the only order-two sources are cutoff multiples of $j,E$ from (7). Terms containing a derivative on the cutoff have at most one remaining derivative, which can be moved outside the product plus a term of order zero. This applies also to commutation of the elliptic operator with $\chi$ on the left. Now use (5).

Let $G$ denote the convolution kernel of the inverse operator in (8). Both $G$ and its first derivatives are integrable. For instance,
$$
 G=\int_0^\infty e^{-s}K_s\,ds
$$
with $K_s$ the anisotropic heat kernel of $\partial_{tt}+c\Delta_y$. Its first derivatives have $L^1$ norm $O_c(s^{-1/2})$. The functions
$$
 v_T=G*h_T+\sum_i(\partial_i G)*b_{i,T}
$$
are relatively compact in $L^1$. For any one of these fixed integrable kernels, translations over the common compact support form a compact family in $L^1$. Approximating by a finite net gives a uniform finite-dimensional approximation for convolution against bounded masses.

Each operator $\partial_i\partial_l G*$ is of weak type $(1,1)$ by the Calderón–Zygmund theorem, for instance [Tao, Lecture Notes 4, Corollary 2.9](https://www.math.ucla.edu/~tao/247a.1.06f/notes4.pdf#page=8). Indeed the multiplier is bounded by the Fourier formula for (8). Off zero the kernel and its gradient are bounded by constants times $|w|^{-(m+1)}$ and $|w|^{-(m+2)}$, respectively. Integrate the heat kernel derivative bounds of order $j=2,3$, namely $C s^{-(m+1+j)/2}\exp(-c'|w|^2/s)$, against $e^{-s}ds$.

To avoid identifying an endpoint singular integral with a distribution at $L^1$ input, convolve (8) first with a smooth compactly supported approximate identity. The resulting second-order terms have smooth integrable inputs with $L^1$ norms bounded by the original norms. Apply the weak estimate and a finite union bound to their sum, which equals the mollification of $u_T-v_T$. The latter difference belongs to $L^1$. Passing to the limit in the mollifier for each $T$, with a threshold reduced by a factor of two, yields
$$
 |\{|u_T-v_T|>\delta\}|
 \le C\delta^{-1}\sum_{i,l}\|a_{il,T}\|_1\to0
 \qquad(\delta>0). \tag{9}
$$

On the central unit cylinder the translates of $r$ are therefore precompact in measure. By (6) this gives subsequential strong $L^1$ convergence. The only possible limit is $r_*(y)$ by weak convergence of positions, tested against time-dependent continuous functions and integrated over the unit window. The full sequence thus converges in measure there. Because $r_*$ is smooth and bounded above and below by positive constants, (6) gives uniform integrability of $r\log(r/r_*)$ there. We conclude that
$$
 \lim_{T\to\infty}\int_T^{T+1}H(r(t)\mid r_*)\,dt=0. \tag{10}
$$

## 3. A derivative along the unforced coordinates

There is a short-time derivative estimate in the remaining spatial variables whose constant is independent of the size of the bias force. For $1\le a<b\le a+1$ with $D(a),D(b)<\infty$, we prove
$$
 (b-a)\left\|\frac{\nabla_z f_b+\beta f_b\nabla_z U}{\sqrt{f_b}}\right\|_2
 \le\sqrt{D(a)}+\sqrt{D(b)}
   +(1+\|\nabla^2 U\|_\infty)\int_a^b\sqrt{D(s)}\,ds .
 \tag{11}
$$
Take the Hessian norm to be the supremum operator norm. The numerator on the left is the weighted derivative for the conditional equilibrium. We do not require any initial spatial Fisher information.

Regard the actual $B_s$ as a prescribed finite-window coefficient. Write $L_s$ for the backward kinetic generator
$$
 L_s=v\cdot\nabla_x+(B_s-v)\cdot\nabla_v+\beta^{-1}\Delta_v,
 \qquad \mathcal T=\partial_s-L_s^* .
$$
For $\tau=s-a$ introduce the vector distribution
$$
 Z_s=\tau(\nabla_z f_s+\beta f_s\nabla_z U)
            +\nabla_{v_z}f_s+\beta v_z f_s .
$$
Put $K=\nabla_z\nabla_x U$, with rows indexed by $z$. Direct commutation gives
$$
 \mathcal T Z_s=f_s R_s,\qquad
 R_s=-(W_s)_{v_z}+\tau K W_s, \tag{12}
$$
where $(W_s)_{v_z}$ means the components in the $v_z$ directions. To check this, the commutator of $\mathcal T$ with $\tau\nabla_z+\nabla_{v_z}$ is $\nabla_{v_z}+\tau K\nabla_v$. Its commutator with multiplication by $\beta(\tau\nabla_z U+v_z)$ is multiplication by $\beta(\tau K v-v_z)$ minus $2\nabla_{v_z}$. The bias has no $z$ derivative and no component along $z$. This cancellation would fail for the complementary spatial derivatives. The calculation is linear in $f$, including at zeros.

Here are details ensuring that (12) implies (11) even if the spatial derivatives initially have no integrable bound. On the fixed compact time slab $B_s$ is smooth with bounded spatial derivatives since $r$ is smooth and strictly positive. The SDE with prescribed drift for $L_s$ has a globally Lipschitz drift of at most linear growth. Let $P_{s,b}$ be its backward transition operator acting componentwise. For smooth compactly velocity-supported $\psi$, $P_{s,b}\psi$ and its spatial and velocity derivatives through any fixed order are bounded on this slab. This follows by differentiating the stochastic flow with respect to its starting point, since the noise is additive and the drift derivatives of positive order are bounded. These auxiliary bounds may depend on the slab. The backward equation follows from the Markov property and Itô's formula. Testing the equation for $f$ yields $f_s P_{s,b}=f_b$ as measures, with cutoffs justified below.

Testing (12) backwards gives
$$
 \langle Z_b,\psi\rangle
 =\langle Z_a,P_{a,b}\psi\rangle
  +\int_a^b\int f_s R_s\cdot P_{s,b}\psi\,dx\,dv\,ds. \tag{13}
$$
Indeed first multiply the backwards test by a smooth velocity cutoff $\xi(v/R)$ equal to one near zero. The residual test $[L_s,\xi(v/R)]P_{s,b}\psi$ and its first spatial and velocity derivatives are bounded uniformly in large $R$ on an escaping annulus. The factor $v$ in the drift is paired with a cutoff derivative $O(R^{-1})$. Upon pairing with $Z_s$, transfer its distributional derivatives back to the residual test. The errors are bounded by a slab constant times the integral of $(1+|v|) f_s$ on that annulus, which vanishes by the second-moment bound. The same cutoff without derivatives on $f$ gives the stated propagation of laws. Endpoints are justified by smoothness on compact subsets and the same moment control. The source passes by $\int_a^b\sqrt{D(s)}\,ds<\infty$.

By Jensen, $\|P_{s,b}\psi\|_{L^2(f_s)}\le\|\psi\|_{L^2(f_b)}$. Since $Z_a=f_a(W_a)_{v_z}$, (13) gives
$$
 |\langle Z_b,\psi\rangle|
 \le\left[\sqrt{D(a)}+(1+\|K\|_\infty)\int_a^b\sqrt{D(s)}\,ds\right]
       \|\psi\|_{L^2(f_b)} .
$$
Density and Hilbert-space duality give a score representing $Z_b$ with respect to $f_b$ with that norm bound. Subtract the velocity part at $b$ and use the triangle inequality to obtain (11), with ratios set to zero on zero-density sets. No slab-dependent derivative bound appears in (11).

## 4. Entropy on the fibres and conclusion

For each $y$, the equilibrium conditional measure on $(z,v)$ is proportional to $e^{-\beta U(y,z)}\,dz\,M(v)\,dv$. It satisfies a logarithmic Sobolev inequality with a constant uniform in $y$. To detail the inputs, the standard Gaussian inequality
$$
 \operatorname{Ent}_{\gamma}(h^2)\le 2\int|\nabla h|^2\,d\gamma
$$
follows by integrating the standard Ornstein–Uhlenbeck entropy dissipation for $q=h^2$ from zero to infinity. The gradient relation $\nabla P_s q=e^{-s}P_s\nabla q$ and Cauchy–Schwarz bound its Fisher information by $e^{-2s}\int |\nabla q|^2/q\,d\gamma$. This proves the inequality first for smooth bounded positive inputs by convergence to the mean under the Gaussian kernel, then by truncation and approximation. The product of uniform torus volume in $z$ and Maxwellian in $v$ is a Lipschitz image of a standard Gaussian by applying the normal distribution function modulo one in each torus coordinate and scaling the other coordinates by $\beta^{-1/2}$. Pulling back test functions gives its logarithmic Sobolev inequality. Finally apply bounded perturbation, as in [Lelièvre, Lin and Monmarché, Proposition 10](https://arxiv.org/pdf/2501.17979#page=22). Directly, the representation
$$
 \operatorname{Ent}_\mu(q)
 =\inf_{c>0}\int[q\log(q/c)-q+c]\,d\mu
$$
bounds the entropy after changing density by the upper density-ratio bound, while the gradient integral is controlled by the reciprocal lower bound. Their product is at most $e^{\beta\operatorname{osc} U}$.

The entropy chain rule and this uniform inequality applied on each fibre give
$$
 H(f_b\mid f_*)-H(r(b)\mid r_*)
 \le C\left(D(b)+
 \int\frac{|\nabla_z f_b+\beta f_b\nabla_z U|^2}{f_b}\right). \tag{14}
$$
The $y$-dependent normalization drops out of these derivatives. The inequality also holds with zeros by applying it to the square root of the conditional density ratio, using the square root of that ratio plus a positive regularizing constant inside the radical and passing to the limit. Finite weighted score bounds give the required gradient integrability, and cutoffs at infinity in velocity converge in the weighted Sobolev norm.

For $T\to\infty$ choose $b\in[T+1/2,T+1]$, $a=b-1/2$, so that $D(a)+D(b)+H(r(b)\mid r_*)\to0$. Such choices exist by averaging, (10) and integrability of $D$. Equation (11) makes the remaining term in (14) tend to zero. Thus $\mathcal E(b)\to0$ along these times. Nonnegativity and monotonicity imply $\mathcal E(t)\to0$, proving the proposed assertion for every admissible global solution.

[Check](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with SymPy. It verifies the signs in the elliptic combination, the Schur determinant and the moving differential operator commutator, including a negative control in the biased direction.
