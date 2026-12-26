# PC-8839 | A two-parameter low-frequency law for the random-mass chain

## Result and its limits

Set $k_B=1$, keep $T,b>0$ and $0<\delta<1$ fixed and use the mass distribution in the question. Use the open interval with fixed endpoints (a unit spring to zero at each end). Write $\mu_{N,\beta}$ for the equilibrium spectral measure of the total interior current, averaged over the masses and divided by $NT^2$. Thus its cosine transform is the correspondingly normalized current autocorrelation. Let

$$
K_{N,\beta}(\eta)=\int\frac{\eta}{\eta^2+\omega^2}\,d\mu_{N,\beta}(\omega).
$$

This is the Green–Kubo integral with exponential time cutoff. There is a finite strictly positive constant $c_0=c_0(b,\delta)$ defined below. In the thermodynamic-first sense,

$$
\begin{aligned}
\mu_{N,\beta}([-\eta,\eta])&=o(\eta^2+\beta^2),\\
K_{N,\beta}(\eta)&=c_0\eta+o(\eta+\beta^2/\eta)
\end{aligned}
\qquad
(\eta>0,\ \beta\ge 0,\ \eta+\beta\to0).
$$

Precisely, take the volume limsup of each absolute error divided by the indicated scale, then take the two-parameter limit. No hypothesis on the existence of bulk DC transport is needed. At $\eta$ proportional to $\beta$ the entire leading Abel response comes from outside the corresponding low-frequency window. For $\eta=o(\beta)$ the unresolved spectral area is $o(\beta^2)$, with no specified rate. A sufficiently narrow peak of nonzero height at each fixed $\beta>0$ is consistent with this result. The question of a genuine insulating interval stays open.

## 1. Put the disorder into a harmonic corrector

Let $A$ have diagonal $b+2$ and first off-diagonals $-1$. Write $M=\operatorname{diag}(m_i)$, $X=\operatorname{diag}(1,\ldots,N)$ and

$$
Q=M^{1/2}x,\qquad V=M^{-1/2}p,\qquad D=M^{-1/2} A M^{-1/2}.
$$

The dynamics has $\dot Q=V$, $\dot V=-DQ-\beta h$ with $h_i=Q_i^3/m_i^2$. Denote its generator on observables by $L_\beta=L_0+\beta L_1$. The Gibbs measure has density proportional to $\exp[-(V^TV/2+Q^TDQ/2+\beta\sum_i Q_i^4/(4m_i^2))/T]$. Use the Hilbert norm

$$
\|Y\|_\beta^2=\frac{1}{NT^2}\mathbb E_m\operatorname{Var}_\beta(Y\mid m).
$$

Observables are taken modulo constants at each disorder realization. The flow is complete by energy conservation and is unitary in this space. Polynomials are in the generator domain by their finite moments and the flow equation. Use spectral calculus for $iL_\beta$.

The sum of $-(\dot x_i+\dot x_{i+1})(x_{i+1}-x_i)/2$ equals
$J=V^T[D,X]Q/2$ plus $(x_1\dot x_1-x_N\dot x_N)/2$. The endpoint term has norm $O(N^{-1/2})$, hence is harmless at each fixed $\eta>0$ for both formulas. With real orthonormal eigenvectors $u_a$ of $D$, set

$$
B=X-\sum_a(u_a^T X u_a)u_a u_a^T,\quad
C=(DB+BD)/2,\quad
F=(V^T B V+Q^T C Q)/2,\quad R=V^TB h .
$$

Then
$$
J=L_\beta F+\beta R .
$$
Indeed $C-BD=[D,B]/2=[D,X]/2$. Subtracting the diagonal in the normal modes is essential both for the size of $F$ and for its harmonic time average. The proof uses three properties, established below.

1. The entries of $B$, $C$ and the harmonic propagator have exponentially decreasing disorder moments off the spatial diagonal, uniformly in volume and harmonic time.
2. In infinite volume the harmonic frequencies almost surely have no nontrivial finite integer relation.
3. The low-frequency projections of both $F$ and $R$ for the **interacting** dynamics go to zero in the joint limit.

## 2. Localization for mass disorder

Here is a finite-volume ratio-integral proof of the first input. It follows the Kunz–Souillard strategy, with the mass Jacobian included. All eigenvalues are simple by the second-order recurrence and belong to
$I=[b/(1+\delta),(b+4)/(1-\delta)]$. We claim
$$
\mathbb E S_{xy}\le C_1 e^{-\gamma |x-y|},\qquad
S_{xy}=\sum_a |u_a(x) u_a(y)|\le1 .
$$

Take $x<y$ and fix all masses except $m_x$. For an eigenvalue $E$ write $A\phi=EM\phi$ with $\phi_x=1$. A zero at $x$ contributes nothing. The left and right Dirichlet recursions determine both tails at given $E$, outside a finite set of poles. If an eigenvector with nonzero $\phi_x$ existed at a pole, solvability on the singular half would require its boundary eigenvector entry to vanish, impossible by recurrence. At most one $m_x$ works, given by
$b+2-Em_x=\phi_{x-1}+\phi_{x+1}$, with exterior entries zero.
Put $Z=\sum m_j\phi_j^2$. Differentiation gives $|dE/dm_x|=E/Z$. The product of the two normalized eigenvector entries in absolute value is $\sqrt{m_x m_y}|\phi_y|/Z$.

Thus changing variables in the mass integral bounds the expectation by $(1+\delta)$ times the integral over $I$ of the expectation over other masses of
$$
g_E(\phi_{x-1}+\phi_{x+1})\,|\phi_y|,\qquad
g_E(s)=\frac{\mathbf 1_{\{|s-(b+2-E)|\le E\delta\}}}{2 E\delta}.
$$
This argument counts the eigenvalue branches once. For fixed $E$ a singular half or a zero in the ratio recursion has probability zero, by the continuous masses.

Condition on the left side and on the masses beyond $y$. Put $r_j=\phi_j/\phi_{j-1}$ to the right, so $r_{N+1}=0$, $b+2-Em_j=1/r_j+r_{j+1}$ and $|\phi_y|=\prod_{j=x+1}^y|r_j|$. Integration from $x+1$ to $y$ gives
$(T_E^{y-x}f)(r_{y+1})$ with $f(v)=g_E(\phi_{x-1}+v)$ and
$$
T_E f(u)=\int g_E(u+1/v)\, f(v)\,\frac{dv}{|v|}
=(K_E U f)(u),
\qquad U f(s)=f(-1/s)/|s|,
$$
where $K_E$ is convolution by $g_E$. On $L^2(\mathbb R)$, $U$ is unitary. Convolution strictly decreases the norm of any nonzero vector by the Fourier multiplier of a uniform density. Its operator norm is one. The operator $K_E U K_E$ is compact. Indeed, insert a cutoff on $\epsilon\le|s|\le H$ between $K_E$ on the left and $U$. The truncated left operator is Hilbert–Schmidt. The discarded small interval costs at most $\sqrt{2\epsilon}\|g_E\|_2$ by the same kernel estimate. The large tail costs at most $\sqrt{2/H}\|g_E\|_2$ by inversion and $\|K_E f\|_\infty\le\|g_E\|_2\|f\|_2$. Consequently $\|T_E^2\|<1$ by attainment of a nonzero compact operator norm. This is uniform on $I$ by $L^1$ continuity of $g_E$. A last $L^2$ to pointwise estimate and $\|f\|_2=\|g_E\|_2$ prove the claim.

In particular every harmonic propagator entry from $j$ to $i$ is bounded at all times by a constant times $S_{ij}$ since $I$ avoids zero. Also
$$
|B_{ij}|\le\sum_k |k-i|\sum_a |u_a(i)u_a(j)|u_a(k)^2
\le\sum_k |k-i|\min(S_{ij},S_{ik}).
$$
Using $0\le S\le1$, the geometric-mean bound on the minimum and Hölder gives exponential decay with distance in each finite disorder $L^p$ norm. The same holds for $C$ and $D^{-1}$. Constants can depend on $p,b,\delta,T$.

## 3. Bulk limits and frequency nonresonance

Take a doubly infinite iid sample and intervals tending to infinity on both sides. We detail why normal-mode dephasing also has a local bulk limit. The infinite Jacobi operator has simple point eigenvalues by the constant Wronskian for two square-summable solutions. To obtain completeness, at a fixed site $i$ mark a random eigenpair $(E_a,u_a)$ of a finite interval with probabilities $u_a(i)^2$, extending the vector by zeros. Choose its sign so $u_a(i)\ge0$. These joint laws with the masses are tight in the product topology for the masses and the **strong** $\ell^2$ topology for the vector. Indeed the expected squared tail beyond distance $r$ is bounded by $\sum_{|k-i|>r}\mathbb E S_{ik}$, exponentially small. Finite-dimensional compactness and a sequence of uniform tail cutoffs give tightness. Every limit is supported on normalized infinite-volume eigenpairs by the local equation. Conditional on the masses, the law of $E$ is the site spectral measure, since all its moments are $(D^k)_{ii}$ by testing against continuous cylinder functions of the masses, and $I$ is compact. Applying this at all sites gives pure point spectrum in the sense of a complete eigenbasis.

For a fixed finite collection of marks, sampled independently conditional on the masses, the same moment argument with products gives conditional independence of their limiting energies. Their eigenprojections are determined by the energies and masses. This proves joint local convergence of the dephased coefficients. More explicitly, for fixed $i,j,k$,
$\sum_a u_a(i)u_a(j)u_a(k)^2$ is the conditional mean of $u_a(i)u_a(j)$ for a mark at $k$. Products are handled by independent marks and the sum over $k$ in $B$ has exponentially small tails in every finite $L^p$ by Section 2. For the infinite system $\mathbb E S_{ij}$ obeys the same decay by marking at $i$ and taking the nonnegative ratio $|u_a(j)/u_a(i)|$ with value zero at a zero denominator (lower semicontinuity). In particular every eigenvector decays exponentially about any site of nonzero amplitude, almost surely. The defining sums for the infinite $B$ exist entrywise using the same formula with $X_{ii}=i$ on $\mathbb Z$. In matrix elements between eigenvectors it has exactly zero diagonal. All interchanges here follow from exponential eigenvector decay and the bound for the sum with $|k-i|$ above, which grows at most polynomially in $i,j$ almost surely by Markov's inequality and summability.

**Nonresonance lemma.** Almost surely the square roots of any finite set of distinct point eigenvalues have no nonzero integer relation. Two steps address the possible absence of isolated eigenvalues.

First, for a sample with algebraically independent masses over $\mathbb Q(b)$, the sequences $\phi_a(j)^2$ for distinct positive eigenvalues are linearly independent. Here $\phi_a=M^{-1/2}u_a$. The independence of the masses holds almost surely by countability and absolute continuity. If $\sum_a c_a\phi_a(j)^2=0$ for all $j$, adjoin the finitely many $E_a,c_a,\phi_a(0),\phi_a(1)$ to $\mathbb Q(b)$. Only finitely many positive-index masses can be algebraic over this enlarged field and the preceding positive-index masses as one adds them in order. In detail let $k=\mathbb Q(b)$ and $F$ be the enlarged field. If $r_n$ of the first $n$ masses are exceptions, then
$$
 n\le\operatorname{trdeg}_k F(m_1,\ldots,m_n)
 \le\operatorname{trdeg}_k F+n-r_n .
$$
Thus the number of exceptions cannot exceed the finite transcendence degree of $F$ over $k$. Beyond all exceptions choose $j$ and regard $\phi_a(j+k)$ as a polynomial in $m_j,\ldots,m_{j+k-1}$ via
$\phi_a(s+1)=(b+2-E_a m_s)\phi_a(s)-\phi_a(s-1)$.
The coefficient of $\prod_{s=j}^{j+k-1}m_s^2$ in the relation at $j+k$ gives
$\sum_a c_a E_a^{2k}\phi_a(j)^2=0$ for every $k\ge1$. Vandermonde inversion and the same argument at $j+1$ force all $c_a=0$.

Second, fix a proposed relation $\sum_a n_a\sqrt{E_a}=0$. At any such tuple satisfying the preceding independence, some site $j$ has $\sum_a n_a\sqrt{E_a}\phi_a(j)^2\ne0$. Freeze all other masses. For another tuple with primed data, subtraction of the two generalized eigenvalue equations gives
$$
\frac{\sqrt{E'_a}-\sqrt{E_a}}{m'_j-m_j}
=-\frac{E'_a\,\phi_a(j)\phi'_a(j)}
{(\sqrt{E'_a}+\sqrt{E_a})\langle\phi_a,M\phi'_a\rangle}
$$
when the masses differ and the denominator is nonzero. For any two tuples sufficiently close to the first in the product of mass, energy and strong vector coordinates, the weighted sum of the right sides stays nonzero by continuity. Thus resonant tuples in this neighborhood have only one possible $m_j$. A countable base gives at most countably many such masses on each section. The events are measurable in the completed product law (projections of Borel eigenpair conditions in separable Polish spaces are universally measurable). Fubini and the countable union over $j$ and integer lists prove the lemma.

## 4. Control the interacting spectral projection

Here are the uniform polynomial estimates used in the argument. For fixed masses and $0\le\beta\le1$, the Gibbs negative log density has Hessian bounded below by
$\lambda I$, $\lambda=\min(1,\inf I)/T$. Thus
$\operatorname{Var}(Y)\le\lambda^{-1}\langle|\nabla Y|^2\rangle$.
For completeness the auxiliary gradient diffusion with generator $\Delta-\nabla(-\log\rho)\cdot\nabla$ for density $\rho$ contracts synchronous trajectories by $e^{-\lambda t}$ by convexity, so its semigroup satisfies
$|\nabla P_tY|^2\le e^{-2\lambda t}P_t|\nabla Y|^2$. Integrate the derivative of $\langle(P_t Y)^2\rangle$ using stationarity and integration by parts. The variance at infinity vanishes first for bounded Lipschitz functions by synchronous contraction, and cutoff approximation extends the bound to polynomials. The diffusion is nonexplosive by the inward drift at large radius. Applying the inequality to coordinate powers recursively gives uniform fixed-order moments (start with zero mean by inversion and use $\operatorname{Var}(z^k)=\langle z^{2k}\rangle-\langle z^k\rangle^2$).

For a polynomial sum of bounded degree, let $a_i$ be the sum of the absolute coefficients of monomials involving either variable at $i$, counting multiplicity. Then
$$
\|Y\|_\beta^2\le \frac{\mathrm{const}}{N}\sum_i\mathbb E a_i^2 .
$$
This follows by the preceding gradient bound and Hölder. The coefficients may depend on masses. The estimate also applies after $L_1=-\sum_i h_i\partial_{V_i}$, since every replacement preserves its site and increases degree by two.

Let $\Phi_t$ be the harmonic flow and $A_sY=s^{-1}\int_0^s Y\circ\Phi_t\,dt$. For $Y=F,R$ the polynomials $Y\circ\Phi_t$ have bounded norms by this test, uniformly in $t,N,\beta$, as do their $L_1$ images. To see the spatial summability explicitly, each coefficient is a sum over two sites $j,k$ with a central factor $B_{jk}$ or $C_{jk}$, bounded additional mass factors and one propagator per leg from $j$ or $k$ to an external variable. The $L^p$ norm in disorder of the time supremum of each product is bounded by a constant times an exponential in minus the sum of the edge lengths, by Section 2 and Hölder. With one leg fixed at $i$, the connected tree is summable over all other labels and the tail outside radius $r$ is $O(e^{-c r})$ even after summation. This applies to absolute coefficients before combining like terms.

We claim
$$
\lim_{s\to\infty}\limsup_{N\to\infty}\ \sup_{0\le\beta\le1}\|A_sY\|_\beta=0 .
$$
In the coefficient test **combine** terms for the same monomial before taking absolute values. For fixed $s$, the volume average of $\mathbb E a_i^2$ tends to the corresponding infinite-chain value rooted at zero. Indeed truncate to a fixed spatial radius by the tree estimate. The local convergence from Section 3 applies jointly with the bounded-time propagators by uniform polynomial approximation of the matrix functions on $I$. Uniform higher moments give convergence of second moments. Every sequence of sites receding from both endpoints has this limit and the boundary fraction vanishes.

Now take $s\to\infty$ in the infinite system. Each propagator entry is an absolutely convergent sum of oscillations with frequencies $\pm\sqrt{E_a}$, with sum of absolute amplitudes bounded by a constant times $S_{ij}$. Thus the tree estimate permits harmonic averaging term by term at each fixed external monomial. In $F$ the only constant oscillations involve the same mode twice, whose coefficients in $B,C$ vanish. In $R$ the nonresonance lemma implies that the only constant products have equal numbers of the two signs for each participating mode. Equivalently the average over times is the independent oscillator-phase average for these products. It vanishes since $R$ is odd under velocity reversal, which preserves this phase average. These cancellations on the full sum, followed by dominated convergence using the summable tree bounds, prove the claim.

Set $Z_s=-\int_0^s(1-t/s)Y\circ\Phi_t\,dt$. Then
$Y=A_sY+L_\beta Z_s-\beta L_1 Z_s$, and $\|Z_s\|_\beta+\|L_1 Z_s\|_\beta\le C_2s$.
For $P_z=\mathbf 1_{[-z,z]}(iL_\beta)$,
$$
\|P_zY\|_\beta\le\|A_sY\|_\beta+C_2s(z+\beta).
$$
Take the volume limsup, send $z+\beta$ to zero with $s$ fixed, then send $s$ to infinity. This proves property 3 without an assumption on nonlinear mixing. Applying it to $J=L_\beta F+\beta R$ proves the low-frequency area assertion.

## 5. Abel asymptotic

Define
$$
c_0=\lim_{N\to\infty}\frac1{2N}\mathbb E\operatorname{tr}
\left[B^2+(D^{-1}C)^2\right].
$$
This is the limit of $\|F\|_0^2$ by Gaussian integration. Existence and finiteness follow by the bulk convergence and exponential moment bounds above, truncating matrix products about a fixed diagonal site. Positivity follows from
$2\|D\|_{\rm op}\|B\|_{\rm HS}\ge\|[D,X]\|_{\rm HS}\ge\sqrt{2(N-1)}/(1+\delta)$, and the second trace is nonnegative by similarity to a symmetric square.

Uniformly in $N$, $\|F\|_\beta^2=\|F\|_0^2+O(\beta)$. The velocity part has unchanged independent law. For $U=Q^TCQ/2$, integration by parts at fixed disorder gives
$$
\operatorname{Var}_\beta U
=\frac T2\langle Q^T C D^{-1}C Q\rangle_\beta
-\frac{\beta}{2}\operatorname{Cov}_\beta(U,h^TD^{-1}C Q).
$$
The covariance is $O(N)$ after disorder averaging by the polynomial test and Cauchy–Schwarz. In the first term replace $\langle Q Q^T\rangle_\beta$ by $T D^{-1}-\beta D^{-1}\langle h Q^T\rangle_\beta$, again by parts. The correction to the trace is $O(\beta N)$ in mean by uniform moments and summable matrix entries.

Finally set $H_\eta=\eta(\eta^2+(iL_\beta)^2)^{-1/2}$. For $Y=F,R$ we have $\|H_\eta Y\|_\beta=o(1)$ by splitting the spectrum at $z=\sqrt{\eta}$ and using property 3. Then
$$
\|H_\eta L_\beta F\|_\beta^2
=\eta^2(\|F\|_\beta^2-\|H_\eta F\|_\beta^2),\qquad
\|\beta H_\eta R\|_\beta=\beta\,o(1).
$$
Expanding the square and using $2\eta\beta\le\eta^2+\beta^2$ gives the asserted law since $K=\|H_\eta J\|_\beta^2/\eta$ up to the vanishing boundary correction. The small remainder is qualitative. It gives no uniform estimate as $\eta\downarrow0$ with $\beta$ held fixed.

## Literature and checks

- [Dhar and Lebowitz](https://arxiv.org/pdf/0708.4171) specify the mass-disordered pinned model. [Kumar et al.](https://arxiv.org/abs/1911.03753) report numerical evidence for very slow conduction.
- [Bernardin and Huveneers, Theorem 1 and Section 4](https://arxiv.org/pdf/1111.6383) develop a harmonic current primitive with random pinning and study small noise and anharmonicity. [De Roeck, Huveneers and Prośniak](https://arxiv.org/pdf/2308.11243) obtain much longer localization time scales for a disordered Klein–Gordon model. The result here targets the mass ensemble, the leading Abel coefficient and the distinction between Abel response and spectral area.
- [Damanik and Gorodetski](https://arxiv.org/pdf/1510.07349) describe the Kunz–Souillard approach. The fixed-energy mass change of variables and the operator bound needed here are given in Section 2.

Run `python -I check.py` with NumPy. The script checks the nonlinear current decomposition at random phase points, the harmonic coefficient by an independent oscillatory sum, and the vanishing resonant monomial coefficients for a five-site sample. See [output](check_output.txt) and [work log](log.md). The limits use the proof, independently of this numerical check.
