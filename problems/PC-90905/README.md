# PC-90905 · A uniform hierarchy norm bound from two coherent boundary variables

**Result.** Both questions have affirmative answers under the stated finite-dimensional, finite-exponential and nonnegative-spectrum assumptions. The constants need not be uniform over models. In fact for every $\delta>0$ the sum of the norms of **all** blocks of the exact propagator is bounded uniformly for $t\ge\delta$. This holds for every fixed nonzero finite scaling with the specified products, including the balanced one.

The issue raised by [Vadimov, §§5–6](https://arxiv.org/pdf/2604.22568) is a norm issue. The [pseudomode correspondence of Müller and Strunz](https://arxiv.org/pdf/2604.06466) motivates using a physical dilation, but contractivity after an unbounded change of coordinates cannot alone give the result. I keep the original hierarchy, treat its two boundaries as independent sources, and use an auxiliary Gaussian system only to bound the source evolution. This also handles arbitrary initial auxiliary operators.

## 1. The generator with the stated maximal domain

Use the trace norm on the system matrices. Equivalence of finite-dimensional norms transfers the result to other fixed system norms. Write $L_q X=qX$ and $R_q X=Xq$. Set
$$
 A_j=c_j(L_{q_j}-R_{q_j}),\qquad
 B_j=c'_j L_{q_j}+c''_j R_{q_j},\qquad
 h=-i[H,\cdot].
$$
Write the generator as $\mathcal L=D+h+V$ where $D_{nn}=-n\cdot\gamma$ and $V=\sum_j(A_j a_j+B_j a_j^\dagger)$ with the usual square-root shifts on multi-indices. If all baths have no surviving terms, the semigroup is unitary conjugation on a single matrix block. Otherwise put $\eta=\min_j\Re\gamma_j>0$. The domain of $D$ in the question's $\ell^1$ is the space with $\sum_n(1+|n|)\|x_n\|_1<\infty$, using total degree $|n|$. The shift term costs at most $C\sum_n\sqrt{1+|n|}\|x_n\|_1$. The diagonal generates an analytic semigroup because the rates lie in a strict right sector. The relative bound of $h+V$ is zero, so the sum on this domain generates an analytic semigroup $T(t)$ by the sectorial perturbation theorem. Equivalently, on a slightly enlarged right half-sector at large $|z|$, the diagonal resolvent has entries bounded by $C/(|z|+|n|)$ and the Neumann correction has norm $O(|z|^{-1/2})$.

There is no extra maximal-domain extension. If $x,y=\mathcal L x$ both belong to $\ell^1$ componentwise, weight the equations by $r^{|n|}$ with $1/2<r<1$. Taking norms after isolating $D$, the shifts cost at most $2C\sum_n r^{|n|}\sqrt{1+|n|}\|x_n\|_1$. Absorb the part bounded by $(\eta/2)\sum_n r^{|n|}|n|\|x_n\|_1$ on the left, leaving a bound by $C'(\|x\|_1+\|y\|_1)$ independent of $r$. Monotone convergence proves the claim.

For fixed input and output blocks we may expand $T(t)$ in time-ordered insertions of $V$ in the free propagation $e^{s(D+h)}$. One justification is that on bounded time intervals $\|V e^{s(D+h)}\|\le C_t s^{-1/2}$, so repeated integration gives a convergent series with denominator $\Gamma(1+m/2)$ at order $m$. Its Laplace transform for large positive argument is precisely the preceding resolvent expansion.

## 2. A generating function with both ends free

For independent complex vectors $z,u\in\mathbb C^N$ define the system map
$$
 K_t(z,u)=\sum_{n,m\ge0}
 \frac{z^n u^m}{\sqrt{n!m!}} T_{nm}(t).
$$
Factorials and powers are multi-index products. This map is entire at each fixed time by the semigroup bound at that time. The output functional has coefficients $z^n/\sqrt{n!}$ with no conjugation. The input has coefficients $u^m/\sqrt{m!}$.

In the interaction picture of the system Hamiltonian the following identity holds:
$$
 K_t(z,u)=
 \exp\!\left(\sum_j z_j u_j e^{-\gamma_j t}\right)
 e^{th}\mathcal M_t(z,u). \tag{1}
$$
In $\mathcal M$ use increasing physical times acting from right to left. Insert arbitrary single vertices
$$
 S(s)=\sum_j\big[u_j e^{-\gamma_j s} A_j(s)
             + z_j e^{-\gamma_j(t-s)} B_j(s)\big],\qquad
 A_j(s)=e^{-sh}A_j e^{sh}
$$
and analogously for $B_j$. All other vertices are paired. A pair at $r<s$ contributes $A_j(s)$ at the later time, $B_j(r)$ at the earlier time and the scalar $e^{-\gamma_j(s-r)}$, summed over $j$. Intervening system maps stay in chronological order. Integrate over the ordered simplex, summing every choice of single vertices and every pairing of the rest, including crossings.

To verify (1), on a finite word of shifts commute annihilators to the right. In the diagonal interaction picture their factors at $s$ are $e^{-\gamma_j s}$ and those of creators at $r$ are $e^{\gamma_j r}$. An annihilator either contracts with an earlier creator by the commutation relation or evaluates on the input as $u_j$. A remaining creator evaluates on the freely propagated output functional as $z_j e^{-\gamma_j t}$. The untouched overlap is the exponential in (1). The calculation is justified coefficientwise on finite words and then by convergence. For example with $l$ singles and $p$ pairs there are $(l+2p)!/(l!2^p p!)$ placements and matchings. The time simplex cancels the numerator. All factors on compact parameter sets have exponential bounds in the number of vertices, giving absolute convergence for each finite $t$.

## 3. Physicality bounds the paired evolution

With Hermitian $q_b$, write $q_b(s)=e^{iHs}q_b e^{-iHs}$. For $s>r$ the sum over the rates of bath $b$ in a pair has the ordered form
$$
 -(L_{q_b(s)}-R_{q_b(s)})
 \ \cdots\
 (C_b(s-r)L_{q_b(r)}-\overline{C_b(s-r)}R_{q_b(r)}) . \tag{2}
$$
Here the dots preserve every intermediate vertex. This uses just the two products of coefficients in the question. I claim
$$
 \|\mathcal M_t(z,u)\|_{1\to1}
 \le \exp\!\int_0^t \sum_j\big(
 |u_j|e^{-\Re\gamma_j s}\alpha_j+
 |z_j|e^{-\Re\gamma_j(t-s)}\beta_j\big)\,ds, \tag{3}
$$
where $\alpha_j=2|c_j|\|q_j\|_{\rm op}$ and
$\beta_j=(|c'_j|+|c''_j|)\|q_j\|_{\rm op}$.
In particular the bound is independent of the length of the interval at fixed $z,u$.

Here are finite approximation details proving (3) without any assumption on infinite-oscillator similarity maps.

1. On a time mesh $s_i$ form the positive Gram matrix with entries $C_b(s_i-s_h)$ separately for each bath. Positivity follows by Fourier inversion from the nonnegative integrable spectral density (the $1/\omega$ term vanishes). Realize it by vectors in a finite-dimensional one-particle space, using orthogonal spaces for independent baths. The associated Hermitian vacuum fields $\Phi_{b,i}=a(v_{b,i})+a^\dagger(v_{b,i})$ have exactly these ordered vacuum two-point functions, with the convention that the inner product is linear on the right. Vacuum moments are sums over pairings by commuting annihilators through creators.
2. Compress the fields to total occupation at most $M$. On each time interval of length $\Delta_i$ apply conjugation by the unitary generated for that duration by $\sum_b q_b(s_i)\otimes\Phi_{b,i}^{(M)}$, then the map $\exp(\Delta_i S(s_i))$ on the system tensored with the identity on the auxiliary space. Start with $X$ tensored with the vacuum projection and trace out the auxiliary space at the end. Unitary conjugation is isometric and partial trace is contractive even on non-Hermitian inputs by duality. Left and right multiplication have the same operator norm bounds with any ancillary space, so the product is bounded by the mesh version of (3). No positivity of the source maps is required.
3. At each fixed order of the joint expansion the cutoff disappears when $M$ exceeds the number of fields. The untruncated terms satisfy Wick's pairing formula. The passage through the series is uniform in $M$ and mesh size at fixed $t,z,u$. Indeed a vacuum word with $a$ fields has absolute expectation at most $C^a\sqrt{a!}$ even with the cutoff, by applying each successive field on occupations at most the word length reached so far. System factors, bath choices and choices of left and right are exponentially bounded in the order. Thus order $m$ is bounded by $(C_{z,u}t)^m/\sqrt{m!}$, using the factorials of the product exponentials. For fixed order the contribution with two or more vertices on the same mesh interval vanishes as the maximal step goes to zero.
4. In the trace the right multiplications stand in increasing time order before the left multiplications in decreasing time order, reading the vacuum word cyclically starting after the initial projection. For a pair at $r<s$, an earlier left vertex therefore gives $C_b(s-r)$ whether the later one acts on the left or right. An earlier right vertex gives $\overline{C_b(s-r)}$. The factors $-i$ and $+i$ from the two sides of the commutator give exactly (2). Source vertices carry no bath factors. Continuity of all correlations makes the mesh limit precisely the integrals in (1). Taking the norm bound through the two limits proves (3).

## 4. From coherent sources to the full hierarchy

Let $\delta>0$ be arbitrary and choose $e^{-\eta\delta}<r<1$. Equations (1) and (3), with $2|z_j u_j|\le |z_j|^2+|u_j|^2$, imply for $t\ge\delta$
$$
 \|K_t(z,u)\|\le C_\delta
 \exp\!\left(\frac r2\sum_j(|z_j|^2+|u_j|^2)\right),
 \quad
 C_\delta=\exp\!\left[
 \sum_j\frac{\alpha_j^2+\beta_j^2}
 {2(\Re\gamma_j)^2(r-e^{-\eta\delta})}\right].
$$
Apply the polydisc Cauchy bound to each block coefficient, using radii $\sqrt{n_j/r}$ and $\sqrt{m_j/r}$ for positive indices and setting unused variables to zero. We get
$$
 \|T_{nm}(t)\|_{1\to1}\le C_\delta\prod_j b_{n_j} b_{m_j},\qquad
 b_0=1,\quad b_a=\sqrt{a!}(er/a)^{a/2}\quad(a>0).
$$
By Stirling's formula $b_a=O((1+a)^{1/4}r^{a/2})$. This proves absolute block summability, bounded by $C_\delta(\sum b_a)^{2N}$ independently of $t\ge\delta$. Local boundedness of the strongly continuous semigroup covers $0\le t\le\delta$. The Laplace transform now puts the entire open right half-plane in the resolvent. This answers both questions, including the continuous spectrum issue.

There are two further consequences. Finite block approximations make each $T(t)$ compact for $t>0$, so all imaginary-axis modes are semisimple, finite in number and separated from the remaining spectrum. For example apply the compact operator decomposition to $T(1)$, use power boundedness to exclude Jordan blocks on the unit circle, and restrict the commuting continuous semigroup to its finite-dimensional peripheral space. On the complement the integer powers decay exponentially, hence so does the continuous semigroup there. Also, the proof did not equate any two differently scaled spaces by a bounded similarity. Even a fixed exponential weight per tier can be incorporated by changing the coefficients and repeating the estimates. The constants can deteriorate sharply with that weight or with small real decay rates. This does not imply contractivity, convergence to a unique equilibrium or stability of every finite cutoff.

## 5. A quantitative consequence for total-degree cutoffs

The exact bound controls a common finite approximation for long but finite evolution times. Let $R_n$ project onto **total** degree $n$, $P=\sum_{n=0}^m R_n$, and $U_m(t)=\exp(tP\mathcal LP)|_{P\mathcal X_1}$ (hard cutoff). For every fixed $0<\epsilon<1$, put $H_m=\exp((1-\epsilon)m\log m)$ in fixed time units. I obtain
$$
 \sup_{0\le t\le H_m}\|U_m(t)-P T(t)P\|=O(m^{-1}),
 \qquad
 \|R_0(U_m(t)-P T(t)P)R_0\|
 \le t\exp[-m\log m+O(m)]
 \quad(0\le t\le H_m). \tag{4}
$$
The full comparison is on the retained input and output space. The stronger reduced-system estimate uses an initially empty auxiliary hierarchy. Neither statement assumes that the truncated generators are themselves spectrally stable. Constants can depend on every physical parameter and do not give a practical error bar without tracking their sizes.

**Boundary estimates.** Put $\tau=(\log m)/\eta$. Use $b_m=\exp(-m\log m/2+O(m))$ in this section for a common upper bound, unrelated to the single-coordinate weights in §4. From (1)–(3),
$$
 \begin{array}{ll}
 \|T(t)R_m\|,\ \|R_{m+1}T(t)\|\le b_m,&t\ge\tau,\\
 \|R_{m+1}T(t)R_m\|\le b_m^2,&t\ge\tau,\\
 \|R_0 T(t)R_m\|,\ \|R_{m+1}T(t)R_0\|\le b_m,&t\ge0 .
 \end{array} \tag{5}
$$
For the first line use radius **$m$** on every variable on the high-degree side. Its factorial factor is at most $\sqrt{(m+1)!}/m^m$ up to an inessential constant. The cross term costs at most one extra unit of linear growth per opposite variable since $e^{-\eta t}\le1/m$. For an opposite coordinate of degree $k$ use radius $k+1$. The resulting sequence $\sqrt{k!}\exp(C(k+1))/(k+1)^k$ is summable. When both degrees are prescribed use radius $m$ on both sides. The cross term in the exponent is $O(m)$, giving the second line. For a zero-degree boundary set its variables to zero so no separation time is needed. The numbers of indices of fixed total degree grow only polynomially.

For the short interval, weight output level $n$ by $\exp(\eta t n/2)$. The upper derivative of the weighted sum of trace norms costs at each input level at most
$$
 -\eta n/2+C e^{\eta t/2}\sqrt{n+1}\ \le C'(1+e^{\eta t})
$$
times its weighted norm. This follows by differentiating the diagonal exactly and bounding the two neighboring shifts, the system Hamiltonian acting isometrically. Prove it first with an arbitrary larger finite cutoff and then take its limit. In the expansion of §1 the integrable free-shift bounds are cutoff independent and each finite word on finite inputs eventually agrees. Fatou and density give the weighted bound on all inputs. In particular
$$
 \|R_{m+1}T(t)\|\le
 \exp\{-\eta(m+1)t/2+C''(t+e^{\eta t}-1)\}.
$$
The exponent is convex, zero at the left endpoint and at most $-m\log m/3$ at $\tau$ for all sufficiently large $m$. The secant yields $\|R_{m+1}T(t)\|\le e^{-\eta m t/3}$ for $t\le\tau$. The same estimate holds with $R_m$ in place of $R_{m+1}$ for large $m$.

A further gain is available for inputs supported on $P$. Set $Q=I-P$. On higher levels alone, the unweighted column growth bound is $-\eta n+C\sqrt{1+n}\le-\eta m/2$ for large $m$. Again work first with any larger finite cutoff. The high block is initially empty and receives forcing only from $Q\mathcal L R_m T(s)P$, of norm at most $C\sqrt m\, e^{-\eta m s/3}$ up to $\tau$. Integrating against the high-block decay factor $e^{-\eta m(t-s)/2}$ and taking the cutoff limit gives
$
 \|Q T(t)P\|\le C\sqrt m\,t e^{-\eta m t/3}\qquad (0\le t\le\tau).
$
Consequently $\int_0^\tau\|R_{m+1}T(t)P\|\,dt=O(m^{-3/2})$.

**Resolving repeated crossings.** Set $C_m=R_m\mathcal L R_{m+1}$, so $\|C_m\|=O(\sqrt m)$. Regard its target as the boundary space $R_m\mathcal X_1$. Write
$$
 A=P T R_m,\quad B=C_m T P,\quad K=C_m T R_m,\quad Y=U_m R_m .
$$
All are functions of time, with composition in the indicated order. Variation of constants on the retained components of the exact equation gives
$$
 Y=A-Y*K,\qquad U_m-PTP=-Y*B,
$$
where $*$ denotes causal time convolution. On $[0,H_m]$ the integrated norm of $K$ is bounded by
$$
 O(m^{-1})+O(\sqrt m H_m b_m^2)=o(1).
$$
Hence the error is bounded by the scalar convolution series with factors $\|A\|$, zero or more factors $\|K\|$, then $\|B\|$. Only after taking norms do we commute factors. The series is controlled by $\sup(\|A\|*\|B\|)/(1-\int\|K\|)$. For $B$ at times below $\tau$ use its integrated norm $O(m^{-1})$ and boundedness of $A$. For later $B$ with early $A$ use $O(\tau\sqrt m\,b_m)$. For both late use $O(H_m\sqrt m\,b_m^2)$. This proves the first estimate of (4). For the second, replace the outside factors in the series by $R_0 A$ and $B R_0$. Their norms are bounded at all times by $b_m$ and $O(\sqrt m\, b_m)$, respectively. Convolution over an interval of length $t$ gives the second assertion.

The two-boundary argument matters here. Bounding just the tail generated by an initially physical state controls one crossing and misses the suppression on return to the physical block.

**Sharpness for arbitrary retained inputs.** The uniform $O(1/m)$ order cannot in general be reduced. For $n=m e_j$, $s>0$ fixed, the diagonal block satisfies
$$
 m(U_m-PTP)_{nn}(s/m)\longrightarrow
 -\frac{s^2}{2}e^{-\gamma_j s} A_j B_j .
$$
Only even shift words return to the same multi-index. At order two the missing paths first rise then fall in one coordinate. The weight in coordinate $j$ is $m+1$ and every other coordinate contributes weight one. The free diagonal factors on the time simplex tend uniformly, in product, to $e^{-\gamma_j s}$ and the system rotations tend to the identity. The sum of terms of order $l\ge4$ is $O_s(m^{-2})$ by bounding each order including all words by $(Cs/m)^l(m+l)^{l/2}/l!\le m^{-l/2}(Cs)^l(1+l)^{l/2}/l!$. A single real rate $\gamma=1$ with $d=e=1$, $c=i$ and nonscalar Hermitian coupling has $A B=-[q,[q,\cdot]]\ne0$. This is a boundary input obstruction, not a lower bound on the reduced-system error.

## 6. An obstruction at factorial times even with empty auxiliaries

The leading coefficient one of $m\log m$ in the horizon is sharp for the **physical block** as well. Here is a fixed two-level example in which an order-one phase discrepancy develops at times $t_m=\pi e\,m!/4$. This effect requires no instability.

Use $H=0$, $q=\operatorname{diag}(1,0)$ and one bath. On $t\ge0$ set
$$
 D_*(t)=(2e^{-t}-e^{-2t})e^{-4it},\qquad C(t)=-D_*''(t).
$$
Extend by conjugation at negative times. The first derivative of $D_*$ is continuous at zero, so the bath spectrum is
$$
 \omega^2\left(\frac4{1+(\omega-4)^2}-\frac4{4+(\omega-4)^2}\right)\ge0 .
$$
Take the two rates $\gamma_j=j+4i$, $j=1,2$, with $d_j=-\gamma_j^2 p_j$ and $(p_1,p_2)=(2,-1)$. Complete the list by the conjugate rates with zero $d$ and set the conjugate-correlation coefficients as in the question. On the $12$ matrix unit, starting at the vacuum, the additional modes have zero creation coefficient and stay empty. On the two active modes $A_j=c_j$, $B_j=-d_j/c_j$. Equation (1) or direct integration gives the exact vacuum amplitude
$$
 f(t)=\exp(\lambda t-1+D_*(t)),\qquad \lambda=4i .
$$

**A contractive representation of the finite matrices.** In an ordinary two-mode Hilbert Fock space put
$$
 G=\begin{pmatrix}4i&\sqrt2\\-\sqrt2&3+4i\end{pmatrix},\quad
 r=(1,0)^T,\quad W=a-r,\quad M_m=P W^*G W P|_{P}.
$$
The finite generator is similar to $\lambda I-M_m$ by a change of basis preserving each total degree and fixing the vacuum coordinate. Indeed $G$ has eigenvalues $\gamma_j$ and algebraic spectral projections $\Pi_j$ with $r^*\Pi_j r=p_j$. Form the invertible matrix $S$ with columns $\gamma_j\Pi_j r/B_j$. Then $S B=G r$, $r^*G S=A$ (row convention), and $S\operatorname{diag}(\gamma)S^{-1}=G$. Apply the symmetric tensor powers of $S$ on degrees through $m$. This changes the creation vector by $S$ and the annihilation row by $S^{-1}$. Expanding the square gives the assertion since $r^*G r=\lambda$. No bounded infinite similarity is used. In this representation $e^{-tM_m}$ is contractive for real positive time because $\operatorname{Re}G=\operatorname{diag}(0,3)$, where the real part denotes the Hermitian part.

**Small eigenvalue.** Write $|r\rangle$ for the normalized coherent state, $v=P|r\rangle/\|P|r\rangle\|$, $F=I-vv^*$ on the retained space, and $h_m=\|R_m v\|^2=1/(m!\sum_{k=0}^m 1/k!)$. Since $Wv=-r R_m v$, compression gives
$$
 M_m v=\lambda R_m v,\qquad M_m^*v=\bar\lambda R_m v .
$$
For $x=Fx$, orthogonality to $v$ implies orthogonality to the full coherent state. Thus $\|x\|\le\|W x\|$ by the unit gap of the displaced number operator $W^*W$ (unitary displacement sends the vacuum to $|r\rangle$). Also $\sqrt m\|R_m x\|\le\|a x\|\le2\|W x\|$. Since $\operatorname{Re}((1-i)G)\ge3I$, the compression $F(M_m-z)F$ on $F$ is invertible for $|z|\le1$. For
$x=[F(M_m-z)F]^{-1} F M_m v$ on this subspace, taking the rotated real part gives
$$
 (3-\sqrt2)\|Wx\|^2 \le \sqrt2|\langle x,M_m v\rangle|
 \le C\sqrt{h_m/m}\,\|W x\| .
$$
The Schur complement is therefore
$\lambda h_m-z-\langle v,M_m x\rangle=\lambda h_m-z+O(h_m/m)$
uniformly there, by the same top-degree estimate on $x$. Rouché's theorem on a circle of sufficiently large constant times $h_m/m$ about $\lambda h_m$ gives an eigenvalue
$$
 z_m=\frac{4i}{e\,m!}(1+O(1/m)).
$$
Its eigenvector $v-x(z_m)$ tends in Hilbert norm to $|r\rangle$.

**Vacuum amplitude at late time.** Let $\Omega$ denote the vacuum. At fixed $s$, $e^{-sM_m}\Omega$ converges to the displaced free evolution
$\mathcal D(r)\,\Gamma(e^{-sG})\,\mathcal D(r)^*\Omega$,
where $\mathcal D$ is unitary displacement and $\Gamma$ acts by symmetric tensor powers. Indeed the latter trajectory solves the uncompressed equation and consists of scalar multiples of coherent states with bounded parameters on every bounded time interval. In its compression the discarded forcing has norm at most $C\sqrt{m+1}$ times the norm on level $m+1$, since the quadratic part preserves degree. Integration against the contractive finite evolution makes this error tend to zero. As $s\to\infty$ the displayed vector tends to $e^{-1/2}|r\rangle$, since $e^{-sG}\to0$.

Fix a large $s$ first. Replacing $e^{-sM_m}\Omega$ by $e^{-1/2}(v-x(z_m))$ costs an error that tends to zero in the successive limits $m\to\infty$, $s\to\infty$. Contractivity controls that error for the entire remaining time $t_m-s$. The eigenvector acquires the factor $e^{-(t_m-s)z_m}\to-1$. Thus if $f_m$ is the finite vacuum amplitude, then
$$
 e^{-\lambda t_m} f_m(t_m)\to-e^{-1},\qquad
 e^{-\lambda t_m} f(t_m)\to e^{-1},\qquad
 |f_m(t_m)-f(t_m)|\to2/e .
$$
A Hermitian input is available too. An equal superposition of the two levels has off-diagonal entry $1/2$, its conjugate evolves in the conjugate sector, and the populations are constant. The resulting trace norm discrepancy tends to $2/e$. Thus a small phase shift alone can preclude any general extension of (4) to the entire factorial scale.

## Reproduction

Run the [check](check.py) using Python, NumPy and SciPy. It tests the two chronological pair orientations against a physical Gram realization, the two independent boundary factors in a solvable commuting sector, and absolute block tail summability. [Output](check_output.txt). It also checks the sign and ordering of the finite-cutoff boundary convolution with an independent block exponential. No asymptotic time bound is inferred numerically.

The final test compares the two finite realizations in §6 and solves the small eigenvalue equation using the top-degree residual divided by its coherent coefficient. This avoids subtracting two nearly equal frequencies in floating point.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
