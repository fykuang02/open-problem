# Quadratic TM attenuation near Brewster matching in an exactly stealthy stack

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2941](https://openrsi.foundation/openrsi-physics/commons/p/PC-002941/). Related threads include [#10039](https://github.com/OpenRSI-Foundation/physics-commons/issues/10039), [#12309](https://github.com/OpenRSI-Foundation/physics-commons/issues/12309).

A positive **quadratic angular** attenuation law holds for TM waves in an exactly stealthy random stack at fixed dielectric contrast, on lengths up to a logarithmic multiple of the inverse square detuning. The coefficient is bounded away from zero at each fixed admissible frequency. The effective phase advance through the stack differs from the phase sampled by displacing an inclusion. Accounting for this mismatch is essential.

I use the [pair process of #10039, §§1.1–1.3](https://github.com/Schuture/physics-commons-solutions/blob/35a7ab1718561bdecfa39cde64914d08a9c0a191/swarm/PC-002941/proofs/01-process.md), and adapt its [short direction expansion, §4.2](https://github.com/Schuture/physics-commons-solutions/blob/35a7ab1718561bdecfa39cde64914d08a9c0a191/swarm/PC-002941/proofs/04-leading.md). I give the finite-length estimates here, including the control needed when directions depend on both past and future labels. The Brewster anomaly itself is classical, see e.g. [work on randomly stratified media](https://doi.org/10.1088/2053-1591/ab1aa9). The below-gap coefficient here is for a specific correlated law. Neither the fourth-order formula discussed in #12309 nor random-phase assumptions are used.

## Statement

The host and layers have relative permittivities 1 and 2, permeability one. Take $0<b\le a\le.01$. The layer thickness is $b$ and each cell has two layers centered at
$$
 j+1/2+c_j\pm A_j.
$$
Use iid $A_j$ uniform on $[a,2a]$ and the exact convolution fixed point (1.2) of the cited process. Translate the infinite material by an independent uniform shift of one cell. I take as inputs its stealth gap $0<|k|<1$, $|c_j|\le a/2$, and the sensitivity estimate
$$
 |\Delta c_j|\le\sum_l H(j-l)|\Delta A_l|,\qquad
 H\ge0,\qquad \sum H\le.32
$$
with finite moments of every order, also for periodized labels using folded kernels. Those statements are external inputs, including exact cancellation at nonzero harmonics inside the gap for periodic labels.

For vacuum wave number $k_0>0$ and angle $\vartheta$ in the host put
$$
 \alpha=\sin^2\vartheta,\quad q=k_0\sqrt{1-\alpha},\quad
 Q=k_0\sqrt{2-\alpha},\quad \eta=\log[Q/(2q)].
$$
The Brewster point is $\alpha_*=2/3$, with $\eta=0$ and nonzero derivative $d\eta/d\alpha$. Denote evaluation there by a star. Set
$$
 t=2q_*,\quad d=b/2,\quad \omega=t(1+4d),\quad \delta=Q_* b,
 \qquad 0<\omega<1 .
$$
This last restriction is on the **fixed** frequency. Use $N$ complete cells between matched host leads, translated with the same origin. Write $T_N$ for the complex amplitude transmission and $\epsilon=|\eta|$. For any fixed $C>0$, uniformly along integers
$$
 \epsilon^{-2}\le N\le C\epsilon^{-2}\log(1/\epsilon),
$$
I obtain
$$
 \frac{\mathbb E[-\log|T_N|]}{N\eta^2}\ \longrightarrow\
 \Gamma=2\sin^2\delta\,\mathcal S_Z(\omega)
 \ \ge\ 2\sin^2\delta\,(.88t^2d)^2\,a^2/12>0,
 \qquad Z_j=e^{-itc_j}\cos(t(A_j+d)).
$$
Here $\mathcal S_X(v)=\sum_{\ell\in\mathbb Z} e^{iv\ell}\mathbb E[(X_{-\ell}-\mathbb E X)\overline{(X_0-\mathbb E X)}]$. These series converge absolutely by the sensitivity bound and truncation to disjoint label sets. When also $N\epsilon^2\to\infty$, the random normalized log loss itself tends to $\Gamma$ in $L^2$.

At exact matching $|T_N|=1$ for every $N$. This is a joint limit. The argument only gives an **upper** asymptotic bound for the infinite-length Lyapunov exponent at small fixed nonzero detuning, as explained at the end.

## The TM coefficient

In permittivity $e$ the magnetic field component $u$ satisfies
$$
 -(u'/e)'=k_0^2(1-\alpha/e)u.
$$
Use traveling coordinates $(u\pm u'/(ieq))/2$, continuous across interfaces. Host propagation through length $x$ is $D_{qx}=\operatorname{diag}(e^{iqx},e^{-iqx})$. Solving the constant-coefficient layer equation gives
$$
 \begin{pmatrix}
 \cos(Qb)+i\cosh(\eta)\sin(Qb)&i\sinh(\eta)\sin(Qb)\\
 -i\sinh(\eta)\sin(Qb)&\cos(Qb)-i\cosh(\eta)\sin(Qb)
 \end{pmatrix}.
$$
Thus the cell matrix $M_j$ belongs to $\mathrm{SU}(1,1)$ and is
$$
 D_\theta\left[I+\eta
 \begin{pmatrix}0&B_j\\\overline B_j&0\end{pmatrix}
 +O(\eta^2)\right],\qquad
 \theta=q(1-2b)+2bQ,\quad B_j=2i e^{-i\theta_*}\sin\delta\, Z_j .
$$
Indeed, after removing the diagonal rotation the upper entry from a layer is $i\sin\delta$ times the phase $e^{-2i\psi}$, where $\psi$ is the accumulated matched phase to its center. The two phases are $\theta_*/2+q_*c_j\pm q_*(A_j+d)$ and $2\theta_*=\omega$. All Taylor remainders after division by the indicated power have uniform bounds and uniform rapid locality in the labels, by smoothness on compact parameter ranges. For any such transfer product $P$, $-\log |T|=\log |P_{22}|$ by solving the two scattering boundary conditions.

## Strict positivity despite exact stealth

Let $F_v=e^{-ivc}\cos(vA)$ with the site index suppressed. The periodic cancellation in the cited construction implies $\mathcal S_{F_\omega}(\omega)=0$. To see this, take periodic iid labels on rings of size $n$ and nonzero harmonics $v_n\to\omega$ in the gap. The sum of $e^{-iv_n j}F_{v_n,j}$ vanishes exactly. Its expected squared modulus divided by $n$ is the circular covariance sum, with no contribution from the constant mean. Each fixed lag converges to its infinite counterpart by local truncation. Absolute covariances decay faster than any power of circular distance uniformly by the folded sensitivity bound. Dominated convergence gives the assertion.

The frequency in $Z$ is $t$, not $\omega$. Consider
$$
 D(s)=e^{-itc}\cos(t(A+s))-\frac{F_{t(1+4s)}}{1+4s},
 \qquad 0\le s\le d.
$$
At $s=0$ this is zero. At $s=d$ its spectral density at $\omega$ equals that of $Z$ by the preceding zero and Cauchy–Schwarz on normalized Fourier sums. Treat $c,A$ as separate arguments. With $v=t(1+4s)$,
$$
 t^{-2}\partial_s\partial_A D
 =-e^{-itc}\cos(t(A+s))+4e^{-ivc}(A\cos(vA)-ic\sin(vA)).
$$
Its distance from $-1$ is bounded by $.005+.025^2/2+4(.02+.005\cdot.02)<.09$. Also $|\partial_s\partial_c D|/t^2\le.025+4(.005+.02^2)<.05$, by differentiating $\partial_cD=-it[e^{-itc}\cos(t(A+s))-F_v]$. Integration shows that $D_j(d)+t^2d A_j$ has coordinate Lipschitz constants at input $A_l$ bounded by
$$
 t^2d\,[.09\,\mathbf1_{j=l}+.05H(j-l)] .
$$
For independent labels, projection onto $A_l-\mathbb EA_l$ has coefficient bounded by the corresponding Lipschitz constant. This follows by resampling that label and using half the product of differences for covariance. Consequently the Fourier series of the projection coefficients of $D_j(d)$ has modulus at least $(1-.09-.05\cdot.32)t^2d>.88t^2d$. The residual is orthogonal to all translates of the labels, so the power of the projection is a lower bound for the power of $D(d)$, by taking normalized squared Fourier sums. This proves the claimed positive bound.

## Short-memory reduction on long samples

Here are details ensuring that an angular perturbation computed in one cell still controls samples with diverging total log loss. Truncate $c_j$ by replacing labels outside radius $R=\lfloor L/10\rfloor$ about $j$ by their common mean, with $L=\lceil\epsilon^{-1/8}\rceil$. Every per-cell error is $O_M(\epsilon^M)$ for any fixed $M$. Throughout, truncated refers to the **exact** transfer matrix for this truncated displacement, so unimodularity is preserved. Bounded smooth coefficients still have covariance bounds $O_m((1+|\ell|)^{-m})$ uniform in $L$, by further truncation to disjoint sets at distance $|\ell|/3$.

Conjugate the truncated matrices by the same $C_\eta=\exp(\eta X)$ using $C_\eta^{-1}M_j C_\eta$. Choose $X$ off-diagonal with upper entry $-\mathbb E B^{\rm tr}/(1-e^{-2i\theta_*})$ and conjugate lower entry. The first-order upper coefficient becomes $\beta_j=B^{\rm tr}_j-\mathbb E B^{\rm tr}$. Thus the new matrices are
$$
 U_j=D_\theta[I+\eta V_j+\eta^2 W_j],
 \qquad V_j=\begin{pmatrix}0&\beta_j\\\bar\beta_j&0\end{pmatrix},
$$
with uniformly bounded rapidly local coefficients and range $R$. The conjugation changes the full log transmission loss by $O(\epsilon)$ uniformly in length since $\|P\|\le2|P_{22}|$ for these products and $C_\eta=I+O(\epsilon)$.

Write $P_j=U_{j-1}\cdots U_0$. We first show $\mathbb E\|P_j\|_F^2\le2\exp(C_1j\epsilon^2)$ for the Frobenius norm. The conditional dependence in this estimate matters. The increment of the squared norm is
$$
 2\eta\,\operatorname{tr}(P_j^* V_j P_j)+O(\epsilon^2\|P_j\|_F^2).
$$
Put $h=\min(j,L)$. Expand $P_j$ across the last $h$ steps as a rotation times $I$ plus the sum of $\eta V_{j-l}$ conjugated by deterministic rotations, with remainder $O(\epsilon^2 L^2)$ inside the rotated product, all multiplying $P_{j-h}$. This follows by the binomial norm bound since $\epsilon L=o(1)$. In the trace term the zeroth part averages to zero by centering and separation from $P_{j-h}$, or because $P_0=I$. First-order coefficients involve $V_j$ paired with $V_{j-l}$. For $l>L/2$ the former is independent of the latter and the earlier product. For $l\le L/2$ the pair is independent of $P_{j-h}$ when $h=L$, or that product is deterministic. The sum of absolute pair expectations entrywise, allowing deterministic phases, is bounded by the summable covariance estimates. The expected trace is therefore bounded in modulus by
$C_2(\epsilon+\epsilon^2 L^2)\mathbb E\|P_{j-h}\|_F^2$.
The shorter product has norm at most $\exp(O(\epsilon L))\|P_j\|_F$ by bounded inverse factors. Iterating gives the moment bound.

For the stated logarithmic time range the moment bound is polynomial in $\epsilon^{-1}$. By a union bound there is a fixed $D_0$ so that $\max_{j\le N}\|P_j\|\le\epsilon^{-D_0}$ except on an event of probability $O(\epsilon^8)$. On the good event compare the exact products in the same conjugation via $P_j^{-1}P_j^{\rm exact}$. Their relative increments are $I+P_{j+1}^{-1}(U_j^{\rm exact}-U_j)P_j$, hence $I+O_M(\epsilon^{M-2D_0})$ since the inverse norm equals the norm. Take $M>2D_0+7$. The terminal relative matrix is $I+o(1)$, giving $o(1)$ log-loss error. On the exceptional event both log losses are bounded by $O(N\epsilon)$ by the one-step norm bound. Thus after normalization by $N\epsilon^2$ the replacement error vanishes in $L^2$.

## Direction average and fluctuations

Start at the second basis vector and write the direction as $(w_j,1)$ after division by the second coordinate. The disk is invariant, so $|w_j|\le1$. With $r=e^{2i\theta}$ and $\zeta_j=(W_j)_{12}$, expansion of the Möbius action and the log modulus of its denominator gives
$$
\begin{aligned}
 w_{j+1}&=r[w_j+\eta(\beta_j-\bar\beta_j w_j^2)]+O(\epsilon^2),\\
 G_j&=\eta\Re(\bar\beta_j w_j)+
 \eta^2[|\beta_j|^2/2+\Re(\bar\zeta_j w_j-\bar\beta_j^2w_j^2/2)]+O(\epsilon^3).
\end{aligned}
$$
Here $\sum G_j=\log|(P_N)_{22}|$ and the real part of $(W_j)_{11}$ is $|\beta_j|^2/2+O(\epsilon)$ by unimodularity and the conjugate-entry form. Since $r,r^2$ stay separated from one, the pathwise averages of $w_j,w_j^2$ over any segment of length $n$ are $O(\epsilon+1/n)$ by telescoping the first line.

Omit the first $L$ steps at cost $O(\epsilon L)$ in total loss. For $j\ge L$ expand
$$
 w_j=r^L w_{j-L}+\eta\sum_{l=1}^L r^l
 [\beta_{j-l}-\bar\beta_{j-l}r^{2(L-l)}w_{j-L}^2]
 +O(\epsilon^2L^2).
$$
In the quadratic terms of $G_j$ use only the first, rotated, term of this expansion. The resulting error after normalization is $O(\epsilon L^2)=o(1)$.

For clarity, the following variance estimates justify the averaging.

* The leading term $\bar\beta_j w_{j-L}$ has zero mean. Its sum has second moment $O(N)$. For separation greater than $L/2$ the later centered coefficient is independent of all other factors. At smaller separations the coefficient pair is independent of both delayed directions, so summable covariance suffices.
* Every quadratic term is a bounded local coefficient or a pair of coefficients at $j,j-l$, times a deterministic phase and $w_{j-L}^m$ with $m=0,1,2$. For $l\le L/2$ subtract the expectation of the coefficient product, keeping the direction factor. The centered term has conditional mean zero given labels through $j-L+R$ by independence. This holds also for single-site terms. For $l>L/2$ the pair always contains the centered $\bar\beta_j$, independent of the other coefficient and the delayed direction jointly with those earlier labels. Its conditional mean vanishes as well. Therefore for each such sum the second moment is $O(NL)$ by vanishing cross terms past separation $L$. After summing at most $O(L)$ such normalized averages, the total $L^2$ error is $O(L^{3/2}/\sqrt N)=o(1)$.
* The deterministic coefficient expectations multiplying nonzero powers of the delayed direction contribute $O(L(\epsilon+1/N))$ by the pathwise averages. The remaining quadratic mean is
$$
 \tfrac12\mathbb E|\beta_0|^2+
 \Re\sum_{l=1}^L r^l\mathbb E[\bar\beta_0\beta_{-l}].
$$

As $\epsilon\to0$ this tends to $\mathcal S_B(\omega)/2=\Gamma$ by the uniform covariance tail. The first variance estimate contributes zero in expectation and $O(1/(\epsilon\sqrt N))$ in normalized root mean square. This proves both limits.

Finally subadditivity bounds the true infinite-length Lyapunov exponent by $\mathbb E\log\|P_N^{\rm physical}\|/N$. Its difference from the finite mean log transmission bound is at most $\log 2/N$. Choosing $N\epsilon^2$ diverging within the allowed range gives $\limsup_{\eta\to0}\gamma(\eta)/\eta^2\le\Gamma$. A matching infinite-length lower bound would require control at longer times. This result treats one stratified TM model, with no claim about bulk isotropic media or ensemble-mean phase coherence.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later, standard library only. See the [script](check.py), [saved output](check_output.txt) and [research summary](log.md).
