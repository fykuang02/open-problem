# PC-10568 · Exponential metric cost on the easy-plane circle

**Partial result for [PC-10568](https://openrsi.foundation/openrsi-physics/commons/p/PC-010568/).** On the easy-plane circle, outside a countable exceptional set, any positive metric implementing self-adjointness of the symmetrized trigonometric chain has condition number at least $\exp((2\log 2-o(1))N)$ in the zero magnetization sector. No such metric keeps all local longitudinal spins self-adjoint. The real-deformation variance calculation below only diagnoses the choice of energy scale. I withdraw the previous transport inference.

## 1. Gauge, normalization and limits

Use [Klabbers and Lamers, Eqs. (4), (16)–(17)](https://arxiv.org/pdf/2306.13066) at $\kappa=0$, after removal of the dynamical parameter, in the [symmetric off-diagonal exchange gauge, Eqs. (1.20)–(1.32)](https://arxiv.org/pdf/2004.13210). Specifically the local exchange vanishes on parallel spins, and on $(\uparrow\downarrow,\downarrow\uparrow)$ it is
$$
 e=\begin{pmatrix}q^{-1}&-1\\-1&q\end{pmatrix}.
$$
In (16) of the first source the off-diagonals are $-q,-q^{-1}$. The diagonal similarity with weights $q^{\sum j n_j}$, where $n_j$ indicates a down spin, converts that exchange by $D^{-1} E D=e$. This conversion is unitary on the circle. For positive or negative real $q$ the Hermitian gauge above specifies the Hilbert norm used throughout. The transport matrix is $\check R(u)=1-(u-1)e/(qu-q^{-1})$. In this gauge it is unitary for real $q$ and $|u|=1$, since its two eigenvalues are one and $(q-q^{-1}u)/(qu-q^{-1})$ and $e$ is Hermitian. Thus the transported exchanges for real $q$ are Hermitian.

Write $[n]=(q^n-q^{-n})/(q-q^{-1})$. Use the physical potential
$$
 V_N(d)=\frac{(2\pi/N)^2}{(q-q^{-1})^2+4\sin^2(\pi d/N)}
$$
multiplying the mean of the two transported exchanges. This is precisely the sine product in the first source with $q=e^{i\pi\eta/N}$. Thus our Hamiltonian $H_N$ equals $(2\pi/N)^2 N/[N]$ times $H^{\rm full}$ of the second source. This prefactor is important. Holding $\eta$ fixed would take $q\to1$, unlike the fixed-anisotropy regime analyzed here. Multiplication by an additional factor of $N$ would define a different time scale.

## 2. Dependence of the variance on energy normalization

Use the normalized trace $\tau_N=2^{-N}\operatorname{Tr}$ and its associated Schatten norms. The spectrum with multiplicities from Eqs. (1.32), (1.37)–(1.39), and the motif counting description around (1.57) of the second source gives the law of $H_N$ under $\tau_N$ as
$$
 \sum_{j=1}^{N-1} w_j X_j,\qquad
 w_j=\frac{2\pi^2}{N}\frac{[j][N-j]}{[N]},\qquad
 X_j=b_j(1-b_{j+1}),
$$
where the $b_j$ are independent fair bits. Indeed the motif records the occurrences of the consecutive bits $10$ in a word. Pin those pairs, then every remaining interval is a nondecreasing word with length plus one choices, giving the required product of multiplicities. This argument uses the multiplicities of the common chiral eigenspaces before any accidental energy coincidences. The moment identities for real $q$ extend from generic values by continuity wherever the entries have no poles.

Take $\gamma=|\ln|q||>0$, $C=\pi^2/\sinh\gamma$. Up to the common sign of $q$,
$$
 |w_j|=\frac{C}{N}
 \frac{(1-e^{-2\gamma j})(1-e^{-2\gamma(N-j)})}{1-e^{-2\gamma N}}.
$$
In particular $|w_j|\le C/N$ and the deviations from $C/N$ in absolute weights sum to $O_\gamma(1/N)$. Neighboring $X$'s exclude each other and more distant ones are independent, so
$$
 \operatorname{Var}_{\tau_N}(H_N)
 =\frac{3\sum_j w_j^2-2\sum_{j=1}^{N-2} w_j w_{j+1}}{16}
 =\frac{C^2}{16N}+O_\gamma(N^{-2}).
$$
At fixed real $q$ each potential is $O(N^{-2})$, and the transported exchanges are uniformly bounded. The triangle inequality gives $\|H_N\|=O(1)$. Thus the chosen normalization suppresses the energy fluctuations. With the extensive rescaling $\widehat H_N=NH_N$ the variance is $C^2N/16+O_\gamma(1)$. The elementary tracial estimate for a bounded observable $A$,
$$
 \|A(t)-A\|_2\le 2|t|\,\|A\|_\infty\sqrt{\mathrm{Var}_{\tau_N}(\widehat H_N)},
$$
follows by integrating the commutator after subtracting the trace. At a fixed nonzero time it is of order $\sqrt N$ as a bound and gives no useful suppression. The sign or existence of a diffusion coefficient cannot be inferred from this argument. The metric estimate below is unchanged by a nonzero real scalar rescaling.

## 3. Metric cost on the easy-plane circle

Let $q=e^{i\theta}$ with $\theta/\pi$ irrational. All finite transport factors are regular. In the sector of $m$ down spins write $v(X)=q^{\sum_{j\in X}j}$ for $|X|=m$. Every $e_j$ kills $v$ and is transpose symmetric. Thus all the $\check R$ factors preserve $v$ on the right and $v^T$ on the left. Consequently $H_Nv=0$ and $v^T H_N=0$.

The kernel is one-dimensional in this sector apart from a countable set of $q$ over all $N,m$. To see it take a maximal nonvanishing minor of size $\binom Nm-1$ at $q=1$ where the positive weighted sum of pair antisymmetrizers has exactly the totally symmetric kernel. Matrix entries are rational functions of $q$ with algebraic coefficients times an overall constant, so that minor can vanish at only finitely many regular values for fixed $N,m$. For $m=1$ the motif dispersion also directly excludes any other zero for irrational $\theta/\pi$ when the stated motif decomposition applies.

The bilinear overlap $v^T v$ is the coefficient of $x^m$ in
$$
 \prod_{j=1}^N(1+xq^{2j}).
$$
It is nonzero by the finite Gaussian binomial identity since $q^2$ has infinite order. Thus zero is algebraically simple and the spectral projection has norm
$$
 P_0=\frac{v v^T}{v^T v},\qquad
 \|P_0\|=\frac{\binom Nm}{|v^T v|}.
$$
For *every* fixed irrational $\theta/\pi$ the coefficients in the product are bounded above in modulus by $\exp(o(N))$, uniformly in $m$. Indeed by the coefficient integral bound it suffices to bound the maximum of the product on $|x|=1$. Truncate $\log|1+e^{iy}|$ from below at $-R$. This continuous periodic majorant has uniform convergence of its orbit averages to its integral under rotation by $2\theta$, as seen first on trigonometric polynomials by geometric summation and then by uniform approximation. As $R\to\infty$ the normalized integral decreases to zero by the log-sine integral. Taking the limits in that order proves the upper bound. No lower bound on small divisors is used.

If $H_N^\dagger G=G H_N$ for positive $G$, then $G^{1/2} P_0 G^{-1/2}$ is orthogonal, so $\|G\|\|G^{-1}\|\ge\|P_0\|^2$. Restriction to any invariant spin sector by compression preserves the metric identity and cannot increase the condition number. With $m/N\to p\in(0,1)$ Stirling's formula gives a lower bound
$$
 \log\operatorname{cond}(G)\ge 2N[-p\log p-(1-p)\log(1-p)]-o(N).
$$
A metric making every $Z_j$ self-adjoint would be diagonal. Yet $Gv$ must be proportional to $\bar v$ in a simple sector, requiring the ratios of two diagonal weights for an adjacent down-spin move to equal $q^{\pm2}$, impossible for positive diagonal entries. In particular preserving total spin alone is a materially weaker requirement.

If such a positive metric exists, the Cesàro average of $e^{-itH_N}$ in the sector is $P_0$, hence the supremum over all times of its canonical operator norm is at least $\|P_0\|$. This does not give a time to reach the bound. The obstruction excludes uniformly equivalent metrics and joint observability of the original site spins, without ruling out singular infinite-volume changes of representation or appropriately dressed observables.

## What remains

The elliptic chain at nonzero $\kappa$, roots of unity, a fixed $\eta$ scaling near isotropy and slower rescaled dynamics require separate analysis. The conclusions do not concern ordinary two-body long-range XXZ dynamics as studied for comparison in [the transport reference](https://arxiv.org/abs/2602.15933). Run `python -B -I -X utf8 check.py` with NumPy. [The code](check.py) directly builds both chiral strings at small sizes and tests the spectrum and left and right eigenvectors, then checks the asymptotic variance coefficient and projection growth by separate scalar computations. [Results](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
