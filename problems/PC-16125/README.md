# PC-16125 · The second term in a two-point spin covariance for the infinite-repulsion Hubbard chain

**Partial answer.** For ordered spins whose bias varies smoothly with particle rank, I compute the two coefficients of the equal-time, spatially separated connected covariance at time $\tau L$. The $L^{-2}$ coefficient involves both the common part of two fluctuating particle counts and corrections from the requirement that the two observed sites be occupied. I also give the separate $L^{-2}$ contribution of a prepared correlation between fluid cells. The calculation is microscopic and concerns this preparation and Hamiltonian. The charge motion reduces to free fermions, but the physical spin observable has a fluctuating spatial coordinate.

## Model and state

Use the projected hopping Hamiltonian
$$
 H=-\mathcal P\sum_{j,\sigma=\pm}(c^\dagger_{j+1,\sigma}c_{j,\sigma}+\mathrm{h.c.})\mathcal P
$$
on the line, excluding double occupancy. Observe $S_j=n_{j,+}-n_{j,-}$, twice the conventional spin. Its sum is conserved. Take distinct sites $i=L X<j=L Y$ with $X,Y$ fixed, along sizes making them integers. Alternatively evaluate all coefficients at the actual site coordinates divided by $L$. Rounding without changing the coefficients can affect the second term.

Initially occupy sites independently with probabilities $F(j/L)$, $F$ smooth, compactly supported and $0\le F\le 1-\eta$ for some $\eta>0$. Count particles from the left starting at one. Assign independently to rank $r$ a sign of mean
$$
 f(r/L)+L^{-1/2}\xi\,h(r/L)
$$
conditional on a single fair random sign $\xi$, independent of the charges. Use real bounded smooth profiles with bounded derivatives and $\sup|f|<1$, at large enough $L$. The choice $h=0$ is allowed. This defines a diagonal quantum state. The entropy is of order $L$ for nonzero $F$. In a fixed initial cell near $L X$ the rank divided by $L$ converges in probability to $\int_{-\infty}^X F$ by independence, also after fixing any bounded number of occupations. Thus the local limit is an independent site state with those local charge and sign parameters. The corresponding homogeneous state is stationary because its weights depend only on the two conserved populations. The finite-$L$ state can have correlations between cells, including those caused by rank assignment itself.

## Formula

All integrals below use the **advected** filling
$$
 n(Z,k)=F(Z-2\tau\sin k),\qquad
 M_b(Z)=\int_{-\pi}^{\pi} n(Z,k)^b\,\frac{dk}{2\pi},\qquad p=M_1 .
$$
Assume $p(X),p(Y)>0$. Write
$$
 m=\int_{-\infty}^Z p,\quad V=\int_{-\infty}^Z(p-M_2),\quad
 W=\int_{-\infty}^Z(p-3M_2+2M_3),
$$
$$
 a=1-\frac{M_2}{2p},\qquad d=1-\frac{M_2}{p},\qquad
 g=\frac{M_3}p-\frac{M_2}{2p}-\frac{M_2^2}{2p^2}.
$$
From now on unmarked entries are at $X$, barred entries at $Y$, $z=\bar a+d$. The notation $f_b=f^{(b)}(m)$ and $\bar f_b=f^{(b)}(\bar m)$ includes the value at $b=0$, and likewise for $h$.

Then at fixed $\tau\ge0$,
$$
 \frac{\operatorname{Cov}(S_i,S_j)}{p\bar p}
 =\frac{C_1+E_1}{L}+\frac{C_2+E_2}{L^2}+o(L^{-2}),
$$
where the intrinsic terms are
$$
\begin{aligned}
 C_1={}& V f_1\bar f_1+d f_0\bar f_1,\\
 C_2={}& g f_1\bar f_1+(Va+W/2) f_2\bar f_1
       +(Vz+W/2) f_1\bar f_2\\
 &+\frac{V^2}2(f_2\bar f_2+f_3\bar f_1)
       +\frac{V\bar V}2 f_1\bar f_3\\
 &+d\bar f_1(a f_1+V f_2/2)
       +f_0\left[(\bar a d+d^2/2+g)\bar f_2+\bar V d\bar f_3/2\right].
\end{aligned}
$$
The prepared common mode adds
$$
 E_1=h_0\bar h_0,\quad
 E_2=a h_1\bar h_0+z h_0\bar h_1+
 \tfrac12 V h_2\bar h_0+\tfrac12\bar V h_0\bar h_2+V h_1\bar h_1.
$$
In particular separately broadening the two transported profiles with the correct marginal fluctuations misses the last term $V h_1\bar h_1$. The variance $V$ is integrated over the shared part of the counts. In initial coordinates it integrates $F(u)(1-F(u))$ over $u+2\tau\sin k\le X$, with normalized momentum measure. Thus the contributing initial cells vary with time. The term is present even for $f=0$ with a locally unpolarized spin sector. The formulas describe the entire correction at diffusive order for these states, including static and finite-cell effects. There is no assertion that all of it comes from a local diffusion matrix.

## Derivation from the Hamiltonian

**Ordered representation.** In ordered position coordinates a hop cannot change the spin sequence. The allowed matrix elements within a fixed sequence are exactly those of spinless free hopping. Thus one can first sample the final occupation process $\nu$ and then assign spins by the initial ordered rule at its occupied sites. The rule is independent of the initial positions conditional on particle number, and that number is preserved. This is the no-passing representation used, for example, by [Rękas et al.](https://arxiv.org/pdf/2603.19743) and [Moca et al.](https://arxiv.org/pdf/2609.04814). The latter study transfer counting statistics. Here the calculation needs two differently conditioned equal-time prefix counts.

Let $U$ be one-particle hopping evolution for time $\tau L$ and $K=U\operatorname{diag}(F(j/L))U^\dagger$. For every set $B$ of sites the occupation probability is $\det K_{B,B}$. Indeed initially occupied orbitals evolve to a Slater determinant. Summing the squared minors over occupied orbitals and taking the independent initial average gives this determinant by Cauchy–Binet. Conditioning on all sites of $B$ occupied gives, besides those deterministic sites, the process with kernel
$$
 K^B=K-K_{\cdot B}K_{BB}^{-1}K_{B\cdot}
$$
by the Schur complement. Write $\mathbb E_B$ for this conditioning, $R_i=\sum_{m'\le i}\nu_{m'}$ for inclusive rank, and $R_j$ analogously. Then up to errors smaller than every inverse power, division of the covariance by $K_{ii}K_{jj}$ gives
$$
\begin{aligned}
 &\operatorname{Cov}_{ij}(f(R_i/L),f(R_j/L))\\
 &+\mathbb E_i f(R_i/L)\,(\mathbb E_{ij}-\mathbb E_j)f(R_j/L)
 +L^{-1}\mathbb E_{ij}[h(R_i/L)h(R_j/L)] .
\end{aligned} \tag{1}
$$
The two errors here are the direct charge correlation $-|K_{ij}|^2$ and the effect of conditioning at $j$ on the marginal at $i$. The kernel estimates below justify both.

**Smooth hopping estimate.** For $b=1,2,3$, $K^b$ uses the initial profile $F^b$. With $r,s$ denoting lattice sites, $Z=(r+s)/(2L)$, its entry is
$$
 \int_{-\pi}^{\pi}e^{ik(r-s)} M^{\rm loc}_b(Z,k)\,\frac{dk}{2\pi}
 +O_N(L^{-2}(1+|r-s|)^{-N}),
 \qquad M^{\rm loc}_b=n^b .
$$
The error, as well as the leading bound without $L^{-2}$, can also be multiplied by $(1+|Z|)^{-N}$. To see this, Fourier invert $F^b(r/L)$ with dual variable $\lambda$. Evolution of the multiplier $e^{i\lambda r/L}$ shifts momentum by $\lambda/L$. At midpoint momentum $k$ this yields the factor
$$
 e^{i\lambda Z}\exp[-4i\tau L\sin k\,\sin(\lambda/(2L))].
$$
Replacing the inner $4 L\sin(\lambda/(2L))$ by $2\lambda$ incurs $O(L^{-2})$ with polynomial costs in $\lambda$ for every fixed number of $k,\lambda$ derivatives by Taylor expansion. Integrate by parts against the rapidly decaying Fourier transform. In particular $K_{ii}=p+O(L^{-2})$ and conditioning at $j$ changes the restricted left kernel through $i$ by a rank-one term with superpolynomially small trace norm. This changes the prefix law by a superpolynomially small amount. Indeed the prefix count is distributed as independent Bernoulli variables summed over the eigenvalues of the compressed kernel, by the expansion $\mathbb E t^{R_i}=\det(I+(t-1)K_{\le i,\le i})$. The update is negative semidefinite so the decrease of the sum of those eigenvalues bounds the coupling error by ordering them individually. Include any already fixed sites deterministically.

**Count cumulants and endpoint terms.** Write $P$ for the indicator projection through $i$, $Q$ for that through $j$. Unconditionally the left mean is $Lm+p/2+O(L^{-1})$ by the diagonal estimate and the trapezoidal rule. Furthermore
$$
 \operatorname{Cov}(R_i,R_j)
 =\operatorname{tr}P(K-K^2)+\operatorname{tr}PK(1-Q)K
 =LV+(p-M_2)/2+O(L^{-1}).
$$
The second trace is negligible by separation. Single variances are $LV+O(1)$ and $L\bar V+O(1)$, since crossing a single boundary costs a bounded sum of squared kernel entries.

Conditioning at $i$ subtracts $B_i=K_{\cdot i}K_{i\cdot}/K_{ii}$ and adds one deterministic particle. For a full sum the change of the mean is $d+O(L^{-2})$ by $(K^2)_{ii}/K_{ii}$. For a prefix ending at $i$, half of the off-center entries contribute to leading order, since in the local approximation $n(X,k)$ is real and its Fourier coefficients have even modulus. Thus $\operatorname{tr}P B_i=(M_2+p^2)/(2p)+O(L^{-1})$. The mean conditioned at $i$ is $Lm+a+O(L^{-1})$. Similarly the mean through $j$ conditioned at $j$ is $L\bar m+\bar a+O(L^{-1})$. When also conditioning at $i$ this last mean increases by $d+O(L^{-2})$.

For the covariance, the local change in $K-K^2$ is
$$
 -B_i+K B_i+B_i K-B_i^2 .
$$
Its full trace is $2g+O(L^{-2})$, using $(K^3)_{ii}$, and its $ii$ entry is $-p+M_2+O(L^{-2})$. The diagonal of the leading local change is even about $i$ since the real part of the product of the Fourier coefficients of $n$ and $n^2$ with one conjugated is even. Freezing the midpoint to $X$ in the local sums costs $O(L^{-1})$ by the rapidly decaying distance bound, also valid for derivatives of the symbol. This gives
$$
 \operatorname{Cov}_{ij}(R_i,R_j)=LV+g+O(L^{-1}),\qquad
 (\operatorname{Var}_{ij}-\operatorname{Var}_j)(R_j)=2g+O(L^{-2}).
$$
For the latter identity only the full trace change contributes, since the cut at $j$ is far from $i$. The updates for two occupied sites decouple to all algebraic orders by separation, using the inverse of their two-by-two kernel.

Every third mixed cumulant with both prefixes present is $LW+O(1)$ for the conditioned counts. To verify, expand
$$
 \log\det[I+(e^{uP+vQ}-1)K^B]
$$
at zero and add the linear term from deterministic sites. This identity follows from expansion into principal minors. Up to $O(1)$ one can commute the projections through the kernels in each fixed trace. The trace norm of the commutator is bounded by the absolute sum of the entries crossing the cut, uniformly bounded by spatial decay, and the conditioned update has bounded trace norm. Thus the local third cumulant is the trace through the common prefix of $K-3K^2+2K^3$ to that accuracy. All fixed-order cumulants are $O(L)$ since $K$ has trace $O(L)$ and norm at most one, and changing finitely many conditioning sites affects any fixed cumulant by $O(1)$.

**Expansion.** For the first term of (1), center the two scaled ranks at their conditional means. The linear-linear product contributes the conditional covariance times the two first derivatives. Expanding those derivatives around $m,\bar m$ gives the $Va,Vz$ terms. Linear-quadratic products supply $W/2$. At order four, only pairings survive at order $L^{-2}$ since the fourth cumulant is $O(L)$ before rescaling. The quadratic-quadratic covariance has two cross pairings, and the linear-cubic products have three. These give exactly the first two lines of $C_2$.

In the second term of (1), the left mean of the profile is $f_0+(a f_1+V f_2/2)/L+O(L^{-2})$. On the right the change of its mean is
$$
 \frac{d\bar f_1}L+
 \frac{(\bar a d+d^2/2+g)\bar f_2+\bar V d\bar f_3/2}{L^2}+o(L^{-2}).
$$
Here $g$ is half the variance change and the cubic term comes from shifting the center in the variance contribution. Higher centered terms at this order cancel between the two right marginals by the cumulant bounds. In the last term of (1) Taylor expansion through the paired second moments gives $E_1,E_2$. All fourth-order Taylor remainders are $o(L^{-2})$ in expectation since the centered sixth moments are $O(L^3)$ before rescaling. Replacing $K_{ii}K_{jj}$ by $p\bar p$ now costs only $O(L^{-3})$ in the covariance. This proves the result.

## Comparison with microscopic evolution

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [code](check.py) uses a smooth compact bump on $(-2,2)$, $\tau=0.55$, $X=-1/4$, $Y=3/8$, $f(r)=0.55\cos(3.1r+0.16)$ and $h(r)=0.25\sin(3.1r+0.16)$. One calculation uses momentum and position quadrature. The other uses Bessel hopping amplitudes, finite-rank projections and determinants for the full rank characteristic functions, with no hydrodynamic coefficients in those determinants. The propagator has entries $i^{r-s}J_{r-s}(2\tau L)$ by Fourier inversion, and the phases drop out. The left cutoff extends 75 sites beyond the fastest ray from the initial support. This comparison is numerical.

Including $p\bar p$, the predicted intrinsic coefficients are $-0.055489492,-0.340258444$. Removing the leading term from the microscopic covariance and scaling by $L^2$ gives $-0.32477599$ at $L=192$ and $-0.33985991$ under linear extrapolation from 128 and 192 in $1/L$. For the added mode the predicted second coefficient is $0.001443842$, with extrapolation $0.00147756$. See [output](check_output.txt). The proof does not rely on the extrapolation.

The [GHD review](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/322160147/PhysRevX.15.010501.pdf) and [Doyon, discussion of Eqs. (111)–(115)](https://arxiv.org/pdf/2506.05279) motivate tracking long-range correlations beyond mean transport. [Gamayun et al.](https://arxiv.org/pdf/2301.13840) study thermal spin transport in the strong-coupling limit. The result here concerns equal-time inhomogeneous profiles given in particle order. It does not treat a generic position-local product bias, finite repulsion or the Lieb–Liniger gas.
