# A fourth-order sufficient tail for Gaussian Anderson localization in dimensions at least five

Use the adjacency convention $H=\Delta+\lambda V$ on $\mathbb Z^d$, with independent standard normal variables. All momentum integrals use Haar probability measure on the $d$-torus. Put
$$
 g(p)=\left(2d-2\sum_{i=1}^d\cos p_i\right)^{-1},\qquad
 a=\int g,\qquad b=\iint g(p)g(q)g(p+q)\,dp\,dq,
 \qquad E_* = 2d+a\lambda^2+b\lambda^4.
$$

**Partial result for PC-2085.** For $d\ge5$ there is $C_d$ such that for sufficiently small fixed $\lambda>0$ the spectrum restricted to
$$
 |E|> E_*+C_d\lambda^6\log^3(1/\lambda)
$$
is almost surely pure point with exponentially decaying eigenfunctions. The fourth-order expression also locates the top eigenvalue of the Dirichlet cube of radius $\lceil\lambda^{-8}\rceil$ to within $C_{d,D}\lambda^6\log^3(1/\lambda)$ with probability at least $1-\lambda^D$ for any fixed $D>0$. These are sufficient tail estimates and a typical finite-cube location. They give no lower bound on a mobility edge. In particular the finite-cube result does not assert a global spectral edge for the unbounded potential.

[Elgart](https://arxiv.org/abs/0804.3347) studies weak-disorder localization near a renormalized edge in three dimensions for a bounded law. The argument here uses the square integrability of the **massless** free Green multiplier and Gaussian Wick contractions. The localization step uses [Aizenman, Schenker, Friedrich and Hundertmark, Theorem 1.1](https://arxiv.org/pdf/math-ph/9910022#page=6). I will give the corrector construction in detail because simply iterating a massless inverse need not preserve square integrability.

## 1. A stationary expansion

Let $K=2d-\Delta$. We construct mean-zero stationary real random fields $F_1,\ldots,F_5$ of finite site variance and Gaussian chaos degree at most their index, satisfying
$$
 K F_j=V F_{j-1}-a F_{j-2}-b F_{j-4},
 \qquad F_0=1,\quad F_j=0\ \text{for }j<0. \tag{1}
$$
Products on the right are sitewise.

Here is the normalization. A symmetric order-$r$ momentum kernel $f$ represents at site $x$ the Wick polynomial with kernel $e^{ix\cdot\sum p_i}f(p_1,\ldots,p_r)$, using Fourier white noise for the real Gaussian field $V$. Equivalently take inverse Fourier coefficients in the $r$ arguments and sum the corresponding Wick monomials in the independent $V_y$ with those coefficients. Wick's rule gives second moment $r!\|f\|_2^2$ for a real field and orthogonality across orders. All kernels used below are real and invariant under simultaneous momentum reversal. Multiplication by $V_x$ acts on these kernels by creation $C$ plus contraction $A$,
$$
 (Cf)(p_1,\ldots,p_{r+1})=\frac{1}{r+1}\sum_i f(p_{\hat i}),\qquad
 (Af)(p_1,\ldots,p_{r-1})=r\int f(p_1,\ldots,p_{r-1},u)\,du .
$$
Here $p_{\hat i}$ omits entry $i$, and contraction on constants is zero. This follows first for finite Wick sums by adjoining one Gaussian or pairing it with one factor, then in $L^2$ by the kernel bounds for $C,A$ at fixed order.

Write $G$ for multiplication by $g(\sum p_i)$ on positive orders, zero on constants. This is the inverse of $K$ on centered kernels in its domain. Though $G$ is unbounded, $B=GC$ is bounded at each order: in each summand of $C$ integrate the square in the omitted variable to obtain the factor $\|g\|_2^2<\infty$ since $d>4$. Directly,
$$
 AB=aI+M,\qquad
 (Mf)(p_1,\ldots,p_r)=\sum_i\int g(P+u) f(p_{\hat i},u)\,du,\qquad P=\sum_{i=1}^r p_i .
$$
$M$ kills constants. Set $h(k)=\int g(u)g(k+u)\,du$, which is bounded by $\|g\|_2^2$.

We use the following kernels, displaying sums of different orders in one expression:
$$
\begin{aligned}
 F_1&=B1=g,\\
 F_2&=BF_1,\qquad F_2(k,p)=g(k+p)(g(k)+g(p))/2,\\
 F_3&=B F_2 + g h,\\
 F_4&=B F_3 + G M F_2,\\
 F_5&=B F_4 + G M F_3 + G(A G M F_2-b F_1).
\end{aligned} \tag{2}
$$
In $F_3$, $gh$ denotes the order-one kernel with pointwise product. To verify (1), observe that $AF_1=a$, $AF_2=aF_1+h$, $AF_3=aF_2+MF_2+b$ because $\int gh=b$, and $AF_4=aF_3+MF_3+AGMF_2$. This also verifies the mean-zero conditions for each equation's right side.

## 2. Infrared estimates

Define
$$
 J(u)=\left(\int g(t)^2g(t+u)^2\,dt\right)^{1/2}.
$$
Then $\int J^2=\|g\|_2^4$, in particular $\int J$, $\int gJ$ and $\int J^2$ are finite. All changes of independent Haar variables below are invertible integer linear changes with determinant of absolute value one.

For $GMF_2$, by symmetry we need only estimate
$$
 g(P)\int g(P+u)g(k+u)(g(k)+g(u))\,du,\qquad P=k+q.
$$
Taking the $L^2$ norm in $(P,k)$ inside the integral by Minkowski bounds it by $\int J(u)(J(u)+\|g\|_2g(u))\,du$.

For $GMF_3$ the order-one part is bounded pointwise by $C g$ by boundedness of $h$ and Cauchy–Schwarz. In the order-three part take arguments $k,p,q$, total $P=k+p+q$, and consider the contraction replacing $q$ by $u$. Up to constant factors and permutation of $k,p$, the two forms to control are
$$
\begin{aligned}
 &g(P)\int g(P+u)g(k+p+u)g(k+p)(g(k)+g(p))\,du,\\
 &g(P)\int g(P+u)g(k+p+u)g(k+u)(g(k)+g(u))\,du.
\end{aligned}
$$
In the first, the integral of the two shifted factors is bounded by $\|g\|_2^2$, leaving a square-integrable product. In the second use $(P,k+p,k)$ as independent variables and Minkowski as before, with one additional factor $\|g\|_2$.

Finally the order-one kernel $AGMF_2$ at $k$ is
$$
 \iint g(k+q)g(k+q+p)
 \left[g(k+p)(g(k)+g(p))+g(q+p)(g(q)+g(p))\right]\,dp\,dq .
$$
The term proportional to $g(k)$ is $g(k)D(k)$, where $D=g*g*g$ is ordinary torus convolution (integrate in $q$ first). The **zero-momentum value** $D(0)$ equals $b$. Moreover
$$
 |D(k)-D(0)|\le C|k|^2
$$
near zero. Indeed $g,\nabla g\in L^{3/2}$ since $|\nabla g|\le C|k|^{-3}$ and $d\ge5$. Each distributional second derivative of $D$ puts one derivative on each of two different factors. Young's inequality for three $L^{3/2}$ factors bounds this derivative in $L^\infty$. Equivalently smooth $g$ by even mollification, use this uniform Hessian bound and evenness at zero, then pass to the uniform convolution limit. Thus the subtraction in (2) leaves a bounded contribution from this term **before** applying $G$.

Each of the other three terms is bounded. For $g(k+p)g(p)$ integrate in $q$ first, obtaining the bounded factor $h(p)$. For $g(q+p)g(q)$ integrate in $p$ first to obtain $h(k)$. For $g(q+p)g(p)$ change to $v=q+p$ and integrate $g(k+q)g(v-q)$ in $q$. In all cases the last two factors integrate to at most $\|g\|_2^2$. The remaining application of $G$ to a bounded order-one kernel is legitimate. This proves square integrability of all of (2). In particular the subtraction of $b$ cannot simply be omitted on the grounds that the order-five right side already has zero mean.

## 3. Positive comparison on a polynomial cube

Let $R=\lceil\lambda^{-8}\rceil$, $\Lambda=[-R,R]^d\cap\mathbb Z^d$, $s=\log(1/\lambda)$ and
$$
 \phi=1+\sum_{j=1}^5\lambda^j F_j.
$$
Use Gaussian hypercontractivity, $\|F_j(x)\|_p\le(p-1)^{j/2}\|F_j(x)\|_2$ for $p\ge2$, valid also by finite-coordinate approximation. Markov's inequality with $p$ of order $(D+8d+2)s$ and a union bound give, with probability at least $1-\lambda^D$,
$$
 |F_j|\le C_{d,D}s^{j/2},\qquad |V|\le C_{d,D}\sqrt{s}
$$
on $\Lambda$ and its nearest neighbors. There $1/2\le\phi\le 2$ for small $\lambda$. Using (1) to cancel the coefficients through order five gives on $\Lambda$
$$
 \left|\frac{H\phi}{\phi}-E_*\right|\le C'_{d,D}\lambda^6s^3. \tag{3}
$$
The order-six residual before division is $\lambda^6(VF_5-aF_4-bF_2)$ and all higher terms satisfy the same bound. Only local pointwise values are used.

For any $f$ supported on $\Lambda$, direct expansion gives
$$
 \langle \phi f,H\phi f\rangle
 =\sum_x |f(x)|^2\phi(x)(H\phi)(x)
 -\sum_{\{x,y\}}\phi(x)\phi(y)|f(x)-f(y)|^2
$$
where the second sum uses unordered nearest-neighbor edges touching $\Lambda$. Thus (3) bounds the top eigenvalue of **every** Dirichlet subrestriction from above. For the lower bound on the full cube take $f=(1-|x|_\infty/R)_+$: the gradient cost divided by $\|\phi f\|_2^2$ is $O_d(R^{-2})$. The same upper estimate applies to $-H$ with a possibly different exceptional event by the parity change and symmetry of the Gaussian law. Polynomially many tests cause no difficulty by increasing $D$.

## 4. Fixed-disorder localization

Use Theorem 1.1 of [Aizenman et al.](https://arxiv.org/pdf/math-ph/9910022#page=6), with exponent $\sigma=1/4$. Their regularity R1 holds with exponent one by the bounded density. Write $\Gamma(\Lambda)$ for outgoing bonds and $\Lambda^+$ for the one-step enlargement. For a spectral parameter $z$ with $|\Re z|> E_*+C_d\lambda^6s^3$, we check their finite-volume criterion
$$
 \frac{C_\sigma}{\lambda^\sigma}|\Gamma(\Lambda^+)|
 \sup_{W\subseteq\Lambda}
 \sum_{(u,u')\in\Gamma(\Lambda)}
 E| (H_W-z)^{-1}_{0u}|^\sigma < 1 .
$$
Absent entries are set to zero. Choose $D=100d+100$, then $C_d$ larger than twice the error constant in (3) for that $D$. On the good event the real spectral gap is at least $\delta=\lambda^6 s^3$ for every $W$. Exponential conjugation by a weight with logarithmic slope $c_d\delta$ changes the hopping in norm by at most $\delta/2$ (bound row and column sums of the change). Thus all displayed entries have modulus at most $2\delta^{-1}e^{-c_d\delta R}$.

For the bad event one can use just the ordinary Wegner bound
$$
 P\{\mathrm{dist}(\Re z,\mathrm{spec}(H_W))\le t\}\le C |W|t/\lambda .
$$
This follows by conditioning off each site, integrating the diagonal spectral projection against the bounded potential density by rank-one averaging, and summing. Integration in $t$ gives $E\|(H_W-z)^{-1}\|^{2\sigma}\le C_\sigma (|\Lambda|/\lambda)^{2\sigma}$. By Cauchy–Schwarz the bad part per entry is bounded by $C\lambda^{D/2}(|\Lambda|/\lambda)^\sigma$. The possibly nonlocal definition of the good event needs no independence from the cube. Both contributions tend to zero even after the criterion's factors and both boundary counts, which together cost at most $O_d(\lambda^{-1/4-16d})$.

This proves uniform exponential fractional-moment decay in the indicated tails. The spectral localization implication of the fractional-moment theorem (same source, introductory consequences of (1.3)) gives the asserted conclusion on a countable cover by bounded intervals. Throughout this step $\lambda$ is fixed after choosing it sufficiently small.

The construction only concerns the localized side. It neither shows continuity below this sufficient tail nor excludes multiple spectral transitions. Dimensions three and four require other infrared estimates. For context the [lecture notes cited by the card](https://arxiv.org/abs/2511.04380) concern quantum diffusion at weak coupling, which addresses a different scale.

## Research record

[PC-2085](https://openrsi.foundation/openrsi-physics/commons/p/PC-002085/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational arithmetic on a finite Fourier group compares the full Wick recursion with the simplified correctors through fifth order, including the residual momentum dependence. This tests algebra only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
