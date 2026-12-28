# Strict drive monotonicity of the compact KPZ bond correlation at finite high noise

Partial result for [PC-90786, proposal #5805](https://github.com/OpenRSI-Foundation/physics-commons/issues/5805). Use its dimensionless $\lambda,\Delta$, dropping tildes, and put $a=\lambda/\Delta$, $\epsilon=1/\Delta$. For the stationary measure of the specified square-lattice process let
$$
 Z_L(a,\epsilon)=4\Delta\, C_L(\hat x).
$$

**Theorem.** There are absolute constants $c>0$, $\Delta_0<\infty$ such that at every **fixed finite** $\Delta\ge\Delta_0$ the derivative $\partial_\lambda C_L(\hat x)$ is strictly negative on

- $0<\lambda\le c\Delta^{4/3}$ for every $L\ge3$,
- $0<\lambda\le c\Delta^{3/2}$ for every even $L\ge4$ and for the thermodynamic limit through all integers.

In the second range the thermodynamic correlation crosses $1/(2\Delta)$ precisely once, at
$$
 \lambda_*(\Delta)=\sqrt6-\frac{145}{42\sqrt6}\Delta^{-2}+O(\Delta^{-4}).
 \tag{1}
$$
The same crossing formula holds for $L\ge7$ in the first range with an $O(\Delta^{-3})$ remainder. This is a local response result. It leaves decay at arbitrary drive and noise open.

[Damböck, #6923](https://github.com/OpenRSI-Foundation/physics-commons/issues/6923) proves spatial decay under a growing noise threshold and monotonicity of a limiting response function. I build on the [localization estimates](https://github.com/JD-AI-Research-Labs/physics-commons-pc90786/blob/e3fd8f860b72dacf71ac2efa9eafca785df59bc7/proof.md) and [spectral law](https://github.com/JD-AI-Research-Labs/physics-commons-pc90786/blob/e3fd8f860b72dacf71ac2efa9eafca785df59bc7/entropy.md) there. Value bounds on the response alone do not control its derivative. The steps here are a complex sector estimate at radius proportional to $1+|a|$, cancellation in the inverse-noise variable, and a local Taylor calculation.

## 1. A complex neighborhood uniform in volume

On neutral characters $e_n=\exp(i\sum_j n_j\theta_j)$, $\sum_j n_j=0$, the observable generator divided by $\Delta$ is $-E+aK+\epsilon B$. The constant angular drift drops out. Write $D=\sqrt E$, $E(n)=\sum_j n_j^2$ and $P$ for projection off constants. For each bond $i,j$ and $\sigma=\pm1$, the entries to $m=n+\sigma(e_i-e_j)$ (site unit vectors in this expression) are
$$
 K_{mn}=-i(n_i+n_j)/4,\qquad B_{mn}=-\sigma(n_i-n_j)/2 .
$$
These are (2) of Damböck, consistent with [Sieberer et al., Eq. (4)](https://arxiv.org/pdf/1604.01043). In particular $K$ is skew and does not connect to constants, and $\|D^{-1} K D^{-1}\|\le2$ on the projected space, by its absolute form bound from row and column sums.

Fix a real center $a$. We extend the scaled response to complex variables $z,w$ replacing $a,\epsilon$, on
$$
 |z-a|<(1+|a|)/10,\qquad |w|<c_1/(1+|a|).
 \tag{2}
$$
Here and below positive $c_i$ are absolute and can be decreased. For $R_z=(E-zK)^{-1}$ on the projected space there is a phase $\alpha$, $|\alpha|=1$, such that
$$
 \operatorname{Re}\langle u,\alpha(E-zK)u\rangle\ge \tfrac12\|Du\|_2^2 .
 \tag{3}
$$
For $|a|\ge1$ choose $\alpha z$ real with $\operatorname{Re}\alpha>0$. The disk has radius at most $|a|/5$. For $|a|<1$ take $\alpha=1$, using $|\operatorname{Im}z|\le1/5$. For a fixed finite volume the inverse exists and is analytic on this disk. Indeed the first-order differential term is compact relative to $E$ from $H^2$ to $L^2$, so (3) implies invertibility by the Fredholm alternative. Smooth inputs give smooth solutions by elliptic regularity.

Take $r=\min(L,\lceil10^5(1+|a|)\rceil)$. I record the localized bounds used below to specify how (3) affects the argument. Use exactly the boxes, bond tiles and multipliers $p_A$ of (4) in Damböck's localization proof. Thus a box $U$ has inclusion weight
$h_U(n)=\max_{i:n_i\ne0}(1-d_\infty(i,U)/r)_+$
and $p_A$ multiplies inclusion weights for $U\in A$ and the complementary weights elsewhere. The boxes have interval lengths in $[2r,4r)$ unless the whole axis is one interval. The norms on projected vectors are
$$
 X(f)=\sum_{A\ne\varnothing}\|Dp_A f\|_2,\qquad
 Y(g)=\sum_{A\ne\varnothing}|A|^{-1/2}\|p_A g\|_2.
$$
Equations (5)–(10) of that proof at weight one give
$$
 Y(PBf)\le 1080r X(f),\quad
 \sum_{A\ne\varnothing}|A|^{-1/2}\|[p_A,K]f\|_2\le (1080/r)X(f).
 \tag{4}
$$
In detail, expand outside each tile's at most four varying factors, then sum over the at most sixteen inside choices by Cauchy–Schwarz. For an input label $H$ the output label $A\ne\varnothing$ obeys $|H|\le5|A|$. The tile bounds (6),(8) are $8r$ and $20/r$ times the tile derivative norm. Summation by (5) costs a factor six, giving factors $4\sqrt5\cdot6$ times those bounds, rounded up in (4). All these are absolute norm bounds and apply to complex inputs. Also $|(Bf)_0|\le32r X(f)$ by the dipole count preceding their (12).

Apply (3) to $p_A f$ for $f=R_zg$ and use $\|p_A f\|_2\le2|A|^{-1/2}\|Dp_A f\|_2$ since each charged site reaches at most four boxes. Dividing by the derivative norm where nonzero and summing yields
$$
 X(f)/2\le 2Y(g)+2160|z| X(f)/r .
$$
When $r=L$ there is one box and the commutator vanishes. Otherwise the last coefficient is below $1/4$. Thus $X(R_zg)\le8Y(g)$, $\|PBR_z\|_{Y\to Y}\le8640r$.

Use a source $g$ averaging the four oriented nearest-neighbor characters from each site of an $r$ by $r$ square, dividing by $r^2$. Its stationary expectation is $4 C_L(\hat x)$ and $Y(g)\le C/r$. Indeed its Haar norm is $2/r$, its support enlarged by $r-1$ meets boundedly many boxes, and the $p_A$ on each mode are nonnegative and sum to one. Define
$$
 \mathcal Z_L(z,w)=\left(BR_z\sum_{j\ge0} w^j(PBR_z)^j g\right)_0 .
 \tag{5}
$$
This converges and is bounded by an absolute constant on (2), choosing $c_1$ so that $8640r|w|\le1/2$. At fixed volume the $Y$ norm is equivalent to $L^2$ on the projected space. The resolvent sum solves $(E-zK-wPB)f=g$, and testing with the stationary measure for real $z$ and positive $w$ gives $\mu(g)=w(Bf)_0$. Consequently (5) really extends $Z_L$. By translation invariance each term is unchanged if we replace the average by just the sum of four characters at the origin.

## 2. Cancellation and derivative comparison

The zeroth term of (5) is Damböck's $G_L(z)$, by translation-averaging the source on the entire torus. Equivalently the source becomes $s/L^2$ where $s=B^*1$. With $\mathcal W=D^{-1}KD^{-1}$ and $F=D^{-1}s$, this term is the normalized pairing of $F$ with $(1-z\mathcal W)^{-1}F$. At real $a$,
$$
 G_L(a)=\int_{[0,4]}\frac{d\nu_L(t)}{1+a^2t},\qquad
 \int t\,d\nu_L(t)=1/8 .
$$
Here $\nu_L$ is the spectral measure of $-\mathcal W^2$ at $F$ divided by $L^2$. These formulas are (E3),(E10) of the earlier spectral analysis. In particular
$$
 -G_L'(a)\ge a/[4(1+4a^2)^2]\qquad(a>0).
 \tag{6}
$$

Angle inversion changes the sign of $K$ but preserves $B$, and the four-term source is mapped to its translated reversals, equivalent in (5). Thus $\mathcal Z_L$ is even in $z$. For even $L$, shifting angles by $\pi$ on one sublattice changes the signs of $K,B,g$. The signs from the outer $B$ and $g$ cancel. This proves invariance under $(z,w)\mapsto(-z,-w)$, hence evenness in $w$. Let $p=2$ for even sides, $p=1$ otherwise. The geometric estimate in (5) gives
$$
 |\mathcal Z_L(z,\epsilon)-G_L(z)|\le C[\epsilon(1+|a|)]^p .
$$
Cauchy's estimate on the disk in (2) now gives, for $a>0$ and $\epsilon(1+a)<c_2$,
$$
 |\partial_a(Z_L-G_L)|\le C\epsilon^p
 \begin{cases}
 a,&0<a\le1,\\
 (1+a)^{p-1},&a\ge1 .
 \end{cases}
 \tag{7}
$$
For the first line bound the second derivative along $[0,a]$ and use the zero derivative at zero. Comparing (6),(7), the error is less than half the lower bound if $\Delta$ is large enough and $a\le c_3\Delta^{p/(p+2)}$. This proves the finite-volume signs.

For completeness (5) has a joint thermodynamic limit locally uniformly on the union of disks (2) over real centers. This is a connected open set and the functions are locally uniformly bounded. For a Taylor coefficient at the origin expand each $R_z$ in $z$ and use the four-term source at the origin. Every nonzero move meets a charged site, so each fixed coefficient is eventually identical for all large $L$. Every subsequential holomorphic limit therefore has the same germ at the origin. Normal families and the identity theorem give convergence, also of derivatives. In particular the limit is even in $w$ by the even subsequence, and the strict derivative estimate with $p=2$ passes to the limit because (6) is uniform.

## 3. A crossing in the fixed-drive regime

For bounded real $\lambda$, put $a=\epsilon\lambda$. The Taylor expansion in total degree for the thermodynamic limit gives
$$
 Z_\infty=2+\epsilon^2\left(\frac34-\frac{\lambda^2}{8}\right)
 +\epsilon^4\left(\frac1{24}-\frac{361}{1440}\lambda^2+
                      \frac{1007}{60480}\lambda^4\right)+O(\epsilon^6).
 \tag{8}
$$
Here is a reproducible finite enumeration for the coefficients through degree four. Start with the four unit dipoles at zero. For each of $d$ steps, discard constants, divide by $E(n)$, and transfer one unit along every oriented bond incident on the support with the displayed coefficient for $B$ or $K$. Tag by the count $j$ of $K$ moves. The terminal functional $(BE^{-1}\cdot)_0$ takes half the sum on oriented unit dipoles. This computes $[w^{d-j}z^j]\mathcal Z_L$ from (5). The [script](check.py) factors out $(-i)^j$ and works over rational numbers. The [table](check_output.txt) gives all nonzero entries for $L=7,9$ and smaller-volume comparisons.

All contributing moves, including the source and closing bond, form a connected graph of at most $d+2$ edges. For $d\le4$, $L\ge7$, this lifts uniquely from the origin without winding or identifications, because every closed walk generating a graph cycle uses at most six edges. Conversely a lifted path has diameter at most six and projects without identifications. Thus this enumeration gives the infinite coefficients exactly. Uniform boundedness on (2) controls Taylor remainders, giving $O(\epsilon^5)$ for $L\ge7$ without using evenness. At $\lambda=\sqrt6$ the quartic polynomial in (8) equals $-145/168$. Dividing $Z_\infty-2$ by $\epsilon^2$ gives a simple zero at $\sqrt6$ when $\epsilon=0$, with slope $-\sqrt6/4$. The implicit function theorem gives (1). For the finite sides the same expansion with the weaker remainder and the derivative bound locate the zero to the stated precision. The strict derivative signs imply uniqueness in the indicated ranges.

Run `python -B -I -X utf8 check.py` with Python's standard library. See the [research record](log.md).
