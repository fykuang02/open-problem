# A stealthy dimer stack with a through-sample cavity resonance

For [PC-7829](https://openrsi.foundation/openrsi-physics/commons/p/PC-007829/) I construct a finite stack in an index-one exterior with a continuous transmission band and a different, exactly transparent frequency. Every dimer has a field antinode at that frequency. The centers can be taken from an infinite nonperiodic random point process with a genuine spectral gap. I distinguish this statement from the spectrum of a windowed sample. The low-band bound below concerns a specified finite length only.

The [layered-media study of Klatt, Steinhardt and Torquato](https://arxiv.org/abs/2507.22377) uses periodic samples and discusses discrete dimer resonances separately from low-frequency transparency. The construction here controls the two features in a **single** sample.

## Center positions

Use a coordinate $u$ in units of four physical lengths. For a baseline realization let
$$
 F(u)=\frac{0.72}{16}\sum_{j=1}^{16} b_j\cos(2\pi j u/64),
$$
where the signs in order are
$$
 (+,-,-,+,-,+,-,-,+,+,+,-,+,-,-,+).
$$
Take the unique root $u_i$ of $\cos\pi u=F(u)$ in each interval $(i,i+1)$. Equivalently write $u_i=i+1/2+\delta_i$. Then $\sin(\pi\delta_i)+(-1)^i F(u_i)=0$. Roots lie in $|\delta_i|<0.27$. The derivative of the latter left side there is greater than $1.4$ since $|F'|\le0.72(17\pi/64)$. Place a dimer centered at $y_i=4u_i$ for $0\le i<64$ in a sample of length 256. The computed center spacings including wrap-around range from about 3.34 to 4.75. Even the crude displacement bound gives spacing greater than 1.84.

In the baseline periodic convention all first 15 positive reciprocal modes vanish **exactly**. Set $z=\exp(2\pi\mathrm i u/64)$ and multiply the root equation by $2z^{32}$. The resulting monic polynomial has degree 64, with coefficients of degrees 63 through 49 zero. Its 64 distinct roots are the center phases. Newton's identities give the assertion. Identical decoration multiplies each coefficient by the same frequency-dependent form factor.

## An infinite disordered parent with a spectral gap

For a nonperiodic parent replace $F$ by
$$
 F_\xi(u)=F(u)+10^{-6}\sum_{l\in\mathbb Z}\xi_l
       \operatorname{sinc}^2(\pi(u/4-l)),
 \qquad \operatorname{sinc}(z)=\sin(z)/z ,
$$
using independent continuous uniform labels in $[-1,1]$. Randomize the origin uniformly over 64 units of $u$ after construction to obtain a stationary process. Translation by 64 preserves the law before randomizing. A sample below is cut at aligned cell boundaries, shifted along with the origin.

Here is a proof of the gap without relying on a finite Fourier grid. The series converges normally on compact subsets. For $z=x+\mathrm i y$ its sum of absolute kernel values equals $\sinh(\pi y/2)/(\pi y/2)$. Indeed the cardinal sinc functions are Fourier coefficients of $s\mapsto\exp(2\pi\mathrm i s z/4)$ on $[-1/2,1/2]$ and Parseval gives the stated integral. Thus
$|F_\xi(z)|\le0.720001\cosh(\pi y/2)$,
and the perturbation derivative on the real line is at most $10^{-6}\cosh(\pi/2)$ by Cauchy's estimate. The same root argument applies and every center moves by less than $3\cdot10^{-6}$ in physical units. The geometry has independent randomness even conditional on all but two labels. For example any two distinct root positions impose two independent linear constraints on the labels when fixed. Their sinc-squared rows are independent, since away from the sampling lattice they are multiples of $((u/4-l)^{-2})_l$ and two such rows at distinct positions cannot be proportional. Conditioning on all other labels and using the two root derivatives gives an absolutely continuous pair law by local inversion, covering by countably many possible nonzero minors. Any period must shift the ordered sequence by a fixed number of indices, and bounded displacement forces that translation in $u$ to equal this integer. Such an equality of a pair difference has probability zero.

Put $D(z)=\cos\pi z-F_\xi(z)$. On vertical lines with integer real part and on sufficiently high horizontal lines the perturbing term is strictly smaller than $|\cos\pi z|$. Rouché's theorem in each such strip rectangle proves there are no additional complex zeros. For $y\to\pm\infty$ uniformly in $x$,
$$
 \frac{D'(z)}{D(z)}=\mp\mathrm i\pi+O(e^{-\pi |y|/2}),
$$
by the growth bound and the same bound for the derivative. For any Schwartz test $\phi$ with smooth angular Fourier support compactly inside $(-\pi/2,\pi/2)$, integrate $\phi D'/D$ around these rectangles, first sending the integer sides to infinity. On the sides $D'/D$ stays bounded and $\phi$ decays. On the horizontal sides the integrated error tends to zero as their heights grow, since Fourier inversion and integration by parts give a bound $C(1+|y|)^2 e^{a|y|}/(1+x^2)$ with $a<\pi/2$. Each integral of $\phi$ alone along a line oriented to the right equals its real-line integral. The residue formula gives
$$
 \sum_{i\in\mathbb Z}\phi(u_i)=\int_{\mathbb R}\phi(u)\,du .
$$
Thus after subtraction of its mean the infinite comb has no Fourier component in this open interval, realization by realization. Its stationary spectral measure there vanishes as well, since each filtered fluctuation has zero variance. In physical units the gap extends to angular wave number $\pi/8$. Decorating by two identical slabs preserves the gap. This permits Bragg peaks elsewhere. The Fourier transform of a finite cut alone cannot vanish on an interval.

## Through-sample field

Use two index-three slabs of width $1/6$ separated by a unit index-one cavity, so the total dimer width is $4/3$. All remaining medium has index one. At vacuum wave number $k$ the transfer on $(E,E'/k)$ through width $l$ and index $n$ is
$$
 M_n(l)=
 \begin{pmatrix} \cos(nkl)&\sin(nkl)/n\\
 -n\sin(nkl)&\cos(nkl)\end{pmatrix}.
$$
For identical index-one leads, matching the two traveling-wave vectors $(1,\pm\mathrm i)$ gives $T=4/(2+\|M\|_F^2)$ for the total real unimodular matrix. At $k=\pi$ the slab is a quarter wave and the gap is a half wave. The dimer product is exactly $I$, whereas a single slab transmits only $0.36$. Between dimers only free rotations occur. The cavity midpoint has field magnitude 3 for unit incoming amplitude, obtained by applying the slab and half-cavity matrices to $(1,\mathrm i)$. The same holds at **every** cavity independently of spacings. Equal midpoint intensities give participation number 64. This is a coherent extended scattering state with internal enhancement, without a localized envelope or a claim about a closed-system eigenvector. At detunings $-0.02$ and $+0.02$ the baseline sample has numerical transmissions about $0.3895$ and $0.1592$.

The transparent point is isolated for **each** realization. Indeed $T\le1$ by unimodularity, with equality only for an orthogonal total matrix. Its entries are real analytic and $M(0)=I$. The sum of off-diagonal entries of $M'(0)$ is $\sum_j l_j(1-n_j^2)\ne0$, excluding an identically orthogonal family. Thus $1-T$ is real analytic and not identically zero, so its zero at $\pi$ is isolated. Furthermore some nonperiodic samples retain the visible contrast at both quoted detunings. The tail of the interpolation sum for $F_\xi$ is uniformly small on the fixed finite sample after removing sufficiently many terms. The remaining finitely many random labels have positive probability to be arbitrarily close to zero simultaneously. By root stability and continuity of the transfer product, both detuned transmissions can therefore be made as close to the baseline values as desired, together with exact on-resonance transparency.

## Continuous low band for the same sample

The reproducible bound is $T>0.925$ throughout $0\le k\le0.1$, taking the limit at zero. The upper end spans just over four exterior wavelengths. The argument uses a mesh and a bound between mesh points, with the floating-point assumptions made explicit.

Run **python -I -B -X utf8 check.py** with NumPy. The [output](output.txt) gives baseline mesh minimum $0.93402479$ and maximum squared Frobenius norm of any partial product at layer ends below $2.292$ on mesh spacing $10^{-5}$.

For numerical margins assume binary64 arithmetic with ordinary round-to-nearest operations and absolute sine and cosine errors below $10^{-13}$ on the arguments used for bisection. The returned offsets have residual below $10^{-12}$ in the code. Allowing $10^{-10}$ for arithmetic and input-angle errors in the 16-term residual bounds absolute errors in center positions by $4\cdot10^{-10}$ using the derivative bound. Thus every layer length differs by at most $10^{-9}$. For propagation the mesh code evaluates the degree-20 cosine and degree-21 sine polynomials by nested multiplication. All phase magnitudes are below $0.5$. The first omitted terms are below $10^{-25}$. Arithmetic aside from length errors contributes below $10^{-11}$ per entry, by summing fewer than 100 elementary roundoffs with intermediate magnitudes below 10 and nested error multiplier at most $1/4$ per level. Allowing the phase errors as well gives a residual below $10^{-8}$ in Frobenius norm per computed matrix update, including the two-term products, using the measured prefix norm below 2. To see stability, call the computed prefixes $B_j$ and exact ones $A_j$. As long as $\|A_j\|_F\le2$, the inverse has the same Frobenius norm and $A_j^{-1} B_j$ changes by at most $2\cdot10^{-8}$ per layer. For a first crossing of 2 the last inverse is bounded by 6 since each slab has operator norm at most 3. Over 257 layers this would still give $\|A_j^{-1}B_j-I\|_F<6\cdot10^{-6}$, precluding a crossing. In particular every exact mesh prefix has squared norm below $2.30$.

Compare any nearby frequency and displaced centers to these exact baseline prefixes. Since $M_n(l)=\exp(kl G_n)$ with $\|G_n\|=n^2$, removing the baseline evolution after each layer gives a product of exponentials whose generators are conjugated by the preceding baseline prefixes. The resulting total operator norm in this frame is bounded by
$$
 \exp\left(2.30\sum_j n_j^2|k'l'_j-kl_j|\right).
$$
Here $\sum n_j^2 l_j<427$, $|k'-k|\le5\cdot10^{-6}$, and $\sum n_j^2|l'_j-l_j|\le128\cdot3\cdot10^{-6}$ because only the exterior and inter-dimer gaps change. Thus the final squared Frobenius norm is at most
$$
 2.30\exp\big(2\cdot2.30(427\cdot5\cdot10^{-6}+0.1\cdot128\cdot3\cdot10^{-6})\big)
 < 4/0.925-2 .
$$
This certifies the band under the stated numerical assumptions for the baseline and its disordered perturbations. It gives no length-independent transparency claim as the number of dimers grows.
