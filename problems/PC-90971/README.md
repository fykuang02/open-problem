# Two separated Einstein peaks can reverse the diminishing-gains law

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90971](https://openrsi.foundation/openrsi-physics/commons/p/PC-090971/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

The single-frequency question [#8677](https://github.com/OpenRSI-Foundation/physics-commons/issues/8677) was answered affirmatively in [#9262](https://github.com/OpenRSI-Foundation/physics-commons/issues/9262). Its [scope statement](https://github.com/sultan11th/physics-commons-research/blob/dcf255e5b9b2738c5e15f30068e6f33a70fcdcee/pc-90971/README.md) leaves several frequencies outside the proof.

Write $K(x)$ for the same infinite operator, $x=\Omega_{\rm low}/(2\pi T)$, and fix a fraction $0<w<1$ of the coupling at the higher frequency $e^R\Omega_{\rm low}$. Let
$$
 h_R(x)=\max\operatorname{spec}\{(1-w)K(x)+wK(e^R x)\}.
$$
For each $w<2/3$ and every sufficiently large finite $R$, $\log h_R(e^X)$ fails concavity. In particular, for this fixed two-peak shape with no Coulomb term, the relative gains in transition temperature increase on some open coupling interval.

### Two logarithmic scales

For $z\ge0$, uniformly on bounded intervals,
$$
 R^{-1}h_R(e^{zR})=\Lambda_w(z)+O(R^{-1/2}),\qquad
 \Lambda_w(z)=\tfrac12\left[w+z+\sqrt{(w+z)^2-4w(1-w)z}\right].
$$
Set $u_j=(2j+1)^{-1/2}$ and $u^{(x)}_j=u_j1_{\{j<x\}}$. For $x\ge1$ we use
$$
 \|K(x)-2u^{(x)}(u^{(x)})^\top\|_{\rm op}\le C\sqrt{1+\log x}.
$$
Restore the self term by taking $a_0=1$ in the positive kernel and subtracting the diagonal $(1+2\sum_{j=1}^n a_j)/(2n+1)$ of norm at most one. In the triangle $0\le n\le m<x$ the error before multiplication by $u_nu_m$ is $O((m+1)^2/x^2)$. The squared Hilbert–Schmidt sum there is bounded by $C\sum_{m<x}(m+1)^3\log(2+m)/x^4=O(1+\log x)$. For $m\ge x$ and $n\le m/2$ the positive kernel before these weights is $O(x^2/m^2)$, giving a squared sum at most $C\sum_{m\ge x}x^4\log(2+m)/m^5$. For $m/2<n\le m$ and $m\ge x$, the squared sum at fixed $m$ is $O(x/m^2)$ since $\sum_{j\ge0}a_j^2=O(x)$. Symmetry completes the estimate.

The two vectors are nested, with $2\|u^{(x)}\|^2=\log x+O(1)$. The scaled sum of rank-one terms has its nonzero spectrum given by a two-by-two Gram matrix with limiting entries
$$
 \begin{pmatrix}(1-w)z&\sqrt{w(1-w)}z\\
 \sqrt{w(1-w)}z&w(1+z)\end{pmatrix}.
$$
Its trace and determinant are $z+w$ and $w(1-w)z$. The variational principle gives the stated uniform error.

### Strict midpoint violation

From the right at zero, $\Lambda_w(0)=w,\ \Lambda'_w(0)=w,\ \Lambda''_w(0)=2(1-w)$.
Thus $(\log\Lambda_w)''(0+)=2/w-3$. If $w<2/3$, choose three fixed equally spaced positive $z$ in this convex region. The strict midpoint violation transfers by value convergence to all sufficiently large finite $R$ at $X=Rz$. We never differentiate an asymptotic error. For $w=1/2$ the check certifies the limiting violation at $z=1/20,2/20,3/20$ using rational square-root enclosures.

The threshold concerns the limiting profile. For $y=\Lambda_w(z)$ and $a=w(1-w)$ the inverse is
$$
 z=y-w^2-w^2a/(y-a).
$$
Its second derivative in $\log y$ is $y[1-w^2a(y+a)/(y-a)^3]$. The bracket increases from $(3w-2)/w^2$ to one. This gives exactly one curvature change for the limiting log profile when $w<2/3$ and concavity for $w\ge2/3$. No conclusion about finite-$R$ concavity in the latter range follows.

### Interpretation through the crossing

For fixed $R$ the family is compact and locally analytic in $X$ in operator norm. The summable kernel estimates apply locally to complex $X$ with small imaginary part by $|x^2+j^2|\gtrsim |x|^2+j^2$. The diagonal tends to zero. The largest eigenvalue is positive by the first coordinate, simple with a strictly positive vector by the absolute-value Rayleigh argument and strictly positive off-diagonal entries.

For the normalized positive top vector $\psi$ put $y_n=u_n\psi_n$ and write $a_j$ for the mixed sequence with $a_0=1$. Then $y_n$ is nonincreasing. Indeed in finite principal sections the eigen-equation is
$$
 y_n=\frac{\sum_m(a_{|n-m|}+a_{n+m+1})y_m}
 {h(2n+1)+1+2\sum_{j=1}^n a_j},
$$
with $h$ the positive section eigenvalue. The right side preserves nonnegative decreasing sequences. For the numerator reflect through $-1/2$, extend by zero and convolve symmetric unimodal sequences, as follows by summing indicators of centered intervals and counting their overlaps. The denominator increases. The positive matrix on the right with $h$ fixed has Perron root one. Power iteration from the constant vector gives the assertion. Norm convergence of sections and simplicity pass it to the infinite eigenvector.

In the quadratic form the coefficient of each $a_j$ for $j\ge1$ is
$$
 2\sum_{m\ge0} y_{m+j}(y_m-y_{m+j})+\sum_{m=0}^{j-1} y_m y_{j-1-m}>0 .
$$
The derivatives of $a_j$ are summable locally and the coefficients uniformly bounded. Thus the simple-eigenvalue derivative in $X$ is strictly positive. The eigenvalue tends to zero as $x\downarrow0$ by the summable $O_R(x^2/j^2)$ coefficients, and diverges by the rank-one estimate. With $F_R(X)=\log h_R(e^X)$, the unique crossing satisfies $\log\lambda=-F_R(X)$. Its relative response is $1/F'_R(X)$ with derivative in $\log\lambda$ equal to $F''_R(X)/(F'_R(X))^3$. The strict midpoint violation forces this derivative to be positive somewhere and hence on an open interval.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
