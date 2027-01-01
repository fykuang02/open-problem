# A total budget on the kinetic labels

## 1. Transfer and claim

On the cubic spatial torus of side $L\ge4$, let $V=L^3$, $E=3V$. Use probability Haar measure, $\chi_1(g)=\operatorname{Tr}_{\mathbf2}g$ and Wilson exponent $10\sum_p\chi_1(U_p)$. Work on the gauge-invariant subspace of the spatial product $L^2$. We follow [Titov #4310, §2](https://github.com/DTitovAI/physics-commons-research/blob/9b6833b6157cc574dbaa336f55b83e4fbd0a0000/pc-141-ym-r11/proof.md) and [He #5945, §1](https://github.com/Greyyy-HJC/PC-141-R11/blob/82c5114c145f156ba72a2053c09a066224be8a27/proof.md) for the operators. Let $W$ multiply by the spatial Wilson weight and $K$ be product convolution with $k(g)=e^{10\chi_1(g)}$. Put
$$
 T=W^{1/2}KW^{1/2},\qquad B=K^{1/2}WK^{1/2}.
$$
Their nonzero eigenvalues agree with multiplicity. Both are positive trace class. The strictly positive kernel of the full $T$ gives a simple leading eigenvalue with a positive eigenfunction, invariant by uniqueness. Write $\lambda_i$, starting at $0$, in decreasing order on physical states. Denote the unit Gram vacuum by $\Omega$.

For spin $a/2$ use dimension $d=a+1$. The one-link convolution eigenvalue at raw coupling $x/2$ is
$$
 \kappa_a(x)=2I_d(x)/x
   =\sum_{r\ge0}\frac{(x/2)^{a+2r}}{r!(a+r+1)!}.
$$
This is the character expansion in terms of modified Bessel functions. Testing $B$ on the constant and applying Jensen gives
$\lambda_0\ge\kappa_0(20)^E\int W\ge\kappa_0(20)^E>(4\,000\,000)^E$
by a partial sum. Each spatial face is Haar under the reference product law.

Set $h(d)=\lfloor100\sqrt{484+d^2}\rfloor-2376$. Let $P$ keep the physical Peter–Weyl blocks with $\sum_e h(d_e)\le0$. This is finite since $h(d)\ge-174$ and tends to infinity. Let $Q=1-P$, and write $\mu_i$ for the ordered eigenvalues of $PBP$ padded with zeros. Our estimates are
$$
 \begin{aligned}
 \#\{\text{retained label vectors}\}&\le19^E,&
 \operatorname{rank}P&\le2E\,820^{2V+1},\\
 0\le(\lambda_i-\mu_i)/\lambda_0&\le\eta,&
 1-\|P\Omega\|^2&\le\eta,\qquad
 \eta=(10/11)^{E/4}< e^{-E/42}.
 \end{aligned}                                                     \tag{1}
$$

## 2. Increasing only the kinetic coupling

For $x>0$ let $F=xI'_d(x)/I_d(x)$. The series gives the Bessel equation, hence $xF'=x^2+d^2-F^2$ with $F(0+)=d$. We claim $F>\sqrt{x^2+d^2}-.51$. Indeed with $S=\sqrt{x^2+d^2}$ and $G=S-c$, $c=.51$, the residual is
$$
 x^2+d^2-G^2-xG'=(2c-1)S+d^2/S-c^2
       \ge 2d\sqrt{2c-1}-c^2>0 .
$$
The proposed lower function starts strictly below $F$ and cannot meet it from below. Thus for $20\le x\le22$,
$$
 x\partial_x\log(e^{-x}\kappa_a(x))
 >\sqrt{x^2+d^2}-x-1.51
 \ge\sqrt{484+d^2}-23.51
 \ge h(d)/100+1/4 .
$$

Write $K'$ for the product convolution with $k'(g)=e^{-2}e^{11\chi_1(g)}$. On discarded labels, integration with $dx/x$ gives an eigenvalue of $K'$ at least $(11/10)^{E/4}$ times the corresponding one of $K$. Therefore $0\le KQ\le\eta K'$ in positive operator order. At the same time $0<k'(g)\le k(g)$ pointwise. The norm of $W^{1/2}K'W^{1/2}$ is at most $\lambda_0$ by bounding each quadratic form using the modulus of its vector, which preserves gauge invariance. This comparison uses kernel domination. It does not require $K'\le K$ in operator order. Consequently
$$
 0\le T-W^{1/2}KPW^{1/2}\le\eta\lambda_0 I .
$$
The retained operator is the product of $W^{1/2}K^{1/2}P$ with its adjoint. Exchanging the factors gives $PBP$. Min–max proves the eigenvalue part of (1), counting the vacuum once. In particular
$$
 \left|\frac{\lambda_1}{\lambda_0}-\frac{\mu_1}{\mu_0}\right|\le\eta .
$$
Write the difference as $(\lambda_1-\mu_1)/\lambda_0-(\mu_1/\mu_0)(1-\mu_0/\lambda_0)$, a difference of two numbers in $[0,\eta]$.

The discarded product in the opposite order is $QBQ$, of norm at most $\eta\lambda_0$. Since $B\ge\lambda_0|\Omega\rangle\langle\Omega|$, this proves the overlap bound. Positivity gives $\|PBQ\|\le\sqrt\eta\,\lambda_0$ by Cauchy–Schwarz, hence $\|B-PBP\|\le(\sqrt\eta+\eta)\lambda_0$. The sharper ordered estimate above already includes the effect of these couplings.

## 3. Counting and the choice of tree

The [rational computation](budget.py) proves
$$
 \sum_{d\ge1}e^{-.34 h(d)/100}<19,\qquad
 \sum_{d\ge1}d^2 e^{-.90 h(d)/100}<820 .
$$
The first sum raised to $E$ counts each retained tuple with weight at least one. To use the second, fix a spanning tree. Average it over translations and permutations of the axes. Each link has probability $(V-1)/E$ of belonging to the image tree. For any retained tuple some image tree has **nonpositive** total cost on the remaining $2V+1$ links, since the average cost there is nonpositive. Assign the tuple to such a tree. There are at most $6V=2E$ choices.

In one class restrict invariant functions to the slice where that tree is the identity. This is injective since a vertex gauge can set all its links to identity and the finite Peter–Weyl functions are continuous. On the other links the restrictions lie in the span of matrix coefficients for the assigned nontree labels. Their dimension is bounded above by summing $\prod d_e^2$ over nontree tuples of nonpositive cost, even if several original tuples induce the same labels there. The second sum gives the bound in (1) after adding the classes. No gauge fixing is used in the operator comparison.

## 4. An optional fully rational finite matrix

Replace each $\kappa_a(20)$ by its series through $r=E+400$. For the spatial weight write
$$
 W=e^{-20E} e^t,\qquad t=10\sum_{p\ {\rm spatial}}(2+\chi_1(U_p))\in[0,40E].
$$
Use the Taylor polynomial through degree $80E$ in $t$. Relative to the original exponential the remainder is at most $2^{-80E}e^{40E}<2^{-15E}$ by doubling the argument in the tail. For the kinetic series the ratio of consecutive terms is at most $100/(r+1)^2$. The omitted sum divided by the first term is at most $2\cdot 4^{-E-400}$ since $100^r/(r!)^2\le(900/r^2)^r$ which is at most $4^{-r}$ for $r\ge400$, and subsequent ratios are below $1/2$.

Each replacement decreases the relevant positive form. Use the two orders of the factors in succession, first varying the kinetic operator in the spatial sandwich, then varying the spatial multiplier in the kinetic sandwich. Each resulting eigenvalue lies between $(1-2^{-E})\mu_i$ and $\mu_i$, since $2E\,4^{-E-400}+2^{-15E}<2^{-E}$. The ratio comparison now holds with $\eta+2^{-E}$. The common scale $e^{-20E}$ cancels from the ratio.

In unit quaternion coordinates the degree-$a$ spherical harmonic space on $S^3$ is the label-$a$ coefficient space. Indeed a symmetric-power matrix entry is a homogeneous polynomial in the four real coordinates. These entries are orthogonal to all lower polynomial degrees by tensor-product decomposition, and $(a+1)^2$ is the dimension of this harmonic space. Use rational nullspaces of the Euclidean Laplacian in each degree, tensor the bases, and project by vertex Haar averaging. Integrals of monomials on $S^3$ vanish for any odd exponent and for exponents $2r_i$ equal $\prod_i(1/2)_{r_i}/(2)_{\sum r_i}$. This follows by normalizing independent Gaussian coordinates. Quaternion multiplication and inversion on the unit sphere are polynomial with integer coefficients. Reduce the projected basis by exact elimination separately for each tuple. With rational Haar Gram matrix $G$, polynomial spatial form $A$ and diagonal product kinetic eigenvalues $D$, the generalized equation $A v=\nu G D^{-1}v$ gives the scaled eigenvalues without matrix square roots. This follows from the symmetric sandwich because $G$ commutes with $D$. The size is exponential, and no large-volume diagonalization is claimed.
