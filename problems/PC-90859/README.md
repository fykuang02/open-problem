# PC-90859 · An explicit hard-sphere interval excluding saturation

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090859/) · [Hard-sphere variational study](https://arxiv.org/abs/1203.2521) · [Perturbative comparison](https://arxiv.org/abs/2407.14137) · [Rigorous dilute theory](https://arxiv.org/abs/math-ph/0412080)

**Partial result.** In the model with hard cores between every pair, put $x=k_F a$, $u=|m|/\rho$. I prove that
$$
 0<x\le 1/4,\quad u\ge49/50
 \quad\Longrightarrow\quad
 e(\rho,m)>e(\rho,0).
 \tag{1}
$$
In particular saturation is excluded on this interval, independently of crystalline order. This is a subinterval of milestone 2. I do not rule out smaller spontaneous magnetizations or treat the remaining range up to $x=2$.

I use Slater–Jastrow trial states, see [Lauritsen, Section 1](https://arxiv.org/pdf/2301.08005#page=3). The new comparison adds one orbital at a time to control normalization. A volume-dependent exchange estimate is kept explicitly and optimized by using a finite Dirichlet block. No implicit dilute-limit error constants enter the conclusion.

## 1. The block and its free density

Take $N=1128$ particles per cell of side $L+a=(N/\rho)^{1/3}$, placing them in a Dirichlet cube of side $L$. Neighboring cubes have clearance $a$. Antisymmetrized products over the disjoint cubes preserve the sum of the block energies because different cubes have disjoint supports and no forbidden contacts in their interiors. Tiling and passing to the thermodynamic limit along cubes of cells gives an upper bound on energy per particle by the single-block value.

In the inner cube fill the sine-product orbitals indexed by
$$
 \mathcal B=\{(i,j,k)\in\mathbb N_{>0}^3:i^2+j^2+k^2\le121\}
$$
for both spins. The projection $P_0$ has rank $2|\mathcal B|=N$. Write $d(r)$ for its spin-summed diagonal, with equal halves on the spins, $\nu=N/L^3$, $\kappa=(3\pi^2\nu)^{1/3}$, $z=\kappa L=(3\pi^2 N)^{1/3}$, $\alpha=L/(L+a)=1-x/z$, $y=\kappa a=x/\alpha$. Let $E_0$ be the kinetic energy of this determinant. I use
$$
 E_0/(N\kappa^2)\le e_0=0.718,\quad
 d\le C\nu,\quad
 \int d^2\le q_2 N\nu,\quad \int d^3\le q_3 N\nu^2
 \tag{A}
$$
with $C=4.1$, $q_2=1.187$, $q_3=1.46$. Indeed $\sum_{v\in\mathcal B}|v|^2=42486$, giving $E_0=2\pi^2(42486)/L^2$. For the pointwise bound dominate the spectral projector by $e^{3/2}$ times the Dirichlet heat operator at time $\tau=3 L^2/(242\pi^2)$. Its scalar heat kernel diagonal is bounded by the free value $(4\pi\tau)^{-3/2}$ by domain monotonicity. Include both spins.

For the moments, the normalized one-dimensional density at index $i$ on $[0,1]$ is $1-\cos(2\pi i t)$. The integral of the product of two such factors is $1+\mathbf 1_{i=j}/2$. For three factors it is
$$
 1+\tfrac12(\mathbf 1_{i=j}+\mathbf 1_{i=k}+\mathbf 1_{j=k})
 -\tfrac14\mathbf 1_{\{\text{one index is the sum of the other two}\}} .
$$
Multiply over axes and average over the corresponding tuples in $\mathcal B$. The [exact sums](check.py) give the last two estimates.

Put $b=9/5$ and
$$
 f(r)=\begin{cases}
 0&r\le a,\\
 (1-a/r)/(1-1/b)&a<r<ba,\\
 1&r\ge ba,
 \end{cases}
 \qquad h=1-f^2,\qquad I=\int_{\mathbb R^3}h=4\pi b^2a^3/3 .
$$
The product of all pair factors with any of the determinants is in the hard-core form domain. This follows also by slightly increasing $a$ in the factors, approximating the one-body functions by smooth compactly supported functions and smoothing away from the cores before taking limits in $H^1$.

## 2. One-orbital normalization comparison

For any spin-block-diagonal subprojection $P\le P_0$ of rank $l$, write $\Phi_P$ for the normalized determinant, $F_l=\prod_{i<j}f(r_{ij})$ and
$$
 Z(P)=\int F_l^2|\Phi_P|^2,\qquad Z(0)=1 .
$$
Integrals over a labelled variable include summation over spin. For $P$ formed by adding any normalized definite-spin orbital $\psi$ to a subprojection $Q$ orthogonal to it, I claim
$$
 Z(P)\ge R^{-1} Z(Q),\qquad R=28/25.
 \tag{2}
$$
No lower bound independent of volume for $Z(P_0)$ is needed.

A fact used in the induction is the conditional determinant identity. Fix $j$ labelled points $z_1,\ldots,z_j$ in a rank-$l$ determinant and integrate over the remaining variables with **only their mutual** Jastrow factors squared. Multiplying the integral by the falling factorial $(l)_j$ gives
$$
 \det[P(z_i,z_h)]_{i,h\le j}\ Z(P'),
 \tag{3}
$$
where $P'$ removes from $P$ the span of the evaluation vectors $P(\cdot,z_i)$. Indeed choose a basis whose first $j$ vectors span the evaluations, expand along the fixed rows and use the squared evaluation determinant, which is their Gram determinant. For dependent evaluations the left side vanishes. Definite-spin evaluations preserve the block structure. By (2) for ranks through $l$, (3) divided by $Z(P)$ is bounded by $R^j$ times that Gram determinant. In particular a specified-spin diagonal costs at most $Rd(r)/2$ and a spin-summed one at most $Rd(r)$ by Hadamard's inequality.

## 3. Induction proof of (2)

Assume (2) through rank $l$, take $\operatorname{rank} Q=l$, write $\Phi=\Phi_Q$ and add $\psi$ to form $P$. Rank zero is immediate. Put $z=(x,\sigma)$, $z'=(y,\sigma')$ and for a list $X$ let $U_X(x)=\prod_{i\in X}f(|x-x_i|)^2$. Expanding the enlarged determinant along the added orbital gives
$$
 \begin{aligned}
 Z(P)={}&\int|\psi(z)|^2|\Phi(Y)|^2 F_l(Y)^2 U_Y(x)\,dz\,dY\\
 &-l\int F_{l-1}(X)^2\overline{\psi(z)}\psi(z')
 \Phi(z,X)\overline{\Phi(z',X)}
 U_X(x)U_X(y)(1-h(x-y))\,dz\,dz'\,dX .
 \end{aligned}
 \tag{4}
$$
Here $Y$ has length $l$ and $X$ has length $l-1$. The $l+1$ diagonal and $l(l+1)$ off-diagonal assignments cancel the squared normalization $1/(l+1)$, with the exchange minus sign from antisymmetry. We write $h(x-y)$ using its radial extension.

Set $t=\nu I=4b^2 y^3/(9\pi)$, $c=RCt$. The first term is at least $(1-c)Z(Q)$ by $1-U_Y\le\sum_i h(x-y_i)$ and (3).

For the exchange term containing $+h$, use the Fourier bound $\widehat h(p)\ge-I/\pi$ on Euclidean space, extending orbitals by zero. The transform is the unnormalized integral. The angular average is $\sin v/v$ with $v=|p|r$, nonnegative up to $\pi$ and at least $-1/\pi$ afterwards. By Plancherel the quadratic form in the specified spin of $\psi$ is bounded below by
$$
 -\frac I\pi l\int F_{l-1}^2 |\psi(z)|^2|\Phi(z,X)|^2\,dz\,dX
 \ge -\frac{c}{2\pi} Z(Q)
$$
using $U_X^2\le1$ and (3).

The remaining exchange cost, with its minus sign removed, is
$$
 l\int F_{l-1}(X)^2\left|
 \int\overline{\psi(z)}\Phi(z,X)(U_X(x)-1)\,dz\right|^2\,dX .
 \tag{5}
$$
The subtraction is exact by orthogonality to the occupied subspace. Expand the square, take absolute values and bound each $1-U_X$ by a sum of $h$ over the remaining labels. Below $\psi(x)$ denotes the unique spin component in this orbital.

* For the same chosen label on both sides, fix its position $r$. Drop its Jastrow factors with other members of $X$. Apply Cauchy–Schwarz over all remaining variables in the product of determinants, followed by (3) for the two fixed labels on either side. After summing the spin at $r$ this gives at most $R^2(C\nu)^2 Z(Q)/2$, including the combinatorial factor $l(l-1)$ through $(l)_2$. The remaining integral of $|\psi(x)||\psi(y)|h(x-r)h(y-r)$ over $x,y,r$ is at most $I^2$ by Young's inequality. The resulting bound is $c^2 Z(Q)/2$.
* For two distinct labels at $r,r'$ drop all factors touching either and use the same estimate with three fixed labels including $(l)_3$. The bound before integration is $R^3 Z(Q)\sqrt{d(x)d(y)}d(r)d(r')/2$ times $|\psi(x)||\psi(y)|h(x-r)h(y-r')$. Integrating the latter expression gives the bound
$$
 \frac{R^3 Z(Q)}2\left(\int |\psi|\sqrt d\,(h*d)\right)^2
 \le\frac{R^3 Z(Q)}2\int d(h*d)^2
 \le\frac{R^3 Z(Q)}2 I^2\int d^3 .
$$
Here Cauchy–Schwarz, Hölder and Young were used in order. In particular this term carries a factor $N$ in (6). Terms with more fixed labels than available are absent.

Combining the bounds in (4) proves (2) of the normalization comparison, namely $Z(P)\ge Z(Q)/R$, since
$$
 1-(1+1/(2\pi))c-c^2/2-R^3 N q_3 t^2/2 >1/R .
 \tag{6}
$$
For this last scalar inequality use $z>32.2$, $y<0.252$ and $\pi>3.14159$. The [check](check.py) verifies the margin with rationals.

## 4. Kinetic cost

For the normalized trial state proportional to $F_N\Phi_{P_0}$ integration by parts gives $E_0$ plus $\int|\Phi_{P_0}|^2\sum_i|\nabla_i F_N|^2/Z(P_0)$. Expand the squares. The terms on a single ordered pair are bounded by
$$
 R^2\int |f'(|r-r'|)|^2 D_2(r,r')\,dr\,dr',
$$
where $D_2$ is the spin-summed free ordered pair density. This follows by dropping factors incident to either point and using (3). Opposite spins contribute $d(r)d(r')/2$ to $D_2$, giving an integrated spatial overlap at most $q_2 N\nu/2$ at each displacement. For one same-spin pair write the determinant as the squared area spanned by the two orbital evaluation vectors. Subtract the first vector from the second, then bound the squared area by $C\nu/2$ times the squared norm of that difference. For a zero-extended orbital $\phi$ the integral of $|\phi(r+w)-\phi(r)|^2$ is at most $\int|w\cdot\nabla\phi|^2$. Averaging the direction of $w$ and summing orbitals and spins therefore bounds the same-spin overlap by $C\nu |w|^2 E_0/6$.

For terms with two different neighbors of a central particle, take absolute values, drop factors incident to the three points and apply (3) at three labels. The cost is at most
$R^3\int d(|\nabla f|*d)^2\le R^3\|\nabla f\|_1^2\int d^3$.
The radial integrals are
$$
 \int|\nabla f|^2=\frac{4\pi a b}{b-1},\qquad
 \int r^2|\nabla f|^2=b a^2\int|\nabla f|^2,\qquad
 \int|\nabla f|=4\pi b a^2.
$$
Putting these together, in the original density units,
$$
 \frac{e(\rho,0)}{\rho k_F^2}
 \le \alpha^{-2}\left[
 e_0+R^2\frac{4yb}{3\pi(b-1)}
       \left(\frac{q_2}2+\frac{e_0 C b y^2}6\right)
       +R^3 q_3\frac{16 y^4 b^2}{9\pi^2}
 \right] < 0.935 .
 \tag{7}
$$
Dropping the exclusion constraint gives at fixed polarization the free lower bound
$$
 \frac{e(\rho,m)}{\rho k_F^2}
 \ge \frac3{10}\big((1+u)^{5/3}+(1-u)^{5/3}\big).
$$
For $u\ge49/50$ even the first term exceeds $0.936$, by cubing. This proves (1).

[Reproduction](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py`. The estimates are designed for a fixed range and make no assertion of asymptotic sharpness.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
