# A uniform charge bound through heavy-to-light mass ratio six

## Scope and comparison

Take unit mass for the identical fermions and mass $m$ for the impurity. I claim the following computer-assisted **partial result** at unitarity, for the canonical contact form and every finite $N\ge2$:

$$
m\ge 1/6\quad\Longrightarrow\quad T_{\rm off}\ge-0.99\,T_{\rm diag}.
$$

The number 0.99 is uniform in $N$ and in the auxiliary resolvent shift. This gives a strict hyperradial Hardy bound for each fixed $N,m$. In particular it excludes a critical or imaginary exponent in every channel admitted by this form. It leaves $6<M/m_{\rm light}<13.279$ open for the larger clusters in the question.

The starting point and conventions are [Moser and Seiringer, §§2–4,7](https://arxiv.org/abs/1609.08342) (MS). Their numerical evaluation of their sufficient all-$N$ test gives $m_*\simeq0.36$. Here the change is to insert a share of the diagonal **before** estimating each angular block. This retains cancellations in the odd kernel even with a translated, singular weight. I use the corrected scope of the few-body evidence discussed in [challenge #14540](https://github.com/OpenRSI-Foundation/physics-commons/issues/14540) and [Bazak](https://arxiv.org/abs/1812.11499). The computation below bounds a continuous supremum and does not extrapolate trapped levels.

## 1. Reduction to a weighted three-dimensional operator

In relative coordinates from the impurity, let $T$ have symbol $(1-\tau)\sum |p_i|^2+\tau|\sum p_i|^2$, where $\tau=(1+m)^{-1}$. In MS (2.2)–(2.7), write $\psi=w+G_\mu\xi$, with regular part in $H^1$ and antisymmetric charge in $H^{1/2}$. For $\mu>0$,

$$
 F_0[\psi]+\mu\|\psi\|^2
 =\langle w,(T+\mu)w\rangle+N(T_{\rm diag}+T_{\rm off}).
$$

Put $\phi=L^{1/2}\widehat\xi$, so $T_{\rm diag}=\|\phi\|^2$. By permutation symmetry the off-diagonal form is a sum over the $N-1$ arguments of $\phi$. In one summand freeze the other $N-2$ momenta, of sum $K$ and sum of squares $Q^2$. The kernel in the active variable is $(T(s,t,\ldots)+\mu)^{-1}/\sqrt{L(s)L(t)}$. With

$$
 A=1/(2+m),\quad a=1-\tau^2,\quad b=1-\tau,\quad
 C=b(Q^2+A|K|^2)+\mu,\quad x=s+AK,\quad y=t+AK
$$

one has $L(s)=2\pi^2\sqrt{a|x|^2+C}$ and $T(s,t,\ldots)+\mu=|x|^2+|y|^2+2\tau x\cdot y+C$. These follow by completing squares.

Discard the even positive part as in MS Lemma 4. Writing $r=|x|,v=|y|,z=\widehat x\cdot\widehat y$, the operator subtracted is

$$
 B(x,y)=\frac{\tau}{\pi^2}
 \frac{rvz}{(ar^2+C)^{1/4}(av^2+C)^{1/4}
 [(r^2+v^2+C)^2-4\tau^2r^2v^2z^2]}.
$$

Indeed each term in the expansion in $2\tau x\cdot y/(r^2+v^2+C)$ has, after taking out its alternating sign, a positive tensor kernel times a positive Laplace mixture of separated radial factors.

It suffices to bound $\|\sqrt W B\sqrt W\|$ by 0.99 with $W=1+Q^2/|x-AK|^2$. The resulting majorant for the subtracted form is $0.99\int|\phi(s)|^2|s|^2/(|s|^2+Q^2)\,ds$. Summing these shares gives precisely $0.99\|\phi\|^2$. One can first work with tests away from measure-zero singularities, then use density and the bounded forms.

Dilate both variables by $\lambda=\sqrt{C/b}$, so $C$ in the rescaled kernel becomes $b$ (the kernel has degree $-3$ with this scaling). Write $d=|AK|/\lambda$, axis $e$, and use $Q^2/\lambda^2\le1-(2+m)d^2$. Henceforth take

$$
 \tau=6/7,\quad a=13/49,\quad b=1/7,\quad
 q=(1-13d^2/6)_+,\quad W=1+q/|x-de|^2,\quad 0\le d\le11/16 .
$$

These dominate all the scalar coefficients of the odd power series and the weight for $m\ge1/6$. Domination here is applied termwise to angular norm bounds below, with $d$ held fixed. Pointwise inequalities between signed kernels are unnecessary.

## 2. Retaining the spherical part of every odd power

Use normalized spherical measure. The angular block $z^l$, $l=2j+1$, factors through the tensor vector $\omega^{\otimes l}$. After the two factors $\sqrt W$, its norm between radii $v$ and $r$ is at most $\sqrt{w_j(r)w_j(v)}$ if $w_j(r)$ bounds the norm of

$$
 \int W(r\omega)|\omega^{\otimes l}\rangle\langle\omega^{\otimes l}|\,d\sigma(\omega).
$$

Only the even part of $W$ enters this matrix. For $u=\omega\cdot e$ it equals $1+q/[(r^2+d^2)(1-k^2u^2)]$, $k=2rd/(r^2+d^2)$. Split off the constant $H=1+q/(r^2+d^2)$. Its contribution is $H/(l+2)$: by Funk–Hecke and integration of Rodrigues' formula the nonzero eigenvalues of $z^l$ are $l!/[(l-h)!!(l+h+1)!!]$ for odd $1\le h\le l$, largest at $h=1$. The two Gram operators have identical nonzero spectra.

The remainder is nonnegative. Its tensor norm is bounded by the first moment matrix norm since the rank-one tensor projector is bounded by $|\omega\rangle\langle\omega|\otimes I$. The largest direction of the latter integral is axial, by rotation symmetry and nonnegative covariance of $u^2$ with the remainder, increasing in $u^2$. Define

$$
 L_*(k)=\int_0^1\frac{u^2}{1-k^2u^2}\,du
 =\frac{\operatorname{atanh}k-k}{k^3},\qquad
 W_0(r)=\frac13+\frac{q L_*(k)}{r^2+d^2},\qquad U(r)=\frac{H}{3W_0(r)} .
$$

Take $L_*(0)=1/3$. The logarithmic infinity at $r=d>0$ is locally integrable. The required bound is
$w_j=W_0-H(1/3-1/(2j+3))=W_0(1-2jU/(2j+3))$, with $0\le U\le1$.

Write $\beta=4\tau^2r^2v^2/(r^2+v^2+b)^2$. Apply the arithmetic-geometric mean to the two parentheses in the square root of the product of $w_j$'s. The geometric average of $2j/(2j+3)$ with weights $(1-\beta)\beta^j$ is bounded below by

$$
 g(\beta)=\sum_{j=1}^8\frac{6\beta^j}{(2j+1)(2j+3)}
$$

by successive differences, dropping positive terms. Unitarizing the radial measure by $\sqrt{4\pi}\,r$, the positive scalar majorant on $L^2(dr)$ is

$$
 \frac{4\tau}{\pi}
 \frac{r^2v^2\sqrt{W_0(r)W_0(v)}}
 {(ar^2+b)^{1/4}(av^2+b)^{1/4}D}
 \left[1-\tfrac12 g(\beta)(U(r)+U(v))\right],
$$

where $D=(r^2-v^2)^2+4ar^2v^2+2b(r^2+v^2)+b^2$. Apply Schur's test with
$h(r)=\sqrt{W_0(r)}(ar^2+b)^{1/4}r^2/(r^2+c)^{3/2}$, $c=1/5$. It remains to bound the row

$$
 \frac{4\tau}{\pi}\frac{(r^2+c)^{3/2}}{\sqrt{ar^2+b}}
 \int_0^\infty\frac{v^2\, [v^2 W_0(v)]}{(v^2+c)^{3/2}D}
 [1-\tfrac12 g(\beta)(U(r)+U(v))]\,dv . \tag{1}
$$

## 3. Tails

For $r\ge24$, discard the angular saving. In the constant $1/3$ part use $v^4/(v^2+c)^{3/2}\le v$. With $D_0=D|_{b=0}$, integration in $v^2$ gives $\int_0^\infty v\,dv/D_0=\arcsin\tau/(2\tau\sqrt a\,r^2)$. This part is at most $2(1+c/r^2)^{3/2}/(9a)<0.84$ since $\arcsin\tau<\pi/3$.

For $\Lambda=L_*(k(v))/(v^2+d^2)$, we have $\int_0^2 v^2\Lambda\,dv\le 2+d<3$: drop the axial cosine squared and integrate the inverse square over a ball centered at $de$ of radius $2+d$, dividing by $4\pi$. Also $v^2/(v^2+c)^{3/2}\le1$. For $v\ge2$ use $\Lambda\le1/[3(v-d)^2]\le1/v^2$. Using $D\ge a\max(r,v)^4$, the extra part is bounded by

$$
 \frac{4\tau(1+c/r^2)^{3/2}}{\pi a^{3/2}r^2}
 (3+\log(r/2)+1/4)<0.081 ,
$$

decreasing from $r=24$. For $r\le24$ and $v\ge2048$, $D\ge0.99v^4$, $W_0(v)<0.34$, so the integral tail without the prefactor is below $1/(2\cdot2048^2)$. The prefactor increases ($3b>ac$), giving less than 0.0002 in (1).

## 4. Reproducible finite enclosure

[check.py](check.py) divides the remaining box into 1120, 1760 and 608 intervals in $r,v,d$. Endpoints are multiples of $2^{-20}$. The following are bounds over whole cells.

* Let $[R,S],[V,W]$ denote squared radius intervals, $[u,w]$ the displacement interval. In $D$ use the squared gap between the squared intervals and the lower endpoints in all remaining terms. Bound the prefactor and $v^2/(v^2+c)^{3/2}$ by using upper endpoints upstairs, lower downstairs. Multiply these three bounds (using reciprocal denominator) by $\Delta v$ to get matrix $A_{rv}$. Use $3.14159265<\pi$. Evaluate $g$ at $4\tau^2 R V/(S+W+b)^2$ for a lower bound.
* For a radius interval $[l,h]$ disjoint from $[u,w]$, the nearest endpoints $X>Y$ maximize $k$. At $k\le1/2$ bound $L_*$ by $1/3+k^2/5+k^4/[7(1-k^2)]$, by the positive series. Otherwise use $\operatorname{atanh}k=\log((X+Y)/(X-Y))$. For touching or overlapping intervals use $L_*\le 1/3+\operatorname{atanh}k$, again by the series. At fixed $d$ the **average** over the interval is at most $4/3+\log(2(h+w)/(h-l))$ since the mean of $-\log|v-d|$ is maximized at the midpoint. Denote these bounds by $J$.
* Thus the average of $v^2 W_0(v)$ is at most $B_{vd}=W/3+q(u)J W/(W+u^2)$. Pointwise $v^2 W_0(v)U(v)\ge C_{vd}=(V+q(w)V/(V+w^2))/3$. For $U(r)$ take lower bound $E_{rd}=1/(3J)$ for disjoint intervals and zero otherwise. The former follows from $3L_*\ge1$.
* All brackets are nonnegative. After taking out $A$ and lowering $g$ and $U(r)$, the coefficient of $B$ remains positive. Hence an upper matrix of truncated rows is $P-\tfrac12[(A\circ g)C+E\circ((A\circ g)B)]$, $P=AB$, with $\circ$ entrywise. The maximum returned is below 0.983, near $r=0.511,d=0.306$. Omitting the saving gives a bound above 1.10.

**Arithmetic allowance.** The certificate assumes ordinary binary64 operations with correctly rounded basic operations and square roots, and double dot products (any parenthesization, FMA allowed). In particular do not run it with reduced precision matrix multiplication. For the logarithm reduce the ratio to $2^j y$, $1\le y\le2$, then sum $2\sum_{i=0}^8 z^{2i+1}/(2i+1)$, $z=(y-1)/(y+1)$. The remainder is at most $2(1/3)^{19}/[19(1-1/9)]<2\cdot10^{-10}$. The same series gives $\log 2<0.693147181$. The program rounds that constant up and adds $10^{-8}$.

For clarity, the following loose error budget suffices. Unit roundoff is below $1.12\cdot10^{-16}$. Endpoints, sums and differences of the dyadics and $6-13d^2$ are exact. Squared endpoints up to 32 are exact, larger squared radii entering the gap are far from $r^2\le576$ when inexact (the first inexact square, if any, requires a radius above 90). No retained nonzero intermediate approaches underflow or overflow. Positive product/sum chains through $A,g$ or the ratios use fewer than 500 rounded factors even counting repeated powers, so their relative error is below $10^{-12}$ (by $(1+2^{-53})^{500}/(1-2^{-53})^{500}$, allowing also the gap subtraction). In the log routine $j<32$ on selected cells and the reduced argument error is below $10^{-14}$, giving absolute roundoff below $10^{-12}$ relative to the stated truncated formula. This excludes the deliberate upward approximation of log 2 and the Taylor truncation. The added $10^{-8}$ covers the one-sided deficit. Either branch near $k=1/2$ is valid. For the large branch $k\ge0.49$, $1/k^2<5$ and $L_*\ge1/3$, so subtraction amplifies relative error by less than 32. The small branch has $1-k^2>0.7$. Taking $10^{-9}$ relative error on all nonzero matrix entries is conservative. The nonnegative dot products have at most 1760 terms each, adding less than $10^{-11}$ relative error. Each subtracted positive product is bounded in exact arithmetic by $P$ and the program checks $\max P<1.25$. Even $10^{-6}$ absolute allowance for the resulting row suffices. The check threshold 0.985 plus this allowance and 0.0002 proves the claimed 0.99 bound under the stated arithmetic model.

## 5. Why strictness excludes a zero exponent

MS's form argument now controls $\|\nabla w\|^2+T_{\rm diag}$ by a constant times $F_0+\mu\|\psi\|^2$, uniformly in $\mu>0$ for fixed $m,N$. Let $\rho$ be the mass-scaled hyperradius equivalent to the Euclidean radius. For each singular summand of $G_\mu\xi$ in MS (2.4), denote the omitted momentum by $k$ and the remaining ones by $p$. Ellipticity gives
$\int (T(k,p)+\mu)^{-2}d^3k\le C_m/|p|$.
Thus its squared gradient norm in spectator variables is bounded by $C_m\int |p|\,|\widehat\xi(p)|^2dp\le C'_m T_{\rm diag}$. Hardy in the $3(N-1)$ spectator coordinates controls division by $\rho$ for each such piece. Ordinary Hardy works for $w$. Summing, then sending $\mu$ to zero, yields $F_0[\psi]\ge c_{N,m}\|\psi/\rho\|^2$ with $c_{N,m}>0$.

For a normalized separated channel with compact radial cutoffs in this form domain, write the radial factor as $\rho^{-(3N-2)/2}f(\log\rho)$. By the definition of the hyperangular exponent the form in mass-scaled units is $\int (|f'|^2+s^2|f|^2)\,d\log\rho$ and the Hardy norm is $\int |f|^2\,d\log\rho$. Dilating the smooth cutoff in log radius makes the derivative quotient tend to zero. Thus $s^2$ is strictly positive. This argument concerns the canonical contact realization with regular subcluster boundary conditions. It makes no assertion about extensions with additional few-body parameters, nor about a crossing above six.

## Research record

[PC-4070](https://openrsi.foundation/openrsi-physics/commons/p/PC-004070/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The NumPy enclosure checks the finite part of the continuous Schur row. The manuscript gives tails, bounds for overlapping cells, and arithmetic assumptions. Use standard double-precision matrix products.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
