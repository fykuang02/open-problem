# Strict single-peak transport at large barrier height

Partial result for [PC-91246](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147). We use the orientation, stationary equations, scalar current identity and spatial modes of [Zhang and Cui, pinned proposal note](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md).

**Theorem.** Fix $0<a<1/2$ and $b=1-a$. For some $H_0(a)<\infty$, every $H\ge H_0(a)$ has a positive current with exactly one critical point over *all* positive switching rates. The maximum is nondegenerate, the derivative is positive to its left and negative to its right. The threshold can be chosen uniformly on any compact subset of $(0,1/2)$.

The proposal proves eventual uniqueness of the global maximizer, leaving open possible small secondary peaks. We exclude them by retaining the attenuation of the slow spatial modes in the derivative estimates. At extremely fast switching the two attenuations nearly coincide. It is essential to differentiate their difference before comparing errors. The weak-potential analysis in [#12148](https://github.com/OpenRSI-Foundation/physics-commons/issues/12148) concerns a different height range. We give no explicit bound on $H_0$ or coverage of all intermediate heights.

## 1. Bounded switching rates, including zero

The period and diffusion coefficient are one. The potential rises linearly from $0$ at the origin to $H$ at $a$ and falls linearly back to $0$ at $1$. Write $w=\sqrt f$ for the square root of the common switching rate. Conditional densities $u,v$ in the ON and OFF states have unit mass. With $j=2J$ the stationary equations read
$$
 u'+V'u=-j-v',\qquad v''=f(v-u).
$$
The matching data are continuous $u,v,v'$. Periodicity gives the same mass for $u$ and $v$ by integration.

Here is a version of the compact-rate argument in the proposal that includes $f=0$. Let $W_\pm=e^{\pm V}/\int e^{\pm V}$. The periodic Green function for the second equation gives $v'=-f h_f*u$, where
$$
 h_f(x)=\frac{\sinh(w(1/2-x))}{2\sinh(w/2)},\qquad 0<x<1.
$$
Extend the kernel periodically. Multiplication of the first equation by $e^V$ and integration give $j=fL_fu$ with $L_fg=\int W_+(x)(h_f*g)(x)\,dx$. The kernel has a removable singularity at $f=0$, where its value is $1/2-x$. It is bounded and analytic in $f$ as an $L^\infty$ kernel on a complex neighborhood of any fixed $[0,F]$.

For $x<a$ set $Rg(x)=-\int_0^x e^{-H(x-y)/a}g(y)\,dy$ and for $x>a$ set $Rg(x)=\int_x^1 e^{-H(y-x)/b}g(y)\,dy$. Integrating the first equation and enforcing unit mass gives
$$
 u=W_- + f P R (L_fu-h_f*u),\qquad Pg=g-W_-\int g.
$$
On $L^1$, $\|R\|\le 1/H$ and $\|P\|\le 2$. The inverse by geometric series therefore gives $u=W_-+O(1/H)$ on the same neighborhood, shrinking it if necessary. The two weights $W_+,W_-$ concentrate at $a,0$ with expected circular distance $O(1/H)$. The kernel is uniformly Lipschitz near their fixed separation and bounded elsewhere. Thus $L_f W_-=h_f(a)+O(1/H)$, uniformly also for shapes in a compact subinterval. Cauchy estimates yield convergence with two rate derivatives on $[0,F]$ to
$$
 J_\infty(f)=\frac{f}{4}\frac{\sinh((1/2-a)w)}{\sinh(w/2)}.
$$
Its slope at zero is $(1-2a)/4$. With $g(x)=x\coth x$, its log derivative in $\log w$ is $2+g((1/2-a)w)-g(w/2)$. This decreases from $2$ to $-\infty$ with strictly negative derivative in $w$, since $g'>0$ and $g''=2(g-1)/\sinh^2 x>0$. The maximum is simple as a critical point. Compact convergence gives the claimed strict signs and uniqueness on any sufficiently large fixed rate interval starting at zero. In particular $J(0)=0$ by continuation.

It remains to prove $J_f<0$ along every sequence with $H,w\to\infty$. All rate derivatives below hold $H$ and the shape fixed. For uniformity in shape we may pass to a subsequence with limiting shape in the given compact subset.

## 2. Exact matching in six spatial modes

Set $t=H/w$. For each branch length $\ell=a,b$, let $-s_\ell,-r_\ell,p_\ell$ be the three roots of
$$
 x^3+F_\ell x^2-2x-F_\ell=0,\qquad F_\ell=t/\ell.
$$
Here $s_\ell>\sqrt2$, $0<r_\ell<1$, $1<p_\ell<\sqrt2$ by direct signs. The physical exponents in the original coordinate are $w x_i$ with
$$
 (x_1,x_2,x_3,x_4,x_5,x_6)=(-s_a,-r_a,r_b,s_b,p_a,-p_b).
$$
Use $\ell_i=a$ for $i=1,2,5$ and $\ell_i=b$ for $i=3,4,6$. Write $E_i=\exp(-w\ell_i|x_i|)$ and $T(x)=(1,x,x^2)^\top$. The matching vector $(v,v'/w,v''/w^2)$ determines $(v,v',u)$ because $u=v-v''/w^2$. Each homogeneous mode thus has matching vector proportional to $T(x_i)$, with the above cubic coming from substitution in the first stationary equation. A constant particular solution has $u=v=-ak$ on the short branch and $u=v=bk$ on the long one, with $k=j/H$ before mass normalization.

Anchor each homogeneous mode at its larger endpoint in absolute value. Modes $1,2,3,4$ are anchored at the minimum, $5,6$ at the maximum. Write their coefficients for $v$ as $\sigma_i c_i$ where $\sigma_i=+1$ on the short branch and $-1$ on the long one. Matching short minus long at the minimum and maximum gives
$$
 \sum_{i=1}^4 T(x_i)c_i+\sum_{i=5}^6 T(x_i) E_i c_i=kT(0),
 \qquad
 \sum_{i=1}^4 T(x_i) E_i c_i+\sum_{i=5}^6 T(x_i)c_i=kT(0).       \tag{1}
$$
We set $c_2=1$. The regimes below justify this choice by invertibility and positive mass. The mass and physical current are
$$
 M=(b-a)k+\sum_{i=1}^6\frac{\sigma_i c_i(1-E_i)}{w|x_i|},
 \qquad J=\frac{H k}{2M}.                                         \tag{2}
$$
These follow by integrating $v$ and scaling the stationary solution. In each regime the system with $c_2$ specified is invertible, so the solution of mass one is unique. The matching equations already guarantee the two masses coincide.

Projecting the second equation of (1) by the functional $T(x)\mapsto L(x)=(1-x/x_5)(1-x/x_6)$ gives
$$
 k=\sum_{i=1}^4 c_i E_i L(x_i).                                     \tag{3}
$$
The other two projections onto the Lagrange basis of $0,x_5,x_6$ give $c_5,c_6$ as linear combinations of $c_i E_i$ for $i\le4$, with a minus sign. Each weight is a quadratic in $x_i$ with coefficients bounded as long as the three interpolation nodes stay separated.

For the slow modes put
$$
 G_\ell(t)=\frac{\ell r_\ell}{t}=\frac{1-r_\ell^2}{2-r_\ell^2},
 \qquad E_2=e^{-H G_a(t)},\quad E_3=e^{-H G_b(t)}.
$$
Indeed $F_\ell=r_\ell+r_\ell/(1-r_\ell^2)$ is strictly increasing in $r_\ell$. Hence $G_a<G_b<1/2$ and $G_\ell'(t)<0$. The fast mode exponents $w\ell_i|x_i|$ for $i=1,4,5,6$ are larger than $wa$, which itself exceeds $w a r_a$.

## 3. Comparable height and square root of rate

Suppose $t$ stays in a compact subinterval of $(0,\infty)$. With all $E_i$ set to zero the maximum equation gives $k=c_5=c_6=0$, and the minimum equation determines $c_1,c_3,c_4$ by the distinct nodes $x_1,x_3,x_4$. This system is uniformly invertible. The coefficients are analytic functions of the attenuations and $t$ near this limit. All $E_i$ except $E_2$ are exponentially small relative to $E_2$ because their exponents exceed its exponent by at least $cH$ for some $c>0$. A $t$ derivative costs at most a factor $O(H)$ on these exponentials. Thus
$$
 k=E_2\bigl(L(x_2)+O(e^{-cH})\bigr),\qquad
 wM=B(t)+O(e^{-cH}),
$$
where the estimates hold also through one $t$ derivative after decreasing $c$. Here $L(x_2)>0$ and $B(t)>0$. For the latter, the zero-attenuation vector satisfies $c_i=C/\prod_{j\le4,\,j\ne i}(x_i-x_j)$ for $i\le4$, by Vandermonde interpolation, with $C>0$ chosen by $c_2=1$. Thus $c_1<0$, $c_3<0$, $c_4>0$. More directly the leading mass equals
$$
 B(t)=-\sum_{i=1}^4 c_i/x_i=\frac{C}{\prod_{i=1}^4 x_i}>0
$$
by partial fractions at zero, using $\sigma_i/|x_i|=-1/x_i$ for $i\le4$. It follows that $\partial_t\log J=-H G_a'(t)+O(1)>0$, hence $J_f<0$.

## 4. Heights large compared with the square root of rate

Let $z=1/t=w/H\to0$, with $w\to\infty$. Differentiate using $D=w\partial_w$ at fixed $H$, so $Dz=z$. The cubic, or the implicit function theorem at its rescaled simple roots, gives
$$
 r_\ell=1-\ell z/2+O(z^2),\quad
 p_\ell=1+\ell z/2+O(z^2),\quad
 z s_\ell=1/\ell+O(z^2).
$$
All three displayed quantities are analytic at zero. In particular
$$
 L(x_2)/z=1+O(z),\qquad L(x_3)/z=1+O(z).
$$
The two branch lengths sum to one, $a+b=1$, which accounts for these leading constants.

Replace $c_1,c_4,k$ by $z d_1,z d_4,z K$ and multiply the third row of the minimum equation by $z$. At zero attenuations, the limiting coefficient matrix in this equation for $d_1,c_3,d_4$ has columns
$$
 (0,-1/a,1/a^2)^\top,\quad (1,1,0)^\top,\quad (0,1/b,1/b^2)^\top .
$$
It is invertible and the limiting $c_3$ is $-1$. Use (3) divided by $z$ and the other two maximum projections as the remaining equations. The coefficients of $d_1,d_4$ there are at worst $O(z^{-2}E_1)$ and $O(z^{-2}E_4)$, respectively. These are harmless even when $z$ is arbitrarily small relative to $1/w$. Indeed $E_1,E_4\le e^{-cH}$, $z^{-1}=H/w\le H$ eventually, and $D$ applied to their exponents costs at most $O(H)$. The other maximum coefficients use the bounded slow-mode weights just computed and bounded projections for modes $5,6$.

Consequently the system tends to an invertible limit: $K,c_5,c_6$ are zero at zero attenuations. The coefficients and their $D$ derivatives stay bounded and the derivatives of the matrix entries tend to zero. To see this last assertion, the remaining attenuations have exponents at least $c w$ and their logarithmic derivatives are $O(w)$, and unattenuated entries are analytic in $z$. The same limits and derivative bounds hold for the solution by differentiating the inverse.

In (3), $E_3/E_2\le e^{-c w}$ since $b>a$. The fast ratios $E_1/E_2,E_4/E_2$ are bounded by $e^{-cH}$ for small enough $z$. This gives
$$
 K/E_2=1+o(1),\qquad wM=2+o(1).
$$
Both errors are $o(1)$ after applying $D$ as well. For the mass, the particular term is $(b-a)w z K=O(w e^{-cw})$, while the bottom modes $1,4$ contribute $O(z^2)$ and $c_5,c_6\to0$. Therefore
$$
 D\log J=2-a w(r_a+z\,\partial_z r_a)+o(1)<0,
$$
as required. This covers the range in which $w$ could diverge much more slowly than $H$.

## 5. Extremely fast switching and the near cancellation

Now $t\to0$. Use $q=t^2=H^2/f$ and differentiate in $q$ at fixed $H$. At zero the two slow roots vanish, yet the three bottom nodes $x_1,x_3,x_4$ tend to $-\sqrt2,0,\sqrt2$ and the three top nodes $0,x_5,x_6$ to $0,\sqrt2,-\sqrt2$. Each triple stays separated. With attenuations treated as independent parameters, (1) has a bounded analytic inverse near $t=0,E=0$, by the zero-attenuation argument in Section 3. The roots are analytic in $t$ and the slow roots are odd.

Write $A=E_2$, $B=E_3$. The exact slow attenuation functions have
$$
 G_\ell=\frac12-\frac{q}{16\ell^2}+O(q^2),\qquad
 A_q=H\alpha_a A,\quad B_q=H\alpha_b B,\qquad
 \alpha_\ell=-\partial_q G_\ell.
$$
Thus $0<B<A\le e^{-cH}$ and $\alpha_a-\alpha_b\ge c_0>0$ for $t$ small, because $a<b$.

**Removing fast attenuations.** In this section we may first set $E_1,E_4,E_5,E_6$ equal to zero in (1)–(2). For $k$, $HM$ and their first $q$ derivatives, the absolute error is $O(e^{-cH/t})$ with a possibly smaller $c>0$. Indeed each removed attenuation is at most $e^{-c' H/t}$, and its derivative costs $O(H/t^3)$. The inverse and its partial derivatives are bounded in the independent variables. The factors $t/|x_i|$ in $HM$ extend analytically from the right at zero, and the term $H(b-a)k$ costs one extra factor $H$. All resulting powers of $H$ and $1/t$ are absorbed by decreasing the exponential constant.

**Slow attenuation calculation.** Let $P_3$ be the Lagrange polynomial of the node $x_3$ among $x_1,x_3,x_4$. Project the minimum equation of (1) to get
$$
 c_3=-P_3(x_2)+kP_3(0).
$$
Substitution into (3) gives the exact expression in the reduced system
$$
 k=\frac{A L(x_2)-B L(x_3)P_3(x_2)}
          {1-B L(x_3)P_3(0)} .                                      \tag{4}
$$
Each of $L(x_2),L(x_3),P_3(x_2),P_3(0)$ is $1+O(t^2)$ with bounded $q$ derivative. For $L$ this follows from $x_5+x_6=O(t)$, the nonvanishing product $x_5x_6$ and $x_2,x_3=O(t)$. For $P_3$ use
$$
 P_3(y)=\frac{(y-x_1)(y-x_4)}{(x_3-x_1)(x_3-x_4)},\qquad x_1+x_4=O(t).
$$
The absence of any term linear in $t$ is necessary here. Analyticity in $t$ then bounds the first $q$ derivative.

The numerator in (4) has size $O(A)$. Its derivative is
$$
 H(\alpha_a A-\alpha_b B)+O((1+Hq)A)\ \ge\
 c_0 H A-O((1+Hq)A).
$$
The derivative of the denominator is $O(HB)$ and the denominator tends to one. The discarded fast errors are $o(A)$ even after differentiation. We conclude $|k|=O(A)$ and $k_q\ge c_1 HA$ along any such sequence for some $c_1>0$.

**Normalization.** In the reduced system $c_3=-1+O(q+A)$ and $\partial_q c_3=O(1+HA)$. The two remaining bottom coefficients follow by projecting the minimum equation to the other nodes. The corresponding polynomials $P_i$ for $i=1,4$ have $P_i(x_2),P_i(0)=O(t)$, so $c_i=t$ times analytic functions of $(t,A,B)$. The top Lagrange projections for $c_5,c_6$ vanish at zero and are evaluated at $x_2,x_3=O(t)$, giving the same factor $t$. Thus all four fast-mode mass terms in $HM$ are $q$ times bounded analytic functions of $(t,A,B)$. Their total $q$ derivative is $O(1+qHA)$ since $q\,\partial_q t=t/2$. The slow mass factors $t/r_\ell=2\ell+O(q)$ are analytic in $q$. Including the particular term and restoring the fast attenuations yields
$$
 HM=2+O(q+HA),\qquad (HM)_q=O(1+H^2 A).
$$
In particular $M>0$, and $k_q(HM)-k(HM)_q>0$ since $A(1+H^2 A)=o(HA)$. Equation (2) gives $J_q>0$ and therefore $J_f<0$. For each fixed sufficiently large $H$, (4) also gives $k\to0$ as $q\downarrow0$ because $A,B\to e^{-H/2}$, while $HM$ stays bounded away from zero. Thus $J$ tends to zero at infinite switching.

## 6. Conclusion

Any sequence of extra stationary points with heights tending to infinity has either a bounded subsequence of rates, excluded by Section 1, or a subsequence with $w\to\infty$. In the latter subsequence pass again so that $H/w$ tends to zero, a positive finite value, or infinity. Sections 3–5 force negative rate derivative in each case. This proves eventual uniqueness, strict derivative signs and nondegeneracy. Positivity follows from the two zero endpoint limits. All strict separations used above are uniform on compact subintervals of the shape range, proving the stated uniformity.

## Reproduction

Run `python -B -I -X utf8 check.py` with Python 3.14 and mpmath 1.3.0. The [finite checks](check.py) compare current and rate derivative with an independently propagated first-order system, test (4) in the near-cancellation regime and examine the normalization in the small-$z$ regime. These computations check signs and scalings at selected inputs. The proof uses no numerical extrapolation. See [output](check_output.txt) and [work log](log.md).
