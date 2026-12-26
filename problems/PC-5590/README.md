# PC-5590 · What radial symmetry would force for two electrons

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005590/) · Partial result for $N=2$

Suppose a maximizer is radial about the origin. Write $\Lambda$ for the optimal ratio and set $C=4\Lambda/3$, $w=C\rho^{1/3}$. I prove the following restrictions.

* The continuous representative has support a closed ball of radius $R$ and is strictly positive throughout its interior.
* The center is a strict local **minimum**. With $w_0=w(0)>0$ and $A=(4w_0^3 R^4/3)^{1/4}$,
$$
w(r)=w_0+\frac{r}{R^2}+\frac{8A}{7R^3}r^{7/4}+o(r^{7/4}),
\qquad
w(R-h)=\frac h{R^2}+o(h).
$$
  Thus radial nonincreasing maximizers are impossible.
* Modulo dilation, any two radial maximizers with the same value of $s^3\rho(s)$ coincide, where $s$ encloses one electron. This reduces possible radial nonuniqueness to one scalar.

I use compactness of the support from [Di Marino and Lelotte](https://arxiv.org/pdf/2607.11440) and attainment from [Rosenzweig, Theorem 1.1 and §7.2](https://arxiv.org/pdf/2608.17155). Neither radiality itself nor uniqueness of the scalar is established here.

## 1. A transport variation including possible gaps

Put $M(r)=4\pi\int_0^r \rho(t)t^2dt$, let $r(m)$ be its left quantile for $0<m<2$, and take $s=r(1)$. For positive mass points the partner radius is $f(r)=r(2-M(r))$. Newton's theorem and the radial two-body transport formula give

$$
U=\int_0^2\frac{m}{r(m)}\,dm,\qquad
V_2=\int_0^1\frac{dm}{r(m)+r(2-m)}.
$$

For the second identity see [Cotar, Friesecke and Klüppelberg, §4.2](https://arxiv.org/pdf/1104.0603). Indeed, antipodal directions minimize the cost at fixed radii and realize the marginals by choosing a uniform axis. The cost $(u+v+\varepsilon)^{-1}$ has positive mixed derivative. Its expectation is minimized by minimizing all simultaneous upper-tail probabilities, by integrating the mixed derivative over $[0,u]\times[0,v]$ and dropping fixed marginal terms. Opposite quantiles realize the simultaneous lower bounds. Now take $\varepsilon\downarrow0$.

For a smooth compactly supported $\xi$ on $(0,\infty)$, send $r$ to $r+t\xi(r)$. Small perturbations of either sign preserve order, so both quantiles follow this flow exactly. Differentiating $U-V_2$ gives

$$
\int_0^\infty \rho(r) F(r)\xi(r)\,4\pi r^2 dr,
\qquad F(r)=-\frac{M(r)}{r^2}+\frac{1}{(r+f(r))^2}.
$$

Only values with $\rho>0$ matter. Differentiation is dominated since displacements avoid the origin. By the Jacobian formula the derivative of $\int\rho^{4/3}$ equals $-\frac13\int \rho^{4/3}(r)(4\pi r^2\xi(r))'dr$. Stationarity yields on the open half-line

$$
\frac{\Lambda}{3}(\rho^{4/3})'=\rho F.
\tag{1}
$$

The right side is locally integrable. Thus $\rho^{4/3}$ has a locally absolutely continuous representative, and $w$ is continuous. In each positive interval $w'=F$ almost everywhere. Since $|F|\le 2/r^2$, $w$ is locally Lipschitz also across zeros, by bounding distances to the endpoint zeros of any intervening intervals. Its derivative vanishes almost everywhere on the zero set. This argument does not require Euler equations on the vacuum or differentiability of the optimal plan with respect to added mass.

## 2. Excluding holes and a vanishing center

At $r>s$ the derivative on positive intervals is strictly negative, since $M\ge1$ and $f>0$ in their interior. Thus $w$ is nonincreasing there. There is one unit of mass beyond $s$, so $w(s)>0$ and $w>0$ on $[s,R)$ for some finite $R$.

For $0<r<s$, the partner radius is at least $s$. Suppose $w(r_0)=0$ there. If $M(r_0)\ge1/4$ then beyond $r_0$ up to $s$,

$$
w'\le0,\qquad -\frac1{4r^2}+\frac1{(r+s)^2}\le0
$$

on the positive intervals, and $w(s)>0$ is impossible. Otherwise at least $3/4$ of a unit of mass must be added. Integrating $w'\le(r+s)^{-2}$ from $r_0$ gives $w(r)\le r/[s(r+s)]$. Consequently

$$
\frac34\le M(s)-M(r_0)
\le \frac{4\pi}{C^3}\int_0^1\frac{t^5}{(1+t)^3}dt
\le\frac{4\pi}{36 C^3}.
\tag{2}
$$

Here $(1+t)^3\ge 8t^{3/2}$. For the uniform ball of radius one and mass two, $U=12/5$, and independent particles give $V_2\le6/5$. Its denominator is $2(3/(2\pi))^{1/3}$. Hence $C^3\ge(4/5)^3(2\pi/3)$ and the last expression in (2) is at most $125/384<3/4$. This excludes every interior zero at positive radius.

At zero, Hölder first gives $M(r)=O(r^{3/4})$. Integration of the derivative bound $|w'|\le M/r^2+1/s^2$ then gives $w(r)=O(1+r^{-1/4})$, hence $M(r)=O(r^{9/4})$. Now $w'$ is bounded near zero. A zero limit would allow (2) with $r_0=0$, again impossible.

## 3. Coupled edges and uniqueness for a fixed median datum

The inverse mass function is now continuous all the way to the endpoint values $0,R$. Therefore $f$ decreases continuously, and $w'=F$ pointwise on $(0,R)$. We obtain $w'(0+)=1/R^2$ and $w'(R-)=-1/R^2$. In particular

$$
2-M(R-h)\sim \frac{\pi}{C^3 R^4}h^4,\qquad
M(r)\sim \frac{4\pi w_0^3}{3C^3}r^3.
$$

As $2-M(f(r))=M(r)$, this gives $R-f(r)\sim A r^{3/4}$. Substitution in (1) yields $w'=R^{-2}+2A R^{-3}r^{3/4}+o(r^{3/4})$, since $M/r^2=O(r)$. Integration gives the announced fractional term.

Finally normalize $s=1$ by dilation and let $r_-=r(m)$, $r_+=r(2-m)$, $w_\pm=w(r_\pm)$ for $0<m\le1$. With $\sigma_-=1,\ \sigma_+=-1,\ m_-=m,\ m_+=2-m$ the equations are

$$
r_i'=\frac{\sigma_i C^3}{4\pi r_i^2 w_i^3},\qquad
w_i'=r_i'\left(-\frac{m_i}{r_i^2}+\frac1{(r_-+r_+)^2}\right).
$$

These equations are smooth in the strictly positive region. The initial radii at $m=1$ both equal one and the two initial values of $w$ both equal $C(s^3\rho(s))^{1/3}$ in terms of the original density. Since $C$ is common to all maximizers, initial-value uniqueness on every compact subinterval ending at one proves the claim.

[Check](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` to test the mass contradiction, edge coefficients and the transport signs on a nonstationary trial density.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
