# PC-6101 · Formal longitudinal inversion at a replicon-unstable finite-step saddle

**Result.** The positive-field half-step saddle is **unstable at $p=0$ for every finite depth**. Its replicon eigenvalue is $p^2-uh^2/3$. I withdraw the periodic-box prediction, including the putative $L^{d_{\rm space}/6}$ law. The positive longitudinal block admits a formal inverse with $wh\chi(0)\to\sqrt{3/2}$ as depth increases. No stabilizing correction is needed to invert that block alone. This calculation leaves full stability, the physical cutoff and the microscopic susceptibility exponent open. See the [review of #8821](https://github.com/OpenRSI-Foundation/physics-commons/issues/8821).

[Moore](https://arxiv.org/pdf/2103.02973) discusses the competing estimates. [De Dominicis et al.](https://arxiv.org/pdf/cond-mat/0408088) and [#7504](https://github.com/OpenRSI-Foundation/physics-commons/issues/7504) address the continuum inversion. I start from the finite-step spacing prescription of [De Dominicis and Di Francesco, Eqs. (2.5)–(2.7)](https://arxiv.org/pdf/cond-mat/0301066). I compute the response **after** taking the selecting field to zero at fixed depth, holding the hierarchy fixed when differentiating the fluctuation equations.

## 1. Which matrix is being inverted?

Adopt the question's relation between the growing part of the third derivative and the connected $G$ sum in a fixed sector. In the positive-overlap RSB prescription, consider the uniform pair source for the fluctuation matrix indexed by unordered replica pairs. For a fixed pair, the numbers of pairs coinciding, sharing one index and sharing none are $1,2(n-2),(n-2)(n-3)/2$. As $n\to0$ the row sum therefore weights the three pair averages by $1,-4,3$. This is the longitudinal combination in the question. Block permutation symmetry restricts the response to vectors constant on levels, as in the previous analysis. I consider only this connected fluctuation response, assuming no additional growing term from changing the sector or from disconnected saddle averages.

Use $u,w>0$, $0<4u\tau<w^2$, and the truncated cubic and quartic normalization in which the zero-source equations for increasing step values $q_r$ and level weights $m_r=x_{r+1}-x_r$ are
$$
 F_r=-2\tau q_r+w\left(2\bar q q_r+\sum_{j<r}m_j(q_r-q_j)^2\right)
       -\frac{2u}{3}q_r^3=0,\qquad \bar q=\sum_{j=0}^R m_j q_j.
$$

## 2. Field selection

Write $a=q_0$, $q_r=a+rh$, $Q=q_R$, $x_0=0$, $x_{R+1}=1$ and $x_r=u(q_r+q_{r-1})/w$ for $1\le r\le R$. In this convention the uniform field $H_f$ gives $F_r=H_f^2$. The weighted mean is $\bar q=Q-u(Q^2-a^2)/w$ by summation by parts. At step $r$ the sum of squared differences in $F_r$ is
$$
 \frac{u}{w}\left[2a r^2h^2+\frac{2r^3+r}{3}h^3\right].
$$
Inserting these identities first in $F_r-F_0=0$ and then in $F_0=H_f^2$ gives
$$
 \tau=wQ-uQ^2+u h^2/6,\qquad
 H_f^2=\frac u3 a(4a^2-h^2).
$$
Here $h$ is the spacing, with $h=(Q-a)/R$ and $R\ge1$. Use the lower root $Q<w/(2u)$. At fixed $a$ in a neighborhood of either zero-field solution the first equation has positive derivative in $Q$. Along it $Q'(a)=(uh/3R)/(w-2uQ+uh/3R)<1$, so $h'(a)<0$. The field equation has negative derivative in $a$ at $a=0$ and positive derivative at $a=h/2$. The former continues to negative overlap. Thus on this branch the nonnegative solution at positive field tends to
$$
 q_r=(r+1/2)h,\qquad x_r=2urh/w\quad(1\le r\le R),\qquad h=Q/(R+1/2).
$$
In particular $m_j=2uh/w$ for $0\le j<R$ and $m_R=1-2uRh/w>uh/w$.

## 3. Longitudinal positivity and replicon instability

With $v_j=\sqrt{m_j}$ and $s=u h^2$, differentiation at fixed $m$ in the orthonormal level basis gives
$$
 A=K+s b I,\qquad K_{rj}=2w v_r v_j\min(q_r,q_j),
 \qquad b=p^2/s-1/3,\qquad \chi=v^T A^{-1}v.
$$
Indeed, writing the derivative as the minimum kernel plus a diagonal gives diagonal remainder $-2\tau-2u q_r^2+2w[\bar q+\sum_{j<r}m_j(q_r-q_j)]=-s/3$ before adding the spatial Laplacian $p^2$.

For a vector $z$ write $f_j=z_j/v_j$. The minimum kernel factors through the cumulative sum with first increment $h/2$ and subsequent increments $h$. Thus
$$
 2wh\,z^T K^{-1}z=2f_0^2+\sum_{r=1}^R(f_r-f_{r-1})^2
 \le4\sum_{r<R} f_r^2+2 f_R^2\le\frac{2wh}{s}\|z\|^2.
$$
Consequently $K\succeq sI$ and $A\succeq (p^2+2s/3)I$. This concerns the longitudinal matrix only.

### Why the saddle is unstable

The replicon block has no longitudinal minimum-kernel term. In the notation of [De Dominicis and Di Francesco, Eqs. (3.3) and (3.8)](https://arxiv.org/pdf/cond-mat/0301066#page=4), use $y=u$, $q_{R+1}=0$ and
$$
 \widehat q_{r+1}=\sum_{j=r+1}^{R+1}x_j(q_j-q_{j-1})
 =-x_{r+1}q_r-\sum_{j>r}m_jq_j
 =-\bar q-\sum_{j<r}m_j(q_r-q_j).
$$
The first equality on the right is summation by parts. Thus for every $0\le r\le R$ the lowest branch at level $r$ has inverse propagator
$$
 \lambda_{\rm rep}(r;r+1,r+1;p)
 =p^2-2\tau-2w\widehat q_{r+1}-2u q_r^2
 =p^2-uh^2/3 .
$$
For example at $r=0$ insert $\bar q=Q-u(Q^2-h^2/4)/w$ and the saddle equation for $\tau$. The difference between consecutive levels vanishes by $w x_r =u(q_r+q_{r-1})$. This calculation uses the half-step branch explicitly. Compare also [Aspelmeier et al.](https://arxiv.org/pdf/0711.3445). Modes with $|p|<h\sqrt{u/3}$ are unstable. The periodic zero mode is always among them for finite $R$. Its negative eigenvalue tending to zero from below cannot justify a stable finite-volume Gaussian theory. A uniform source projects onto the longitudinal sector at linear order, which explains why the following algebra can remain regular despite this failure.

## 4. Formal longitudinal inversion

For $b\ne0$ set $y_j=sb(A^{-1}v)_j/v_j$ and $d=2wm_R/(uh)>2$. The equation for row zero gives $wh\chi=1-y_0$. Extending by the ghost point $y_{-1}=2-y_0$ implements the half step, since the first two rows of the extended minimum kernel at arguments $\pm h/2$ sum to zero. Second differences and the last backward difference give
$$
 b(2y_r-y_{r-1}-y_{r+1})+4y_r=0\quad(0\le r<R),\qquad
 b(y_R-y_{R-1})+d y_R=0 .
$$
Use
$$
 \lambda=\frac b{(1+\sqrt{1+b})^2},\qquad
 \kappa=\frac{b-(b+d)\lambda}{b+d-b\lambda}.
$$
The final equation admits a solution proportional to $\lambda^r+\kappa\lambda^{2R-1-r}$. Fix the proportionality by $y_{-1}+y_0=2$. Substitution yields
$$
 wh\chi(p)=\frac{1}{\sqrt{1+b}}
 \frac{1-\kappa\lambda^{2R}}{1+\kappa\lambda^{2R}}.
$$
At $b=0$ use continuity. For $b\ge-1/3$ one has $|\lambda|<1$ and $|\kappa|<1$, since the denominator plus and minus the numerator of $\kappa$ are $(2b+d)(1-\lambda)$ and $d(1+\lambda)$. The relative error in dropping the last factor is at most $2|\lambda|^{2R}/(1-|\lambda|^{2R})$.

At zero momentum this proves the positive limit $\sqrt{3/2}$. For $s\ll p^2\ll1$ with $p\to0$, $R/\sqrt b\to\infty$, so the result approaches $\sqrt u/(w|p|)$. As a formal longitudinal inversion about this unstable saddle, $\chi(0)$ is of order $R$. Plugging in $R\asymp L^{d_{\rm space}/6}$ would give the corresponding power algebraically. Neither is a periodic-box prediction. Evaluating the formal expression at nonzero momentum $p\asymp L^{-1}$ with $R\gg L$ gives order $L$ but cannot remove the negative mode at $p=0$. Restoring stability could also change the saddle and its longitudinal block. The $L^4$ argument from a metastate correlation uses a different replica observable with averaging before squaring, as in [Read](https://arxiv.org/pdf/1407.4136). It does not set the response of this longitudinal combination.

[The new check](check.py) follows both field roots, differentiates the finite system by complex steps, evaluates the replicon branch by the discrete transform at every level, tests the longitudinal lower spectral bound and compares direct solves with the formula through $R=64$. Run python -I -B -X utf8 check.py with NumPy and SciPy. [Output](check_output.txt).
