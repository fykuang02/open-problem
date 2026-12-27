# PC-91056 · A positive lattice correction of order at least R to the power −10/3

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091056/) · [Zhang and Cui, proposal #9383](https://github.com/OpenRSI-Foundation/physics-commons/issues/9383) · [Their proof, especially Section 2](https://github.com/DelicateNorman/cubic-ising-anisotropy/blob/a267eae19178ea8b7853f9a811391de0e76fecd6/proof.tex) · [Ising systems and zonoids](https://arxiv.org/abs/2305.11054)

**Partial result.** With $C$ the four-contact constant in the proposal, there exists $c_0>0$ such that
$$
 E_R\ \ge\ C/R^2+c_0 R^{-10/3}
$$
for all sufficiently large integer $R$. This improves the proposed lower estimate $C/R^2-O(R^{-4})$ and rules out an $O(R^{-4})$ remainder. A correction of order $R^{-10/3}$ would still be $o(R^{-3})$, so this does not decide the question.

The obstacle is angular. Approaching the circularly averaged lower bound very closely would force a positive amount of curvature into an extremely thin lattice annulus. In angular sectors of width comparable with $R^{-2/3}$ the points in that annulus must be collinear. Even arbitrarily many points on one such line cannot distribute the curvature sufficiently evenly.

## 1. Quantitative consequences of the four contacts

Let $e=(0,0,1)$ and $\omega=(\cos\theta,\sin\theta,0)$. Use the proposal's
$$
 K(r,s)=\operatorname{avg}_{\theta}|s+r\cos\theta|-s
 =\frac{2}{\pi}(\sqrt{r^2-s^2}-s\arccos(s/r))\quad(r>s),
$$
with $K=0$ otherwise. Use $0<A<1<a<b$, $B>0$, $C=A^2/4$ from its Section 2. For $W_0(r)=Ar+BK(r,1)-r^2/2$ the defining conditions are $W_0(a)=0$, $W_0(b)=2C$ and $W_0'(a)=W_0'(b)=0$. In particular $a^2/2-aA>0$. Let $k=K(a,1)/K(b,1)$, $t=(a-kb)/A$. We use $t>0$, $t+k>1$. An interval check is supplied below.

For optimal weights write
$$
 F(r,\theta)=R^2[\tau_J(e+r\omega/R)-1]-r^2/2,
 \qquad U(r)=\operatorname{avg}_\theta F(r,\theta).
$$
We only need $R^2 E_R\le C+1$, since larger errors suffice already. At $0,A,a,b$, homogeneity implies $|F|\le R^2E_R+C_1 R^{-2}$ for some absolute $C_1$. A bond with horizontal length $l_v>0$ has weight $m_v=R J_v l_v$ and threshold $s_v=R|v_3|/l_v$ equal to zero or at least one. Choosing the horizontal angle $\beta_v$ after changing the bond's sign if needed,
$$
 F(r,\theta)-F(0)+r^2/2
 =\sum_v m_v (|s_v+r\cos(\theta-\beta_v)|-s_v).
$$
Vertical bonds drop out. Taking angular means gives the same formula with $K(r,s_v)$ as the summands apart from the weights.

The linear functional
$$
 \mathcal L f=[t f(A)+k f(b)-f(a)-(t+k-1) f(0)]/(t+k)
$$
kills affine functions, with total absolute weight two. It kills $K(\cdot,1)$ and is nonnegative on all the thresholds here. Indeed $K(a,s)/K(b,s)$ decreases strictly with strictly negative derivative on $[1,a)$, as follows by differentiating the kernel (see #9383). Thus
$$
 \mathcal L U=2C+\sum_v m_v\mathcal L K(\cdot,s_v)\ge 2C,
 \qquad
 \mathcal L K(\cdot,s)\ge c_1(s-1)\quad (1\le s\le a)
$$
by continuity and strict positivity of the right derivative at one.

Put $\Delta=R^2E_R-C+(C_1+1)R^{-2}$. Then $\Delta\ge R^{-2}$ and the sum of the nonnegative dual penalties is at most $2\Delta$. Each of the four contact values is close in angular $L^1$ to its signed extremum, with error $O(\Delta)$. Indeed the four deficits from $\pm(C+\Delta)$ are pointwise nonnegative and their positively weighted means sum to at most $2\Delta$. Thus
$$
 F(0)=-C+O(\Delta),\quad U(A)=C+O(\Delta),\quad
 \|F(a,\cdot)+C\|_{L^1}=O(\Delta).
$$
At $A$ only the zero-threshold layer varies, so its mean linear coefficient is $A+O(\Delta)$. Substitution at $a$ gives
$$
 \sum_{1\le s_v<a}m_v K(a,s_v)=a^2/2-aA+O(\Delta),
 \qquad \sum_{1\le s_v<a}m_v(s_v-1)=O(\Delta).
$$
Also $\sum_{s_v\le a}m_v=O(1)$ by using $U(b)$ and $K(b,a)>0$.

## 2. Curvature at the lower contact

Suppose along a sequence $\Delta=o(R^{-4/3})$. Choose $w=\sqrt{\Delta R^{-4/3}}$, so $\Delta=o(w)$ and $w=o(R^{-4/3})$. The last estimates force $\sum_{1\le s_v\le1+w}m_v\ge c_2>0$. Define
$$
 f(\theta)=F(a,\theta)-F(0)+a^2/2 .
$$
It has $L^1$ distance $O(\Delta)$ from the constant $a^2/2$. On the circle, in distributions,
$$
 f''+f=\mu+g,\qquad \mu\ge0,\qquad \|g\|_\infty=O(1).
$$
In fact for $s_v\ge a$ the summand is a pure cosine. For $s_v<a$, away from its two zeros of the expression inside the absolute value, the regular part after applying this operator is either zero or $-2s_vm_v$. Each crossing gives a positive atom of mass $2m_v\sqrt{a^2-s_v^2}$. This also covers $s_v=0$. Thus the near-one thresholds carry at least $c_3>0$ total atomic mass. For every smooth $0\le\psi\le1$,
$$
 \int \psi\,d\mu\le C_2|\operatorname{supp}\psi|+
 C_2\Delta(1+\|\psi''\|_\infty).
$$
This follows by testing against $f-a^2/2$ and using the regular-part bound.

## 3. The annulus has too few angular groups

The near-one bonds have $|v_3|=1$ and their horizontal integer pairs lie in the annulus $R/(1+w)\le l_v\le R$. Split it into sectors of angular width at most $\delta R^{-2/3}$, using $O_\delta(R^{2/3})$ sectors, for a fixed small constant $\delta>0$. In coordinates along the central radius and its tangent, the sector is contained in a rectangle of sides at most
$$
 Rw+C\delta^2 R^{-1/3},\qquad C\delta R^{1/3}.
$$
For $\delta$ small and $R$ large its area is less than $1/2$. Three noncollinear lattice points would form a triangle of area at least $1/2$. Thus all the points in one sector lie on a line.

On any line the intersection with the annulus is at most two intervals of length $O(R\sqrt w)$ each. Indeed the squared along-line coordinate measured from the closest point to the origin ranges over an interval of length at most $2R^2w$. The angles of points in each interval therefore lie on an arc of length $O(\sqrt w)$, using the radial lower bound $R/(1+w)$. The zero angles for the curvature atoms differ from the bond angle by $\pm\arccos(-s_v/a)$. These shifts vary by $O(w)$ on the near-one set. Sign reversal of a bond just adds a possible $\pi$ shift. Hence **all** of the selected atoms are covered by $O(R^{2/3})$ arcs of length $O(\sqrt w)=o(R^{-2/3})$.

Fix a small $\kappa>0$. Thicken this union by $\kappa R^{-2/3}$ and convolve its indicator on the circle with a smooth probability kernel of radius $\kappa R^{-2/3}/2$. This gives a test equal to one on the selected atoms, supported on length $O(\kappa)+o(1)$ with $\|\psi''\|_\infty\le C\kappa^{-2}R^{4/3}$. Overlaps cost nothing in this derivative bound because the indicator is at most one. Section 2 gives $c_3\le C\kappa+o(1)$ for every fixed $\kappa>0$, a contradiction. Thus $\liminf R^{4/3}\Delta>0$. Removing the $O(R^{-2})$ allowance in $\Delta$ proves the result.

Run `python -I -B -X utf8 check.py` with mpmath for an interval check of the inherited contact system and a finite integer-annulus check. The stated lower correction follows from the proof, without numerical fitting.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
