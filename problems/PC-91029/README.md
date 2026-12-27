# PC-91029 · An explicit linear box for all finite Ising ring optima

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091029/). Both suprema are maxima at every finite size. Put $T=2n\log 2+3$. For either optimization, every maximizing Hamiltonian satisfies
$$
 |h_i|<T,\qquad |J_i|<3T/4 .
$$
The bounds even apply to local maximizers. They reduce the search to compact boxes without an assumed bound on the original couplings. They do not prove equality at general size.

[Zhang and Cui, #9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177) prove eventual equality without an explicit size threshold. While preparing this note I found [Qian, #10058](https://github.com/OpenRSI-Foundation/physics-commons/issues/10058), which already proves three-spin equality, uniqueness and stability. The contribution claimed here is the **all-size box and attainment argument**. An independent calculation of the overlapping three-spin result is retained below for comparison only.

## 1. A one-sided test on excitation energies

Write $g=H-\min H$, $m=\mathbb E_p g$, $C=\mathrm{Var}_p(g)$ and $L=n\log 2$. Since $Z_g=\sum e^{-g}\ge1$, the entropy identity gives $m\le L$. Also $\Pr(g>s)\le\min(1,e^{L-s})$, so $\mathbb E g^2\le L^2+2(L+1)$ by integration. In particular
$$
 m+1+\sqrt{1+C}\le L+1+\sqrt{L^2+2L+3}<T.
$$
For a perturbation $H-\epsilon q$, differentiation at zero gives
$$
 C'(0)=\mathbb E_p\left[q\,\big((g-m)^2-2(g-m)-C\big)\right].
$$
Indeed the probability derivative contributes the centered square minus its mean, and differentiation of the energy adds the linear term. Consequently a nonnegative nonzero allowed penalty $q$ supported on $g\ge T$ can be reduced to **increase** capacity strictly. Additive constants in the perturbation do not matter.

## 2. Penalties from the wheel

Temporarily flip spins to make a ground configuration all plus. Write $y_i=\mathbf1_{\sigma_i\ne\sigma_{i+1}}$ and $x_i=\mathbf1_{\sigma_i=-1}$. These are the cut coordinates of the rim and spokes of a wheel with the center fixed, and $g$ is linear in them with zero constant. The wheel is planar, has no $K_5$ minor and every edge lies on a triangle. By [Barahona and Mahjoub, Corollary 3.10](https://www.lamsade.dauphine.fr/~mahjoub/Papers/BM86.pdf), the cut polytope is given by chordless-cycle inequalities. The active ones at the zero cut have exactly one designated edge on the cycle, whose coordinate is bounded by the sum of the others. Nonnegative coordinate bounds, if retained, also follow from the triangles.

The only chordless cycles are the spoke triangles and the rim, including when the rim itself is triangular. By polyhedral duality a linear functional minimized at zero is a nonnegative combination of active slacks. Equivalently, a separating direction would keep every active inequality feasible while decreasing the functional, and a short step preserves all inactive inequalities. Dividing slacks by two, the three triangle penalties on edge $i$ are exactly the indicators of each spin pair other than $(+,+)$. For example $(x_i+x_{i+1}-y_i)/2$ indicates $(-,-)$. The rim penalties are
$$
 f_j=\tfrac12\sum_i y_i-y_j .
$$
They are nonnegative integers because the number of changes is even. Each is nonzero somewhere for $n\ge3$. Two distinct indices obey $f_j+f_k=\sum_{i\ne j,k}y_i$. Subtract the smaller of their two coefficients from both and absorb the resulting multiple of this sum into pair indicators. Repeating leaves at most one rim penalty. Thus
$$
 g=\sum_i A_i(\sigma_i,\sigma_{i+1})+\lambda f_j,
 \quad A_i(+,+)=0,\quad A_i\ge0,\quad\lambda\ge0 .
$$

## 3. Uniform bounds including the homogeneous optimization

For arbitrary $B>0$ first restrict to energy span $\max H-\min H\le B$. This is compact in the stated field and bond coordinates because each coefficient is a nonconstant Walsh coefficient of a bounded $g$, and all these characters are distinct. A maximizing point exists.

If any table entry or $\lambda$ is at least $T$, take $q$ equal to its indicator or to $f_j$, respectively. The decomposition shows $g\ge T$ wherever $q>0$. Moreover a small positive step subtracting $\epsilon q$ keeps $g$ nonnegative, preserves the minimum zero and does not increase the span. Undo the flips to interpret this step in the original variables. In the homogeneous problem take the **cyclic average in the original variables** of this perturbation. Each translate satisfies the same inequalities since the original $g$ is invariant. The average is homogeneous up to a constant, nonzero, nonnegative and still supported on $g\ge T$. This contradicts optimality in either class.

It follows that $0\le A_i<T$ entrywise and $\lambda<T$. Every nonconstant two-spin Walsh coefficient of each table has absolute value less than $T/2$ by the two positive and two negative signs in the transform. There are two contributions to each field and one to each bond. The rim term contributes only to bonds and constants, with bond magnitude $\lambda/4$. Flips preserve absolute values. This proves the stated bounds independently of $B$, and the same improving directions exclude local maxima outside the bounds.

Every finite competitor belongs to some span ball. Each such ball has its optimum in the same closed parameter box, so the maximum over the box equals the unrestricted supremum. In fact it suffices to take $B=7nT/2$ by summing the bounds on fields and bonds. This gives a finite domain for rigorous finite-size comparison but leaves the optimization within that domain unresolved.

## Appendix · Independent three-site comparison

Here I recover $\mathcal C_3=\mathcal U_3$, with every maximizer equivalent by independent spin flips to $h_i=J_i=t>0$. Background on thermometers and information variance is in [Abiuso et al.](https://arxiv.org/abs/2211.01934) and [Reeb and Wolf](https://arxiv.org/abs/1304.0036).

### A. Closure and a numerical gap with rational checks

Write $s_i$ for the product of the three spins in configuration $i$. The six one- and two-spin functions span the Walsh characters other than the constant and this product. Thus the model is exactly the positive probability vectors satisfying $\sum_i s_i\log p_i=0$. On the closure the products of the four probabilities in the two classes are equal. A boundary point therefore has at most six nonzero entries. Information variance is continuous there using $0\log^2 0=0$.

The homogeneous point $t=1/2$ has logits $3,-1,-1,-1,0,0,0,0$. Its variance is
$$
 \frac{9e^3+3/e}{Z}-\left(\frac{3e^3-3/e}{Z}\right)^2>1.70,\qquad Z=e^3+3/e+4 .
$$
All decimal inequalities here can be checked by the [rational script](check.py).

No distribution on at most six points can reach 1.70. Indeed, maximize on the closed simplex and restrict to the actual positive support. Write $x_i=\log p_i-\sum_jp_j\log p_j$, $C=\sum_i p_i x_i^2$. Differentiating on the simplex gives the gradient $x_i^2+2x_i$ modulo a constant. At an unconstrained stationary point $x_i^2+2x_i=C$ since the weighted mean of this gradient is $C$. If $C\ge1.70$, the two roots are $H=-1+\sqrt{1+C}>.64$ and $L=-1-\sqrt{1+C}<-2.64$. At least one $x_i$ equals $H$, contradicting $\sum_i x_i e^{x_i}=0$ since $.64e^{.64}>5(2.64)e^{-2.64}$. This includes possible maxima on any proper face. Hence the ring maximum is attained in the positive model.

### B. A split between parity classes

At a ring maximum the constraint gradients are independent. The normalization multiplier is again $C$ because $\sum_i s_i=0$. Absorbing a common positive factor into a multiplier $\mu$ and exchanging the classes if necessary, we have
$$
 F(x_i)=\mu s_i,\qquad F(x)=e^x(x^2+2x-C),\qquad \mu\ge0 .
$$
Here $F'$ has zeros $b_\pm=-2\pm\sqrt{2+C}$, with $b_-<L<b_+<H$. In either class an entry at a root with $F'>0$ cannot be repeated. In fact the variation $dp_i=1,dp_j=-1$ at equal entries in the same class is tangent to both constraints. The second variation of the Lagrangian in this direction is $2(x_i^2+4x_i+2-C)/p_i$, with the same sign as $F'$. To see this, the variation of $\sum p\log p$ vanishes in that direction, and the log-constraint curvature contributes $2(x_i^2+2x_i-C)/p_i$. Positivity violates the second-order necessary condition.

If $\mu=0$, each class must have a high entry by the centering and equal log sums. If $\mu>0$, the positive-sign class must contain a root above $H$, since otherwise all its entries lie below $L$ while the other class lies strictly above $L$. Hence exactly one entry is above $H$, and three are below $L$.

In either case there is one high entry in the positive class and the three others are at most $L$. Consequently
$$
 0\le\mu\le F(b_-)=2(-1-b_-)e^{b_-}<.12 ,
$$
since $b_-<-3.9$. For the other class $F(.6)\le-.14 e^{.6}<-.12$. Thus its larger root is above $.6$. If present, the two high entries would contribute more than $1.2e^{.6}$ to the centered sum, whereas the three small entries of the first class and the three remaining entries of the second can offset at most $3(2.64)e^{-2.64}+3/e<1.2e^{.6}$. This excludes that root and also excludes $\mu=0$.

The negative class therefore has four identical entries. Below $L$ there are at most two roots of $F=\mu$, and the smaller one, when distinct, is on the increasing branch. It remains to exclude a *single* exceptionally small entry.

### C. Ruling out the far-left root

Write $x$ for the high value, $u$ for a repeated left value, $w\le u$ for the remaining left value, and $v$ for the common value in the other class. For distinct left roots $w<b_-<u<L<v$, and $4v=x+2u+w$.

First, $C<1.8$ by applying the unconstrained simplex argument on eight points, since $.67e^{.67}>7(2.67)e^{-2.67}$. Put $D=H-L\in(3.28,3.35)$ and $x=H+\delta$. Then $0<\delta<.03$ by $\mu=e^x\delta(D+\delta)<.12$. Set $a=L-u$, $b=L-w$, $t=v-L$. The root and product equations give
$$
 a(D+a)e^{-a}=b(D+b)e^{-b}=t(D-t)e^t,\qquad
 2a+b+4t=D+\delta<3.38 .
$$
Suppose $0<a<b$. The function $y(D+y)e^{-y}$ increases then decreases, peaking at a point in $(1,2)$. Thus $a$ is on the rising branch and $b$ on the falling branch. Integrating $1/y+1/(D+y)$ from $a$ to $b$ gives $b-a$. By convexity the value at the midpoint cannot exceed 1, so $a+b>2.5$, as $1/1.25+1/4.60>1$.

* If $a\le.2$, then $b>3.4$, since $.2(3.55)e^{-.2}<3.4(6.68)e^{-3.4}$.
* If $.2\le a\le.4$, then $b>2.7$ by $.4(3.75)e^{-.4}<2.7(5.98)e^{-2.7}$. Also $t>.1$ because $.2(3.48)e^{-.2}>.1(3.35)e^{.1}$. Thus $2a+b+4t>3.5$.
* If $a\ge.4$, then $t>.16$ by $.4(3.68)e^{-.4}>.16(3.35)e^{.16}$. Hence $2a+b+4t>2.5+.4+.64$.

Every case contradicts the product equation. All three left values are equal. Flip individual spins so the unique high configuration is all plus. The other configurations of its parity have two negative spins. The opposite class has common logit $(x+3u)/4$. Subtracting this common value gives precisely the homogeneous logits $6t',-2t',0$ with $t'=(x-u)/8$. This proves the assertion.

Run `python -I -B check.py` for the [arithmetic checks](check_output.txt). The analytical proof does not use a numerical search.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
