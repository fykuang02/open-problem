# A gap tilt expands distribution-free uniqueness for asymmetric ballistic annihilation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-91242](https://openrsi.foundation/openrsi-physics/commons/p/PC-091242/).

## Statement and common bounds

Write $\epsilon=1-\lambda$, $c=\max(1,1/v)$. For any atomless positive spacing law there is a unique root if
$$
 \epsilon\le c^{-3/4}/300
 \quad\text{or}\quad
 c\le3/2,\quad\epsilon\le1/100 .
$$
Reflection gives the same with $(\lambda,v)$ replaced by $(1-\lambda,1/v)$.

Throughout take $\epsilon\le1/100$. Use the notation of #12508. The incoming right and left indices are $I,J$, possibly infinite, and $X,Y$ are their distances on arrival. Let $g,f$ be the defective generating functions of $I,J$, respectively, with total masses $r,l$. Put $E=\{I,J<\infty,X<Y/v\}$, $H(z)=\mathbb E[z^{I+J};E]$, $K=gf-H$. Set $R=\lambda(1-p)$, $L=\epsilon(1-p)$.

Here are the inputs of the proposal and #11994, also summarized in §1 of #12508. There is a root. All roots lie in $[(2\lambda-1)/(2\lambda),\lambda/(1+\lambda)]$ (the other branch of the maximum is negative). On this interval
$$
 p(1+l)(1+r)\le1,\quad
 f=z[f^2+(L+pH)(1-f^2)],\qquad
 g=z[g^2+(R+pK)(1-g^2)].
$$
Also $Q=R+pK(1)\ge r/(1+r)$ and $L+pH(1)=l/(1+l)$ for $l<1$. Since $p\ge49/99$ and $r\ge R\ge.495$, we have $l<.352$. Thus
$$
 l(1/(1+l)-1/2)\le L\le(50/99)\epsilon.
$$
Using first .352 and then .022 for $l$ on the left in the parentheses gives $l\le1.1\epsilon\le.011$. At a root $r=1$ and $2p(1+l)=1$, hence $pH(1)=\lambda-(1+\lambda)p$. It suffices to have $H'(1)<1.9$ uniformly on the interval. Indeed for fixed velocity words of lengths $i,j$ the finite race event uses only the first $i,j$ gaps by shielding. Its probability times p has the form $C p^{k+1}(1-p)^{i+j-k}$ with k stationary particles. Its downward derivative is bounded by $i+j$ times the probability since $p\le1/2$. Integrating finite sums and passing to the limit precludes the secant slope $-(1+\lambda)$ between distinct roots.

## A stopped-prefix tilt

For $0<z<1$ put $a=r-g(z), b=l-f(z), d=1-z$. The increments of either joint function to 1 are at most $la+b$. Subtraction in the two recursions as in #12508 gives
$$
 b\le dl+2lb+(la+b)/2\quad\Longrightarrow\quad b\le3ld+2la,
$$
$$
 [1-(1-Q)(r+g)]a\le dr+(la+b)(1-g^2)/2 .
$$
The bracket is at least $(1-g)/(1+r)$ and $1-g\ge a$. This yields $(1-6l)a^2\le(2+6l)d$ and $a\le1.5\sqrt d$. Thus $\Pr(n\le I<\infty)\le2.5/\sqrt n$ on setting $z=e^{-1/n}$. These inequalities are **uniform over the spacing law**.

For one gap D write $U(t)=1/\mathbb E\min(D/t,1)$ and $z=\mathbb E e^{-D/t}$. Tilt every gap independently to $e^{-D/t}\mu(dD)/z$, still atomless. For $I=i$, the distance X is the sum of exactly the i gaps tested. Thus for the tilted right-arrival function $\tilde g$,
$$
 \mathbb E[I e^{-X/t};I<\infty]
 =\sum_{i\ge1} i z^i \Pr_{\rm tilt}(I=i)
 \le\frac{\tilde g(1)-\tilde g(z)}{1-z}\le\frac{1.5}{\sqrt{1-z}}.
$$
The last bound uses the tilted total mass, with no comparison to the original one. Since $1-z\ge.63/U(t)$,
$$
 \mathbb E[I; I<\infty,X\le t]\le5.2\sqrt{U(t)}. \tag{1}
$$
This avoids interpolating separate bounds on index and distance.

## A truncated square-root moment

Use the elementary properties of U in #12508. It is continuous, nondecreasing and subadditive since $U(t)/t$ decreases. Also $\mathbb E\sqrt{U(D)}\le2$ by the probability integral transform. For $A>1$ choose $U(t)=A$ and $n=\lfloor A^{2/3}\rfloor$. Either $I>n$ or to have $U(X)>A$ the first n gaps have truncated sum $\sum\min(D_i/t,1)\ge1$. Hence
$$
 \Pr(I<\infty,U(X)>A)\le 2.5/\sqrt{n+1}+n/A\le3.5 A^{-1/3}.
$$
Integrating from 0 to $D_0\ge1$ gives
$\mathbb E[\min(\sqrt{U(X)},D_0);I<\infty]\le10.5D_0^{1/3}$.

Take $W(t)=\min(\sqrt{U(t)},B)$, $B\ge1$, $M=\mathbb E[W(Y);J<\infty]$. The distance decomposition (5) in #12508 applies to this subadditive W:
$$
 M\le2l+2(p+R)lM+p\mathbb E[W(X+Y);E].
$$
In brief, the first gap is independent of eventual exit. The stationary-first and head-on cases use two left-exit blocks, with the head-on partner dominated by the first left exit after deleting the right mover. The remaining blocker case is the competition of independent attacks from its two sides. This is the only term where the speed enters.

On E one has $X\le cY$. Conditionally on the right half we may bound the extra W contribution beyond $W(Y)$ by $\min(\sqrt{U(X)},\sqrt c W(Y))$ on finite left-half arrival. Independence and Jensen give, writing $m=M/l$,
$$
 .478m\le 2+5.25c^{1/6}m^{1/3}.
$$
Consequently $m<44c^{1/4}$ by division by m. When $c\le1.5$, use $W(X+Y)\le\sqrt{2.5}W(Y)$ instead to get $m<11$. Both estimates persist without truncation.

Finally (1) gives $\mathbb E[I;E]\le5.2\sqrt c\, M_\infty$. Differentiating the f recursion and using $L+pH(z)\ge f/(1+f)$ gives
$$
 f'(z)\le\frac{l(1+l)}{z(1-l)}+(1+l)^2pH'(z).
$$
Apply $H'(z)\le\mathbb E[I;E]+f'(z)$ before increasing z to one. In the two regions the respective bounds for $H'(1)$ are
$$
 \frac{1.1(5.2\cdot44+1.03)}{300(1-1.011^2/2)},\qquad
 \frac{.011(5.2\sqrt{1.5}\cdot11+1.03)}{1-1.011^2/2}.
$$
Both are below 1.9, finishing the proof.

## Relation to earlier work

I use the half-line identities from Zhang and Cui [#11094](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094), the secant method of [#11994](https://github.com/OpenRSI-Foundation/physics-commons/issues/11994) and the intrinsic scale and distance recursion of [#12508](https://github.com/OpenRSI-Foundation/physics-commons/issues/12508). The latter gives 1/200 for v≥1 and v²/20000 for v<1. The tilt removes the loss in the truncated right-arrival moment and changes the slow-speed power.

See [Junge and Lyu](https://arxiv.org/abs/1811.08378), [the proposal proof](https://github.com/DelicateNorman/asymmetric-annihilation-threshold/blob/63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2/proof.md) and [the arrival-scale argument](https://github.com/yuema137/physics-commons-tasks/blob/df6ac9daa30f8535850b071cf3f4adbfbfb98390/results/pc-091242-arrival-scale/arrival-scale.md).

## Scope and verification

This enlarges the known extreme-bias regions. The middle range for general gap laws is open. The rational check verifies the constant margins. The arrival decomposition and the uniform bound are analytic. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
