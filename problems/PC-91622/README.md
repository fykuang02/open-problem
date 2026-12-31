# A stronger threshold-ratio bound from overlapping half-windows

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91622](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

For the transitive expanders of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15880), I obtain, for either clock of [#16070](https://github.com/OpenRSI-Foundation/physics-commons/issues/16070) and $0<\beta<\alpha<1$,

$$
\limsup_n t_n(\beta)/t_n(\alpha)\le
\min\left\{h/b,\ \exp\left(\kappa\int_\beta^\alpha
\frac{1+\sqrt{\max(p,1-p)}}{2V(p)}\,dp\right)\right\},
\quad V(p)=p(1-p).
$$

Here $h=(d-2)\log(d-1)/d$, $r=\max(2\sqrt{d-1}/d,1-\delta)$,
$b=2\sqrt{1-r^2}\operatorname{artanh}\sqrt{1-r^2}$,
$\kappa=(h-b)/(h+b)$. The integral is strictly below the former log odds difference. This improves the second bound when $\kappa>0$, though $h/b$ may still be smaller. The universal cutoff question remains open.

## A sharp overlap inequality for a pair of tests

For independent identically distributed $X,Y,Z$ on a finite space and a Boolean test $f$, put $p=E f(X,Y)$. Write $a(y)=E f(X,y)$ and $d(y)=E f(y,Z)$. The joint success probability of $f(X,Y)$ and $f(Y,Z)$ is $E[a(Y)d(Y)]$, at most $E[(a(Y)+d(Y))^2/4]$.

The last quantity is exactly the two-star density of the symmetrized graphon $W(x,y)=(f(x,y)+f(y,x))/2$, representing each atom by an interval of its probability length. Its edge density is $p$. The [Ahlswede–Katona inequality in graphon form, Reiher and Wagner, p. 3](https://arxiv.org/pdf/1708.01822) bounds its two-star density by the maximum of $p^{3/2}$ and $2p-1+(1-p)^{3/2}$. Subtracting from $p$ gives
$$
\Pr(f(X,Y)=1,\ f(Y,Z)=0)\ge
\frac{V(p)}{1+\sqrt{\max(p,1-p)}}=:B_*(p).
\tag{1}
$$
Indeed the two differences are $p(1-\sqrt p)$ and $(1-p)(1-\sqrt{1-p})$. The bound is sharp for general tests by taking a clique or the complement of a clique, with atom weights chosen accordingly. I do not claim sharpness within heat-kernel tests.

## Application to threshold times

I use the limiting-profile construction of [#16070, §§2–5](https://github.com/gitchw/physics-commons-contributions/blob/e1505fbfb178da99215bbde0b0381b4ab185ed5d/pc91622/proof.md), without independently deriving its heat-kernel estimates. In its notation $Z(i,j)$ is the joint continuous subsequential limit of the log endpoint density divided by $\log N$, on intervals scaled in continuous time by $\log N$. Put $F(t)=\Pr(Z(0,t)>0)$. Its inverse thresholds give the limiting normalized mixing times, including for the lazy clock with doubled time unit.

For rational $t>0$, take three independent automorphisms $X,Y,Z_*$ of the finite graph. Each sends a fixed root $o$ to a point sampled from the continuous walk of duration $(t/2)\log N$ starting at $o$, uniformly among automorphisms with that image. Transitivity makes this possible. The sequence $o,Xo,XYo,XYZ_*o$ has the required Markov law by kernel invariance. Any stationary initial point gives the same joint densities by transitivity. In particular the two length-$t$ log-density tests above a common threshold $v$ have the form $f(X,Y),f(Y,Z_*)$, since moving the second pair of endpoints by $X^{-1}$ preserves its density.

Take (1) to the subsequential limit at positive continuity thresholds $v$, then let $v$ decrease to zero. This avoids assuming no atom at zero. Consequently the probability of a true-to-false change between length-$t$ windows starting at $0,t/2$ is at least $B_*(F(t))$. The assertion extends to real $t$ by joint continuity of the limiting field, first at positive continuity thresholds, then again down to zero.

For $m$ equally spaced slides of size $u=t/(2m)$ the change requires at least one true-to-false step. The centered-window inclusion of [#16070, §5](https://github.com/gitchw/physics-commons-contributions/blob/e1505fbfb178da99215bbde0b0381b4ab185ed5d/pc91622/proof.md) bounds each step's probability by $F(t)-F(t+\kappa u)$. Thus at differentiability points, for $\kappa>0$,
$$
-\kappa t F'(t)\ \ge\ 2B_*(F(t)).
$$
For $\kappa=0$ the earlier result already gives cutoff. Otherwise integrate using the monotone primitive of the integrand in the statement composed with $F$ on any interval where $0<F<1$. The full decrease dominates the integral of the almost-everywhere decrease, allowing jumps. Approaching the two inverse thresholds from inside their interval proves the claim, and coinciding thresholds give ratio one. The argument on every extracted limit gives the limsup bound.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
