# PC-90970 · Sharp order of the weak-damping power deficit

> **Scope and prior work, 27 December 2026.** The [original proposal, #8670](https://github.com/OpenRSI-Foundation/physics-commons/issues/8670) already gives a [stronger weak-damping expansion](https://github.com/DelicateNorman/brownian-bath-switches/blob/96969b30a891ebdc1fe4be7c77ba64b80b9ebfe9/proof.pdf) with the same leading loss coefficient for both control classes. The argument below recovers the order of the deficit. It does not improve that expansion and is retained here as a study note. [#9481](https://github.com/OpenRSI-Foundation/physics-commons/issues/9481) treats high damping. The question of equality for every fixed positive damping remains open in those works.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090970/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8670)

For all sufficiently small $\gamma>0$, for the **exact** covariance equations and bounds in the question, I obtain
$$
 c\gamma^{5/3}\le \gamma/4-P_*(\gamma)
 \le\gamma/4-P_2(\gamma)\le C\gamma^{5/3}. \tag{1}
$$
Thus even unrestricted temperature modulation cannot improve the order of the shortfall from $\gamma/4$. A single hot and a single cold interval achieve that order with period $\gamma^{-2/3}$. This estimate alone does not determine the coefficient or decide equality at fixed damping.

For context see [Movilla Miangolarra et al. on the low-friction model](https://arxiv.org/abs/2101.05396), [Chen and Quan](https://arxiv.org/abs/2310.19622) and [Chatterjee, Holubec and Marathe on constrained cycles](https://arxiv.org/abs/2501.19124). The estimate below uses the finite stiffness interval even in the bound over all measurable protocols.

## 1. Exact loss identity

Write $q=\sqrt X$, $p=Y/q$, $\theta=Z-p^2>0$ and $H=q^2\theta$. Direct substitution gives
$$
 q'=p,\quad p'=\theta/q-kq-\gamma p,\quad
 \theta'=2\gamma(T-\theta)-2\theta p/q,\quad H'=2\gamma(T q^2-H).
$$
Set $h=\log(H/(9/4))$. Since $h'=2\gamma(T/\theta-1)$, the cycle mean of $T/\theta$ is one. Therefore
$$
 E:=\frac14-P/\gamma=
 \left\langle p^2+
 \frac{(\theta-\tfrac32\sqrt T)^2}{\theta}
 +(\sqrt T-1)(2-\sqrt T)\right\rangle . \tag{2}
$$
All manipulations are valid on each individual cycle, where positivity and continuity give positive minima of $q,\theta$. Below constants are independent of these minima and of the period.

Use normalized time measure, and write $\|f\|_1=\langle |f|\rangle$. Round $\sqrt T$ to its nearest endpoint in $\{1,2\}$, with a fixed tie rule. Set $s=+1$ on the hot label and $s=-1$ on the cold label, and let $\theta_s$ be $3$ or $3/2$ respectively. For $E\le1$,
$$
 \|p\|_1+\|\theta-\theta_s\|_1+
 \|h'/(2\gamma)-s/3\|_1\le C\sqrt E. \tag{3}
$$
Indeed the rounding error has mean at most twice the last term in (2). Both $\langle\theta\rangle$ and $\langle1/\theta\rangle$ are bounded by the power identity and $\langle T/\theta\rangle=1$. Apply Cauchy-Schwarz with the middle loss to $\theta-\tfrac32\sqrt T$ and to this difference divided by $\theta$, then use $T/(\tfrac32\sqrt T)=\tfrac23\sqrt T$. We will also use the fact that the time fraction with $|\theta-\theta_s|>\delta_0$ is $O_{\delta_0}(E)$ for any fixed $\delta_0>0$. On this set the sum of the last two losses in (2) is bounded below by a positive constant, by compactness and divergence as $\theta$ tends to zero or infinity.

## 2. Stiffness confines the determinant near its switching value

For $0<\delta<1/10$ and $\gamma\le1$ I claim
$$
 \Pr(|h|\ge\delta)\le C\left(\frac{\sqrt E}{\delta}
                  +\frac{\gamma\sqrt E}{\delta^2}\right). \tag{4}
$$
At ideal hot temperature and $h<0$ one has $\theta/q>4q$, so the oscillator accelerates even at maximum stiffness. Conversely for ideal cold temperature and $h>0$ it decelerates even at minimum stiffness. We make these facts quantitative without assuming how often the bath switches.

Choose fixed smooth cutoffs $\chi_s$ of $\theta$, supported within $1/4$ of $\theta_s$ and equal to one within $1/8$, taking values in $[0,1]$. In the next calculation use a fixed sign $j=\pm1$, independent of the time label $s$. Let $w(h)$ be between zero and one, equal to one for $-jh\ge\delta$, zero for $-jh\le\delta/2$, and $|w'|\le C/\delta$. Set $a(q)=q/(1+q)$. On the support of $w\chi_j$,
$$
 j a(q)(\theta/q-kq)\ge c\delta-C|\theta-\theta_j| . \tag{5}
$$
For $j=+1$ use $(\theta-4H/\theta)/(1+q)$, where $q$ is bounded above and $H\le(9/4)e^{-\delta/2}$. For $j=-1$ use $(H/\theta-\theta)/(1+q)$, increasing in $q$ for fixed $\theta$, so its minimum occurs at the smallest allowed $H=(9/4)e^{\delta/2}$. Substitution at $\theta_j$ gives the stated margins, with bounded temperature derivatives at the comparison endpoints.

Integrate the derivative of $j w(h)\chi_j(\theta)a(q)p$ over the cycle. The term involving $p'$ contains the left side of (5) with weight $w\chi_j$, up to damping of mean absolute size at most $\gamma\sqrt E$. All other terms together have mean absolute size at most
$$
 C(E+\gamma\sqrt E+\gamma\sqrt E/\delta).
$$
Indeed $a'$ is bounded, $a/q\le1$, and on the cutoff supports $|h'|\le C\gamma$, $a|\theta'|\le C(\gamma+|p|)$. The error involving $\chi_j|\theta-\theta_j|$ has mean $O(\sqrt E)$ by (3) and the $O(E)$ fraction of wrong labels on this support. Hence
$$
 \Pr(s=j,\ -jh\ge\delta)
 \le C(\sqrt E/\delta+\gamma\sqrt E/\delta^2).
$$
To recover both labels on each side, for any threshold $z$ one has $\langle1_{h>z} h'\rangle=0$ by periodicity of the positive part. The same holds with either weak or reversed inequality since $h'=0$ almost everywhere on level sets. Equation (3) makes the hot and cold time fractions on each tail equal up to $O(\sqrt E)$. This proves (4).

## 3. A current across this band costs power

Choose $\delta=A(\sqrt E+\gamma)$ with large fixed $A$. We need only consider $E,\gamma$ small enough that $\delta$ is small, since otherwise the desired small-$\gamma$ lower bound on $E$ already holds. By (4), the mass outside $|h|<\delta$ is at most $C/A$.

Take a smooth $F$ equal to $h$ on this band and zero for $|h|\ge2\delta$, with $|F|\le C\delta$ and $|F'|\le C$ uniformly. Choose a smooth $g(q)$ between $-1$ and $1$, equal to $1$ for $q\le0.96$ and $-1$ for $q\ge1.12$. When $|h|\le2\delta$ and $|\theta-\theta_s|\le1/8$, $q$ is close enough to the corresponding value $\sqrt{3/4}$ or $\sqrt{3/2}$ that $g(q)=s$ and $g'(q)=0$, for all sufficiently small $\delta$. Thus
$$
 \left\langle F'(h)h'g(q)\right\rangle
 \ge 2\gamma\left(\tfrac13-O(1/A)-O(\sqrt E)\right)
 \ge c\gamma .
$$
Here the first inequality follows from (3) and the exceptional time estimates. Periodicity of $F(h)g(q)$ equates this to $-\langle F(h)g'(q)p\rangle$. Its absolute value is at most $C\delta E$ by Cauchy-Schwarz, since the multiplier is supported on a fraction $O(E)$ of times and $\langle p^2\rangle\le E$. Therefore $\gamma\le C(\sqrt E+\gamma)E$, implying $E\ge c\gamma^{2/3}$. This proves the first inequality in (1) without a switch-count bound.

## 4. Two-temperature construction

Set $\tau=\gamma^{-2/3}$ and $\alpha=8\gamma^{1/3}$. Use $T=4$ on the first half and $1$ on the second. Prescribe $q$ constant on most of each half at
$$
 q_h=\sqrt{(3/4)(1+\alpha)},\qquad
 q_c=\sqrt{(3/2)(1-\alpha)}.
$$
In the last $W$ units of each half, interpolate to the other value with $3z^2-2z^3$, $z$ running from zero to one. Here $W$ is a sufficiently large fixed number. This gives a periodic $C^1$ function with piecewise bounded second derivative.

Take the unique positive periodic solution of $H'=2\gamma(Tq^2-H)$, a positive exponential average of $Tq^2$. It satisfies
$$
 \langle H\rangle=9/4+(3/4)\alpha+O(W/\tau),
 \qquad |H-\langle H\rangle|\le12\gamma\tau.
$$
Indeed $0<Tq^2\le6$ for small $\gamma$, so $|H'|\le12\gamma$. Reconstruct the stiffness by
$$
 k=H/q^4-q''/q-\gamma q'/q.
$$
The first term is between $1+c\alpha$ and $4-c\alpha$ everywhere for small $\gamma$. To check the endpoints, $4q_h^4=(9/4)(1+\alpha)^2$ and $q_c^4=(9/4)(1-\alpha)^2$, whereas $12\gamma\tau=(3/2)\alpha$. During either ramp, on the half with $q$ closer to $q_h$, $q''\ge0$, so the acceleration correction moves away from the upper constraint. The lower constraint there has a fixed positive margin. On the other half the roles reverse and $q''\le0$. Since $|q''/q|\le C/W^2$, one fixed large $W$ works, and $\gamma |q'|/q=o(\alpha)$. The reconstructed control is therefore feasible. At the finitely many junctions its value is immaterial.

With $p=q'$, $\theta=H/q^2$, $X=q^2$, $Y=qp$, $Z=p^2+\theta$ we have an admissible solution of the original equations. On the plateaus $p=0$ and $\theta-\theta_s=O(\alpha)$, while on the ramps all losses in (2) are bounded. Hence $E=O(\alpha^2+W/\tau)=O(\gamma^{2/3})$, proving the upper bound in (1).

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The calculation integrates the constructed periodic clock and checks the stiffness and two expressions for the loss. The analytic estimates establish feasibility for sufficiently small damping.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
