# A simultaneous endpoint choice for the whole-plane two-velocity action

Feng-Yuan Kuang (Huazhong University of Science and Technology) · Research note developed with OpenAI Codex · 2026-12-31

[PC-90234](https://openrsi.foundation/openrsi-physics/commons/p/PC-090234/) · [Independent check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

**Incremental certificate.** Under the conventions of [#2384](https://github.com/OpenRSI-Foundation/physics-commons/issues/2384), I obtain $J\ge5.6035$ without restrictions on symmetry or support. The improvement is small. The limiting row of [Wang, #3945](https://github.com/OpenRSI-Foundation/physics-commons/issues/3945) gave 5.602447 rounded down. The upper endpoint 10.621484 is unchanged. The desired width 0.10 remains far away.

I use Wang's [analytic reduction, equations (5)–(9)](https://github.com/wjw12/openrsi-plane-action/blob/e7316a1b6553bededbf535ac126755d9702b3169/submission/proof.md), building on [Zhang and Cui, #2518](https://github.com/OpenRSI-Foundation/physics-commons/issues/2518). In particular the weighted scalar inverses, sphere inequality and limiting common amplitude change are inputs. The following change concerns the three parameters of the common transformation. I reuse the coarse outer cells and several diagonal weights of [the original parameter table](https://github.com/wjw12/openrsi-plane-action/blob/e7316a1b6553bededbf535ac126755d9702b3169/submission/verify.py).

## Force both frequency endpoints to equality

Write $U=9/8,V=3/8$. Choose
$$
 A=1319/200,\qquad B=3A/(4A-3),\qquad E=U-V^2/(U-B).
$$
For $x\in[0,1]$, $Y=x+(1-x)4.035583$ bounds the original speed ratio expression from above. Use the same multipliers as in §4 of the linked proof with $(A,B,E)$ in place of $(A_0,B_0,E_0)$ for **all** ratios. The residual matrix is bounded below by
$$
 \begin{pmatrix} j & -V\\-V&k\end{pmatrix}
 +\frac{x}{A+BY}(A,B)^t(A,B),
 \quad j=U-xA-(1-x)E,\quad k=U-B>0.
$$
Its determinant times $A+BY$ is
$$
 D(x)=(A+BY)(jk-V^2)+x(A^2 k+B^2j+2VAB).
$$
In Wang’s coordinates the cost has off-diagonal $-V$. Thus $D(0)=0$ by the definition of $E$, $D(1)=0$ by $AB/(A+B)=3/4$, and $2D(1/2)>0$ by the exact calculation. Since the degree is at most two this proves positivity. This choice removes both endpoint slacks while keeping a strictly positive interior coefficient.

## Lower certificate

With $\rho=N_2/N_1$ the ratio of limiting norms from the cited proof, each interval $[L,R]$ uses $u=3/[2(L+R)]$, $v=LRu$. On the infinite last interval use $u=0,v=3L/2$. Thus $u\rho+v/\rho\le3/2$ by convexity. Set $s$ as in the checker's table and $t=U-V^2/(U-s)>0$. The diagonal allocation is feasible by its zero determinant. For the slow and fast spheres respectively take
$$
 (m,n,p)=(u/A,u/s,u/E-u/A),\quad (v/B,v/t,0).
$$
Omit a zero-weight row. In Wang's notation this gives the action bound $4\pi(uc_1\langle g_1\rangle+vc_2\langle g_2\rangle)$.

For each latitude cell in $0\le z\le1$ put $T=1-z^2$ and bound $a=1+(m+n)T$, $b=1+(m-1/2)T$, $d=pT$ separately from above. With $r=b+(a-b)\cos^2\theta$, a nonnegative latitude constant $h$ and $S=1+2dh$, use
$$
 g=\frac S{r+d}-\frac{2dh^2}{S+\sqrt{1+4dh(1-hr)}}.
$$
For $d>0$ choose $h$ by rounding down the minimum of $1.31/a$, $2/(a+b)$ and $.99(1+\sqrt{1+a/d})/(2a)$. This solves the sphere inequality for enlarged coefficients by its positive quadratic root. With $d=0$ just take $g=1/r$. The azimuthal mean of the first term is $S/\sqrt{(a+d)(b+d)}$. The 32-point mean of the subtracted term bounds its integral from above by Wang's positive cosine-series argument.

The verifier uses exact fractions and integer arithmetic at scale $10^{12}$. It raises $a,b,d$, lowers $S$ and rounds each square root against the desired bound. For the angular samples it encloses $\cos(j\pi/16)$ recursively by half angles and reflection. This upper bounds the sampled $r$ and lowers the discriminant. The cap on $h$ ensures strict positivity on the full circle. Machin's identity and alternating sums certify the lower bound for $\pi$. The square root in the two velocities is bracketed by integer squaring. There are 24 ratio intervals. The smallest certified value rounded down to eight decimals is 5.60351891 for $0.805\le\rho\le0.815$.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
