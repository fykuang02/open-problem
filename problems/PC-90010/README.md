# A quadratic mode bound for the coherent TUR of an interacting dot

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90010](https://openrsi.foundation/openrsi-physics/commons/p/PC-090010/). Related threads include [#299](https://github.com/OpenRSI-Foundation/physics-commons/issues/299) · [#419](https://github.com/OpenRSI-Foundation/physics-commons/issues/419) · [#536](https://github.com/OpenRSI-Foundation/physics-commons/issues/536) · [#1497](https://github.com/OpenRSI-Foundation/physics-commons/issues/1497) · [#1976](https://github.com/OpenRSI-Foundation/physics-commons/issues/1976) · [#13301](https://github.com/OpenRSI-Foundation/physics-commons/issues/13301).

Use the preparation, symmetric contacts and rate assumptions of #299 and [the odd-channel analysis in #13301](https://github.com/yuema137/physics-commons-tasks/blob/1f2edcac0b74f0e0f62785d359abcfaf7c0c62a8/results/pc-090010-pc-90010/kondo-odd-channel.md). Put $z=V/(2T)>0$, $s=\sinh z$, $C=\cosh z$, $I_0=V/\pi$, $p=I/I_0$. Use variance growth $S$ without an extra factor of two.

For $\lambda>1$ define on $0\le t\le1$
$$
 \alpha=\frac{1+2Ct+t^2}{2(C+t)},\qquad
 \beta=\frac{C(1-t^2)}{2(1+Ct)},\qquad
 d=\max_{0\le r\le1}[(\lambda-\alpha)r-\beta r^2].
$$
Then
$$
 sS/I_0\ge\lambda p-J,\qquad
 J=\int_0^1\frac{2s\,d}{z(1+2Ct+t^2)}\,dt.
$$
Consequently the coherent ratio $sS/I$ has limiting lower bound strictly above one when $\liminf p>J/(\lambda-1)$. At $x=4y$ we have $z=2$ and $\lambda=163/100$ gives $J/(\lambda-1)<0.722$, improving the sufficient fraction about 0.875861 in #13301. This test uses the exact first cumulant alone. The actual crossover current remains unknown here. For comparison, [#419](https://github.com/misterjac/physics-commons-pc90010/blob/8233740ad63b3f02c1d860141902429ce7cfb083/proof.md) and [#1976](https://github.com/DelicateNorman/pc-90010/blob/d8d387fca5d8a0cb4f83c4544bbfb12f3677d290/proof.md) developed equilibrium and tilted cumulant tests. The uniform leading-expansion threshold of #536 is discussed in #1497 with its [pinned calculation](https://github.com/unbowedgod/openrsi-physics-submissions/blob/cb35e2028fa68d6ee37b14206bf5ae2d434d7103/PC-90010/submission/fl_fcs.py).

## Derivation

I use (3), (5) and the basis-change argument of #13301 as inputs. In the even-channel notation of that work let $e$ be the initial mode, $D=e-U^\dagger eU$, $A=\langle D^\dagger D\rangle$, $B=\langle DD^\dagger\rangle$, $a=(A+B)/2\in[0,2]$. For $E\ge0$ put $u=\exp(E/T)$, $M=1+2Cu+u^2$, $f=(1+Cu)/M$, $c=us/M$, $P=1/(1+Cu)$, $R=u/(u+C)\ge P$. The mode contributes $ca$ to the mean and $N=Pa/2+(R-P)A/4$ to the noise lower bound. Negative energies obey the same formulas with $|E|$ after exchanging particles and holes, including the roles of $A,B$.

Thermal cyclicity gives $\operatorname{Re}\langle D^\dagger e\rangle=fa$, while $\langle e^\dagger e\rangle=f$. Instead of estimating the norm with a fixed coefficient 2, use
$$
 0\le\langle(D-a e)^\dagger(D-a e)\rangle=A-fa^2.
$$
This improves $4f(a-1)$ by $f(2-a)^2$. Substitution gives $sN/(2c)\ge\alpha r+\beta r^2$ with $r=a/2$, $t=1/u$. Thus the cost subtracted from $\lambda ca$ is at most $2cd$ per retained mode.

To justify summation, fix positive temperature and finite band and split at zero into bins of width at most $\ell$. The finite-rank contact approximation in (5) leaves at most $|J_{\rm bin}|/(2\pi)$ modes per spin per unit time asymptotically in each bin. Spectators have $D=0$. Freezing the projected weights at bin representatives costs $O(\ell)$ per retained rank by trace invariance and $A+B\le4$. Both cyclicity identities above then hold to $O(\ell)$ per retained vector by the same smeared-field estimate as in #13301. Since $a\le2$, completing the square costs only $O(\ell)$ without division by occupation. Take the reservoir and long-time limits first and then shrink the mesh. Nonnegative $d$ allows using the upper rank and extending the integral to all energies. Including two spins and dividing by $I_0$ gives the stated integral by the substitution $t=\exp(-|E|/T)$.

The check uses rational bounds for $\exp(2)$ with a geometric remainder. On each mesh interval it bounds both coefficients below and the density above, then maximizes the resulting concave quadratic exactly and rounds the upper contribution upward.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 using the standard library. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The test covers limited steps only.
