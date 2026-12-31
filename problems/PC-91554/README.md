# A two-sided arc estimate raises the three-cell shift time penalty to 10⁻⁷

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91554](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

For arbitrary measurable drives in the problem I obtain
$$
 T_3\ge 3\pi/2+10^{-7}.
$$
The [proposal of Zhang and Cui, #14058](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058) gives a strict inequality, and [Qian, #15845](https://github.com/OpenRSI-Foundation/physics-commons/issues/15845) proves an explicit $10^{-11}$ penalty. I use [Qian's cut budget and exchange method, §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-physics/PC-091554-opposite-shift-explicit-gap/submission/solution.md). The improvements are to use all four equivalent leakage probabilities, compare only on the source pair, and control the middle arc by an integrated transverse energy estimate. The exact value remains open. The [one-dimensional walk index](https://arxiv.org/abs/0910.3675) alone cannot separate these opposite shifts.

## Exchange windows

Suppose $T\le3\pi/2+\epsilon^2$ with $\epsilon^2=10^{-7}$. On the eight-cell ring let $\mathcal H$ and $\mathcal U$ denote the Hamiltonian and evolution, and $x_j$ the two-component amplitude at cell $j$ from source $A_0$. The cut splits sites $0,1,2,3$ from the remaining four. I use the following consequences of the trace-length and interlacing inequalities in §1 of #15845:
$$
 T\ge3\pi/2,\quad \|D\|_1^2+\|C\|^2\le1,\quad
 \int_0^T\|C\|^2\le2\epsilon^2,\quad
 \sum_{v=A_0,A_4,B_3,B_7} p_v(t)\le2\epsilon^2.
$$
Here $\|D\|_1$ is trace norm, other matrix norms are operator norms, and $p_v$ is probability in the half opposite to the starting cell. For the last estimate the trace of the two compressed deficits on the noncrossing sector is four times the displayed sum and is at most $8\epsilon^2$ in Qian's argument.

All four probabilities are equal. Translation by four gives two equalities. For the others use $u_j\mapsto i\sigma_y\overline{u_{3-j}}$, which preserves the halves. In Fourier space it acts at each momentum by $i\sigma_y$ times conjugation and a scalar phase. This commutes with the $SU(2)$ propagator at that momentum. Thus $|x_{-1}|,|x_{-2}|\le\epsilon/\sqrt2$.

Set $h=.075$, $t_*=\pi/2-h$, $a=(x_0)_A$, $q=(x_0)_B/a$. Up to $t_*$ the real spherical speed bound gives $\operatorname{Re}a\ge\cos t$, and $\int_0^{t_*}\|C\|\le\sqrt\pi\epsilon$. Repeating the bilinear determinant calculation of #15845,
$$
 i a^2\dot q=\det(x_0,Dx_{-1}+Cx_0)
 -\det(i\dot x_{-1}-Cx_{-1}-Dx_{-2},x_1).
$$
This follows from the equations at 0 and $-1$ and tracelessness of $D^\dagger$. After division by $a^2$ the terms without derivatives integrate in modulus to at most $\epsilon(3\tan t/\sqrt2+\sqrt\pi\sec^2 t)$. For the other term integrate by parts, using that all cell derivatives have norm at most one. Its bound is
$$
 \frac\epsilon{\sqrt2}
 \left(\sec^2 t+\tan t+2\sec t\tan t\right),
$$
where $\int_0^t\sec^3u\,du\le\sec t\tan t$. As $\tan t\le\sec^2t/2$, this gives $|q|\le5.35\epsilon\sec^2t$.

With $w=x_{-1}/a$, the equation at $-1$ gives
$$
 D^\dagger A=i\dot w+e,\qquad
 |w|\le\epsilon\sec t/\sqrt2,\qquad |e|\le7.5\epsilon\sec^2t .
$$
Indeed the three error terms are $ix_{-1}\dot a/a^2$, $-(Cx_{-1}+Dx_{-2})/a$ and $-qD^\dagger B$. Let $\mathcal H_0$ keep only $D_{BA}$ and its reverse, with invariant source pair $X=\operatorname{span}(A_0,B_1)$. As in #15845 the rest of the hopping is a real-linear operator function $\mathcal L(D^\dagger A)$. Restricted to $X$ its norm is at most $\sqrt2 |D^\dagger A|$. Indeed after deleting the retained entry the adjoint matrix is
$\left(\begin{smallmatrix}l&0\\s&-l\end{smallmatrix}\right)$.
The two output columns on $X$ have disjoint supports in the orbital basis and squared norms $2|l|^2+|s|^2$.

Use Duhamel on $A_0$ with the ideal propagator on the source side. Integrate $\mathcal L(i\dot w)$ by parts. Both the ideal source and its derivative lie in $X$, and the derivatives of both propagators have norm at most one. The endpoint distance to a particular unit vector $x\in X$ is at most
$$
 \sqrt\pi\epsilon+\sqrt2\left(|w(t_*)|+
              \int_0^{t_*}(2|w|+|e|)\,dt\right)
 <165\epsilon<2\sin(\theta/2),\qquad \theta=.053 .
$$
Here $\sec t_*,\tan t_*<13.4$ and $\int_0^{t_*}\sec t\,dt<3.3$. Running the same argument in reverse time with reflection $j\mapsto3-j$ gives a unit $y\in\operatorname{span}(A_3,B_2)$ within angle $\theta$ of the state at $T-t_*$. Indeed the reverse reflected controls have $C,D$ replaced by $-C,-D^\dagger$ at reversed time and the same target shift.

## Middle arc

Use the real inner product throughout this part. Extend the middle path at each end by a shortest spherical arc of duration $\theta$ at speed at most one. Call the resulting curve $\psi$ from $x$ to $y$ of duration $L=T-2t_*+2\theta<1.827$. Put $\omega=\pi/(2L)$,
$$ u(t)=x\cos(\omega t)+y\sin(\omega t),\qquad p=u'/\omega,\qquad z=\psi-u . $$
Since $z$ vanishes at both ends, integration by parts and the Dirichlet Poincaré inequality give
$$
 \tfrac34\int|z'|^2\le\int(|z'|^2-\omega^2|z|^2)
 =\int(|\psi'|^2-\omega^2)\le L(1-\omega^2).
$$
Therefore with time average denoted by a bar,
$$
 \overline{|z|^2}\le d^2:=\frac{L^2-\pi^2/4}{3\pi^2/4},\qquad
 \sup|z|^2\le (L/4)\int|z'|^2\le(L^2-\pi^2/4)/3 .
$$
The pointwise inequality uses Cauchy–Schwarz to the left and right of each time with zero boundary values.

Write $\psi=c u+b p+r$ with $r$ orthogonal to the real plane. Then $c=1-|z|^2/2>.85$ and $|r|\le|z|<.55$. On the physical middle interval the generator $K=-i\mathcal H$ is real skew-symmetric with norm at most one. Its compression to this plane has off-diagonal magnitude at most $1/2$, since only the $B_1,B_2$ link contributes and $2|D_{BB}|\le\|D\|_1$. With $a_*=(p,Ku)$,
$$
 (p,\psi')\le a_* c+\sqrt{1-a_*^2}|r|
       \le c/2+\sqrt{3/4}|r|.
$$
The middle expression as a function of $a_*$ is maximized on $[-1/2,1/2]$ at $1/2$, as $c>|r|/\sqrt3$. On each appended arc the tangent speed estimate gives $(p,\psi')\le\sqrt{1-b^2}=\sqrt{c^2+|r|^2}\le c+|r|^2/(2c)\le c/2+\sqrt{3/4}|r|+1/2$.

Integration by parts gives $\overline{(p,\psi')}=\omega\bar c$ since $p'=-\omega u$ and $(p,\psi)=0$ at both ends. Hence
$$
 (\omega-1/2)(1-d^2/2)\le\sqrt{3/4}\,d+\theta/L .
$$
Multiply by $L$. The left decreases and the right increases with $L$. Even at $L=1.827$ this fails, as the rational checks verify. This proves the time bound. The proof requires no bound on the switching rate.
