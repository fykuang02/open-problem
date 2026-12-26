# PC-8268 · A singular energy-current onset and a vacuum soliton lifetime bound

[Physics Commons PC-8268](https://openrsi.foundation/openrsi-physics/commons/p/PC-008268/) · Partial result

Consider the stated log exchange plus $\lambda\ge0$ times ordinary ferromagnetic exchange. I obtain two comparisons with distinct ranges of validity.

* In zero-field equilibrium at $\beta=1$, the **total energy-current autocorrelation per site** has an initial loss proportional to $t^2\log(1/|t|)$ in the bulk for every $\lambda>0$. The coefficient is $0.2853241\ldots$ at $\lambda=0.5$ and asymptotic to $20\lambda^2/9$ at weak perturbation. This rules out estimating a relaxation time from a finite second frequency moment.
* On a **polarized background**, an isolated Ishimori soliton of width $w$ and wavenumber of order $1/w$, launched into the perturbed dynamics, stays uniformly close to the time-rescaled integrable solution for at least $c w^2\log w$. This includes moving solitons. It is a bound on deterministic profile distortion.

Neither statement gives the decay rate in a thermal gas of solitons or the long-time current integral. In particular the two estimates cannot be divided to predict a thermal crossover.

## 1. Equilibrium statement

Use $L\ge4$ spins with free ends and put $X_i=1+S_i\cdot S_{i+1}$. Additive energy constants are immaterial. With $a(x)=1/x+\lambda$, the spin equation is

$$
\dot S_i=S_i\times\big[a(X_{i-1})S_{i-1}+a(X_i)S_{i+1}\big]
$$

with missing terms omitted. Let $T_i=S_i\cdot(S_{i+1}\times S_{i+2})$. Then

$$
J=\sum_{i=1}^{L-2} a(X_i)a(X_{i+1})T_i
$$

is the sum of energy currents, since the derivative of the energy on bond $i$ is the preceding current minus the following one. The Gibbs measure is invariant by the spin volume and energy conservation laws. At any finite energy all $X_i$ stay positive, so the finite flow is global almost surely. Successive integration from an end gives independent bond variables of density

$$
p(x)=x e^{\lambda x}/Z,\quad 0<x<2,\qquad Z=\int_0^2 x e^{\lambda x}\,dx .
$$

At each added spin the azimuth around the preceding spin is uniform independent of all previous choices, even when measured relative to the previous bond plane. These azimuths and bond variables are independent. In particular, rotationally invariant functions of disjoint strings of bonds are independent. The mean of $J$ vanishes. Its variance divided by $L$ equals $(1-2/L)\mathbb E[a(X)^2X(2-X)]^2/2$, using the squared sine of the relative azimuth and the vanishing cross terms.

For $Y$ of density $p$ and $\phi$ independently uniform on $[0,2\pi)$, set

$$
b(Y,\phi)=1+2\lambda(Y-1)+\lambda(2+\lambda Y)(2-Y)\cos(2\phi).
$$

**Theorem.** Uniformly in $L\ge4$, at each fixed $\lambda$,

$$
\frac{\mathbb E[J^2-J(t)J]}{L}
=\left[\frac{2(L-3)\operatorname{Var}(b)+2\mathbb E b^2}{LZ}+o(1)\right]
 t^2\log(1/|t|),\qquad t\to0. \tag{1}
$$

Thus the coefficient is unambiguous in a joint limit $L\to\infty$, $t\to0$, without assuming existence of infinite-volume dynamics for a singular force. The end terms disappear. For $\lambda=0$ the bulk coefficient is zero. For $\lambda>0$ the angular term alone gives strict positivity. As $\lambda\to0$, $p(y)\to y/2$ and $\operatorname{Var}(b)/\lambda^2\to4\operatorname{Var}(Y)+2\mathbb E(2-Y)^2=20/9$, with the latter moments at $\lambda=0$. The static variance tends to a positive limit. Any thermodynamic autocorrelation obtained by taking $L\to\infty$ first has (1) with the bulk coefficient. A finite second moment of its spectral measure would bound the loss by a constant times $t^2$.

### 1.1. Local derivative and singular coefficient

Write $\mathcal D$ for differentiation along the equations of motion. The derivative of the full sum $J$ is a sum of triple terms. Derivatives involving four sites cancel by Jacobi, since disjoint bond energies Poisson commute. Indeed the two outer contributions on three consecutive bonds with energies $h_1,h_2,h_3$ are proportional to $\{h_1,\{h_2,h_3\}\}+\{h_3,\{h_1,h_2\}\}=0$.

For one triple $A,B,C$ put $X=1+A\cdot B$, $Y=1+B\cdot C$, $z=A\cdot C$ and $T=A\cdot(B\times C)$. Under its **internal** two bonds,

$$
\dot X=a(Y)T,\quad \dot Y=-a(X)T,\quad
\dot T=a(X)X(Y-1-z)+a(Y)Y(z-X+1).
$$

Hence the contribution to $\mathcal D J$ is

$$
F(X,Y,z,T)=
(1/X-1/Y)
\left[(1+\lambda X)(1+\lambda Y)(1+\lambda(1+z))
 -\lambda(2+\lambda(X+Y))\frac{T^2}{XY}\right]. \tag{2}
$$

In particular $\mathcal D J=1/X_1-1/X_{L-1}$ at zero perturbation. In (2) we have $T^2=XY(2-X)(2-Y)\sin^2\phi$. As $X\downarrow0$, $z\to 1-Y$, and the bracket tends to $b(Y,\phi)$. The same limit with roles exchanged holds as $Y\downarrow0$. The bracket is bounded everywhere. Thus unregulated differentiation of $J$ in mean square would be problematic.

### 1.2. Isolating the logarithm

Choose a smooth $0\le\eta\le1$, zero below 1 and one above 2. Put $s=t^2$, $\ell=\log(1/s)$ and

$$
G_s=\sum_i\eta(X_i/s)\eta(X_{i+1}/s) F_i .
$$

Use the norm $\|A\|_*=(\mathbb E|A|^2/L)^{1/2}$ for extensive variables. A sum of centered, rotation-invariant local terms of bounded range has squared norm bounded by a constant times the maximum single-term second moment. This follows by independence outside a bounded range. Equivalently one can center each summand whenever the whole sum has zero mean. Each term of $G_s$ is centered by reversal of its triple.

The squared norm of $G_s$ is

$$
\|G_s\|_*^2=
\ell\,\frac{2(L-3)\operatorname{Var}(b)+2\mathbb E b^2}{LZ}+o(\ell).
\tag{3}
$$

Indeed the two squared inverse-bond terms of one triple each contribute $(\ell/Z)\mathbb E b^2+o(\ell)$ before division by $L$. The weight $p(x)/x^2$ integrated from $s$ to a fixed upper limit yields $\ell/Z+O(1)$ and its normalized mass concentrates at zero. The other bond and angle can be integrated by bounded convergence. Mixed denominators on distinct bonds are integrable. Neighboring triples have one shared small bond with opposite signs and independent remaining angles and bonds. Their covariance therefore contributes $-(\ell/Z)(\mathbb E b)^2+o(\ell)$ per adjacent pair, counted twice. More distant pairs are independent. All errors are uniform after division by $L$.

### 1.3. Controlling the dynamics on the cutoff scale

I show

$$
\|J(t)-J-tG_s\|_*=o(|t|\sqrt\ell). \tag{4}
$$

First $\|\mathcal D G_s\|_*\le C s^{-1/2}$. To see this let $W,V$ denote the left and right exterior bond variables, omitting terms for absent neighbors, and set
$H=(XY)^{-1/2}+(XW)^{-1/2}+(YV)^{-1/2}$.
The full equations bound $|\dot X|/X+|\dot Y|/Y$ by $CH$ using the triple-product formula on each adjacent pair. They bound $|\dot z|$ by $CH$ since a bond of variable $X$ gives a spin speed at most $C/\sqrt X$. For $T$ the internal derivative above is bounded and the exterior terms cost at most $C(\sqrt{Y/W}+\sqrt{X/V})$ by the two outer cross products. Consequently $|\mathcal D(T^2/(XY))|\le CH$. The derivative of a cut-off term of $G_s$ is bounded by

$$
C\,{\bf1}_{X,Y\ge s}(1/X+1/Y)H .
$$

Its second moment is $O(1/s)$ by independence, $\mathbb E X^{-1}<\infty$ and $\mathbb E[{\bf1}_{X\ge s}X^{-3}]=O(1/s)$. These local derivatives have zero mean by spin inversion. The claimed norm bound follows.

Next introduce a **different** cutoff for the current. Let $h(x)$ rise smoothly from zero at $s'=s\exp(-\ell^{2/3})$ to one at $s$, with $|xh'(x)|\le C\ell^{-2/3}$, by scaling the logarithmic coordinate. Multiply each current by $h(X)h(Y)$ to get a sum $J_h$. The squared local current is bounded by $C/(XY)$, hence $\|J-J_h\|_*=O(\sqrt s)$ by integrating the omitted tails.

For $\mathcal D J_h$ there are three terms to estimate.

1. The internal contributions $h(X)h(Y)F$ differ from the corresponding summands of $G_s$ by a local squared error $O(1+\ell^{2/3})$. Indeed at least one bond lies between $s'$ and $2s$, and both are above $s'$. Integrate $(1/X+1/Y)^2$ there. The extra logarithmic range is only $\ell^{2/3}+O(1)$.
2. The derivative of the cutoff factors, times the current, is bounded in absolute value by $C\ell^{-2/3}{\bf1}_{X,Y\ge s'}H/\sqrt{XY}$. Its squared expectation is $O(\ell^{2/3})$, using $\mathbb E[{\bf1}_{X\ge s'}X^{-2}]=O(\ell)$ for both internal bonds. Spreading the transition in log scale makes this error subleading.
3. Each uncancelled pair of four-site terms on bonds $W,X,Y$ is the original outer derivative multiplied up to sign by $h(X)(h(W)-h(Y))$. The outer derivative is bounded by $C/(X\sqrt{WY})$. For example a change of the first spin at speed $C/\sqrt W$ changes $X$ at rate $O(\sqrt{X/W})$ and $T$ at rate $O(\sqrt{Y/W})$. This gives the stated bound upon differentiating $a(X)a(Y)T$. The square integrates to $O(s\ell)$ because $X\ge s'$ and at least one outer bond is below $s$.

Applying the finite-range variance bound to the sum (whose mean is zero by invariance and centering of $G_s$) yields $\|\mathcal D J_h-G_s\|_*=o(\sqrt\ell)$. Integrating in time by stationarity, the error in (4) is at most

$$
2\|J-J_h\|_*+|t|\|\mathcal D J_h-G_s\|_*+
\tfrac12t^2\|\mathcal D G_s\|_*.
$$

This proves (4). Half the squared norm of the current difference is the loss on the left in (1), and $\ell=2\log(1/|t|)$. This establishes the coefficient, including the two free ends.

## 2. A broad isolated soliton on the infinite line

Take $u=1/w\downarrow0$, fix real $r$, and use the one-soliton solution in [McRoberts et al., Supplement S-I, (S1)–(S2)](https://arxiv.org/pdf/2207.08866#page=7) with $2R=u$, $2k=ru$, zero initial position and phase. In our normalization put $v=ru$, $c=\cosh u$, $b_1=\sinh u$, $\tau=(1+2\lambda)t$,

$$
x=u(j-1/2)-\tau b_1\sin v,\quad
\theta=-v(j-1/2)+\tau(1-c\cos v),\quad
P=\frac{b_1\operatorname{sech}(x+u)}{c-\cos v}.
$$

The reference profile $U$ has components

$$
U_j^x+i U_j^y=P e^{-i\theta}(c+b_1\tanh x-e^{iv}),
\qquad U_j^z=1-b_1 P\operatorname{sech}x .
$$

This uses half the time of the cited formula for log exchange of coefficient one. The reference equation in $t$ uses bond factor $(1+2\lambda)/X$. The summed magnetization deficit is of order $w$ since $b_1^2/(c-\cos v)$ tends to $2/(1+r^2)$. Let $S$ be the actual perturbed solution with $S(0)=U(0)$. For each fixed $r$ and bounded nonnegative $\lambda$,

$$
\sup_j|S_j(t)-U_j(t)|\le C\lambda u^2(e^{Cu^2 |t|}-1).
\tag{5}
$$

For example this tends to zero through $c_0 w^2\log w$ for sufficiently small $c_0>0$. For fixed nonzero $r$ the reference crosses a diverging number of its own widths in this time.

### Proof by gradient comparison

Use $D$ for forward difference and $B$ for backward difference, so $D^*=-B$. Put

$$
\Phi(p)=-\log(1-|p|^2/4)+\lambda |p|^2/2,\qquad
F(p)=\nabla\Phi(p)=\left(\frac1{2-|p|^2/2}+\lambda\right)p .
$$

The equation is $\dot S=S\times BF(DS)$. The explicit reference satisfies $|D^m(U-e_z)|\le C_m u^m e^{-|x|}$ for fixed orders, with another factor $u^2$ for a time derivative. Indeed $P=O(u^{-1}e^{-|x|})$ is multiplied by quantities of order $u$, and the shift and phase in the formula change at rates $O(u^2)$ in time and $O(u)$ in site number. The finite differences obey these bounds by integration of continuous derivatives. Both configurations have total gradient energy $O(u)$, for $S$ by conservation. This calculation on the infinite line is justified by local existence in $e_z+\ell^2$, summation by parts and continuation. The initial energy ensures every gradient stays small by positivity, and the bounded gradient norm bounds $\|\dot S\|_2$ on each finite interval. All norms in this section are spatial norms.

The reference error $e=U\times BF(DU)-\dot U$ obeys $\|e\|_2\le C\lambda u^{7/2}$ and $\|De\|_2\le C\lambda u^{9/2}$. Indeed the difference of the two flux functions at $p$ is $-\lambda |p|^2 p/(2X)$ with $X=2-|p|^2/2$. The difference is cubic, followed by one spatial difference in the equation, and the squared exponential envelope sums to $O(1/u)$.

Write $z=S-U$, $G=F(DS)-F(DU)$ and use the relative energy

$$
E=\tfrac12u^2\|z\|_2^2+\sum_j
[\Phi(DS)-\Phi(DU)-F(DU)\cdot Dz]_j .
$$

Uniform convexity on the small gradient ball gives $E\asymp u^2\|z\|_2^2+\|Dz\|_2^2$ and $\|G\|_2\le C\|Dz\|_2$. The difference equation is
$\dot z=S\times BG+z\times BF(DU)+e$.
The derivative of the sum in $E$ is

$$
-\langle BG,\dot z\rangle+
\langle G-F'(DU)Dz,D\dot U\rangle .
$$

Here the first cross product vanishes against $BG$. For the second integrate by parts and use
$\|D(z\times BF(DU))\|_2\le C(u^2\|Dz\|_2+u^3\|z\|_2)$.
The error contributes at most $\|G\|_2\|De\|_2$ and the Taylor remainder at most $C u^3\|Dz\|_2^2$. In the mass term $z\times S=z\times U$, so another integration by parts costs at most $Cu^2(\|Dz\|_2+u\|z\|_2)\|G\|_2$, plus $u^2\|z\|_2\|e\|_2$. Thus

$$
|E'|\le C u^2 E+C\lambda u^{9/2}\sqrt E .
$$

Integration from zero, regularizing the square root if necessary, gives $\sqrt E\le C\lambda u^{5/2}(e^{Cu^2|t|}-1)$. The discrete inequality $\|z\|_\infty^2\le 2\|z\|_2\|Dz\|_2$ by telescoping proves (5).

## Checks and scope

Run `python -B -I -X utf8 check.py` with Python 3 and NumPy. The [code](check.py) verifies the derivative identity by differentiating the original open-chain current on 320 random configurations, integrates the angular coefficient in two ways and checks both the exact reference velocity and the fourth-order profile residual. [Output](check_output.txt) · [Work log](log.md)

[Roy et al.](https://arxiv.org/abs/2205.03858) motivate the temperature and perturbation choice. The observations of long-lived solitons in [McRoberts et al.](https://arxiv.org/abs/2207.08866) and the lifetime analysis of [McRoberts and Moessner](https://arxiv.org/abs/2402.18662) concern longer-time physics. A thermal background has order-one gradients at this temperature. The relative energy argument does not extend to that background, and the current onset is dominated by nearly antiparallel bonds. Neither the width dependence of a thermally dressed decay rate nor coexistence of different asymptotic transport exponents is settled here.

## Related submissions

Our [PC-13932, #6819](https://github.com/OpenRSI-Foundation/physics-commons/issues/6819) considered fixed scaled times for smooth periodic data and a different Hamiltonian interpolation. Here the current loss is a Gibbs statement for additive exchange, and the isolated profile bound reaches a logarithmically growing scaled time on the infinite line.
