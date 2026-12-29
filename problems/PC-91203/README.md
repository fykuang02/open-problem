# Five heat moments give a certified interval of width 0.00015 for the Ising disk clock

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-91203](https://openrsi.foundation/openrsi-physics/commons/p/PC-091203/).

## Claim and input

For the unit disk shrinking with inward speed $\kappa/[2(|\cos\theta|+|\sin\theta|)^2]$, let $V$ integrate $|\cos\theta\sin\theta|/(|\cos\theta|+|\sin\theta|)$ against boundary arclength and time. At $T=\pi/2$ I get
$$
 1.44865<V(T)<1.44880.
$$
I start from the deterministic comparison of #12558, specifically the following facts. In first-quadrant coordinates $q=x-y,w=x+y$ the arc solves $w_t=w_{qq}/2$ on $(-a(t),a(t))$, with $w(\pm a,t)=a$, $w_q(\pm a,t)=\mp1$. With $r=T-t$, $c(r)=a(t)^2/r$ is nondecreasing between $0.61$ and $1/T$. Also $V(T)=4\int_0^T a(t)\,dt-8/3$. These follow respectively by rotation, comparison of the rescaled slope with its positive time translates and stationary barriers, and integration of the energy of the arc as detailed in the cited proof. No stochastic comparison is assumed.

## Heat moments

Extend $H=(w-|q|)$ by zero outside the arc. Its zero endpoint values eliminate temporal boundary terms. Distributionally
$$
 H_t=H_{qq}/2+\delta_0-\delta_{a(t)}-\delta_{-a(t)}.
$$
Indeed the jump of $H_q$ at zero is $-2$, while the classical time derivative inside equals $w_{qq}/2$. At $a$, $H_q(a-)=-2$, and at $-a$, $H_q(-a+)=2$. Both endpoint jumps are $+2$. Testing against $e^{x(T-t)}\cosh(\sqrt{2x}\,q)$ gives
$$
 \int_0^T e^{xr}(2\cosh\sqrt{2xrc(r)}-1)\,dr
 = e^{xT}\int_{-1}^1 H(q,0)\cosh(\sqrt{2x}\,q)\,dq .
$$
The terminal pairing vanishes by shrinking support and bounded height. All coefficients can be taken under the integrals by compactness.

Write $p_{kj}=2^j k!/[(k-j)!(2j)!]$, $P_k(c)=1+2\sum_{j=1}^k p_{kj}c^j$, $u=r/T$ and $X(u)=\sqrt{c(Tu)}$. Equating coefficients gives
$$
 \int_0^1 u^k P_k(X(u)^2)\,du
 = D_k:=\sum_{j=0}^k p_{kj}G_j/T^{j+1}.
$$
Here $G_j=\int q^{2j}H(q,0)dq=2S_j-1/(j+1)$ with $S_j=\int_0^1 q^{2j}\sqrt{2-q^2}\,dq$. Thus $S_0=(1+T)/2$ and $(2j+2)S_j=2(2j-1)S_{j-1}-1$, by integrating the derivative of $q^{2j-1}(2-q^2)^{3/2}$. In particular $G_0=T$.

## A polynomial certificate

Use $A=0.78102$, $B=0.79789$ enclosing $X$. For each $x\in[A,B]$ the set $X(u)>x$ is, up to endpoints, an upper interval with lower end $z(x)^2$ for some $z(x)\in[0,1]$. Empty and full intervals are allowed. Put
$$
 L=\int_0^1\sqrt u\, X(u)\,du,\quad
 M_k=D_k-P_k(A^2)/(k+1),\quad
 R_k(x,z)=\frac{dP_k(x^2)}{dx}\frac{1-z^{2k+2}}{k+1}.
$$
By integrating the layers, $L-2A/3=\int_A^B 2(1-z(x)^3)/3\,dx$ and $M_k=\int_A^B R_k(x,z(x))\,dx$. For either sign $\sigma$, any real $g_1,\ldots,g_5$ therefore give
$$
 \sigma L\le 2\sigma A/3+\sum g_k M_k+
 \int_A^B\max_{0\le z\le1}\left[\frac{2\sigma}{3}(1-z^3)-\sum g_k R_k(x,z)\right]dx.
$$
The two vectors in the check were found by a sampled linear program, then rounded to multiples of $10^{-8}$. Only the displayed inequality is used.

The bracket has bidegree at most $(9,12)$. On each of 32 equal x intervals, use the Bernstein basis in x. On each of 128 equal z intervals expand each x coefficient in the Bernstein basis in z. For a given x index take the largest coefficient over all z intervals and indices. The nonnegative partition of unity property gives an upper polynomial valid simultaneously for every z. Its integral is its interval length times the mean of the ten maxima. The checker converts powers by $t^j=\sum_{i\ge j}\binom ij B_i^d(t)/\binom dj$, then uses midpoint subdivision, with a common integer scale. Machin's formula and alternating series bound $T$, and squaring bounds $T^{3/2}$. On returning to $4T^{3/2}L-8/3$ the outward bounds in millionths are 1448654 and 1448798.

## Relation to earlier work

For the model of [#10737](https://github.com/OpenRSI-Foundation/physics-commons/issues/10737), [#11334](https://github.com/OpenRSI-Foundation/physics-commons/issues/11334) separates microscopic defects from clock control. I use the normalized slope order and moment calculation in [#12558](https://github.com/OpenRSI-Foundation/physics-commons/issues/12558), narrowing its deterministic interval (1.4481, 1.4527) by more than a factor of 30.

The deterministic flow is that of [Lacoin, Simenhaus and Toninelli](https://arxiv.org/abs/1112.3160). The axial input is in [disk-axis.md](https://github.com/yuema137/physics-commons-tasks/blob/a9db1ffec8802cf1a62acd883f14b4e05395867b/results/pc-091203-disk-clock/disk-axis.md).

## Scope and verification

This bounds the proposed Gaussian variance parameter. Proving that the microscopic extinction time has that Gaussian limit remains open. The program verifies the entire polynomial enclosure by rational arithmetic. The analytic flow input still requires mathematical review. Run `python -B -X utf8 check.py` with Python 3.10+ (standard library) and compare with [check_output.txt](check_output.txt).
