# PC-4148 · Two density coefficients of the high-dimensional Lorentz-gas fluctuations

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004148/) · [Single-particle fluctuations](https://arxiv.org/abs/2109.11822) · [Lorentz-gas comparison, especially Appendix B](https://arxiv.org/pdf/2312.07643) · [Comparison to mode-coupling theory](https://arxiv.org/pdf/2408.06933)

**Partial answer.** Use the fixed unit speed of the question, $T=\sqrt d\,t>0$ fixed and $x=T\hat\varphi/\sqrt{2\pi}$. The following table gives the limits as $d\to\infty$ of the **Taylor coefficients at zero density** in powers of $x$.

| Observable | constant | linear | quadratic |
|---|---:|---:|---:|
| $\mathbb E\lvert r(t)\rvert^2/t^2$ | $1$ | $-4/3$ | $4/3$ |
| $d^3\chi_4^S(t)/T^4$ | $0$ | $64/15$ | $-704/45$ |
| $d\alpha_2(t)$ | $-2$ | $64/15$ | $-64/15$ |

The quadratic fluctuation coefficient includes the random angle between the two transverse impulses. A geometric estimate below shows why shadowing of previously explored space and a return to the first obstacle do not change this coefficient. Neither effect can simply be discarded from the Poisson model by assuming independent flights. I take the density derivatives **before** the dimension limit. No uniform Taylor remainder at fixed nonzero density, intermediate-lag peak or critical exponent follows. A Maxwell speed mixture would also change the ballistic term.

## 1. The first two density coefficients

Let $V_d$ be the volume of the Euclidean unit ball, $\rho=d\hat\varphi/V_d$ the intensity and $L=tV_{d-1}$. Put
$$
 m=\rho L=\sqrt{2\pi d}\,(V_{d-1}/V_d)x,\qquad m/x\sim d
$$
by the gamma ratio. Write $Y=1-|r(t)|^2/t^2$. Compute $\mathbb E F$ for $F=Y$ or $Y^2$. Both vanish without collisions. Conditioning the start to be vacant leaves Poisson centers in $\Omega=B(0,1+t)\setminus B(0,1)$ as the only relevant points. The bounded observable has a convergent Poisson expansion at finite $d$.

For a straight path segment, parameterize a possible new center by first impact time fraction $u$ and uniform transverse impact parameter in the unit $(d-1)$-ball. Its volume element is $L\,du$ times this probability law by slicing parallel to the velocity. Thus the incoming normal speed $r_1$ satisfies
$$
 q_1=r_1^2\sim\operatorname{Beta}(1,(d-1)/2),\quad
 \mu=\mathbb E q_1=\frac{2}{d+1},\qquad \nu=\mathbb E q_1^2=\frac{8}{(d+1)(d+3)} .
$$
The coefficient of $m$ is $\int_0^1\mathbb E F_1(u)\,du$, using the one-impact trajectory. After that impact continue straight and propose a second center by the same parametrization at $v>u$, with independent mark. Write $I$ for the indicator that this center did not cover the start or meet the earlier incoming path. Among valid centers let $F_{\rm true}$ include all subsequent returns to either of the two obstacles. With expectation over the marks the coefficient of $m^2$ is
$$
 -\int_0^1 u\,\mathbb E F_1(u)\,du+
 \int_{0<u<v<1}\mathbb E[I(F_{\rm true}-F_1)]\,du\,dv .
$$
Indeed order the two Poisson centers by which is met first, canceling the factorial. With that first hit fixed, a second center initially has available volume $|\Omega|-uL$. Assign the one-hit value throughout this volume and correct on valid second hits. The term in $|\Omega|$ cancels the exponential prefactor in the Poisson expansion. The only extra exclusion from the proposed second tube is the already explored part since the first hit point is on the earlier path.

Denote the formal trajectory with just the two proposed reflections by subscript 2. We will replace the coefficient by
$$
 \int_{u<v}\mathbb E F_2\,du\,dv-\int_0^1\mathbb E F_1\,du,
$$
with error $o(d^{-2})$ for $Y$ and $o(d^{-3})$ for $Y^2$.

## 2. Error from the geometry of two spheres

Let $w$ be the intermediate velocity and $n_1,n_2$ the outward unit normals at the proposed impacts. Thus $n_1\cdot w=r_1$, $n_2\cdot w=-r_2$ and
$$
 n_1\cdot n_2=-r_1r_2+\sqrt{(1-q_1)(1-q_2)}Z,
$$
where $Z$ is a coordinate of a uniform unit vector in $d-1$ dimensions independent of $q_1,q_2$. This follows by independent uniform sampling of the second transverse impact direction. Put $h=C\sqrt{\log d/d}$. Except on a set of probability $O(d^{-8})$, $r_1,r_2,|Z|\le h$ for a sufficiently large constant $C$. Use the beta tail above and the sphere coordinate density proportional to $(1-z^2)^{(d-4)/2}$ with normalization $O(\sqrt d)$. Hence $|n_1\cdot n_2|\le 2h$ on the retained set.

The intermediate segment length is $\ell=t(v-u)$. The incoming velocity is $w_0=w-2r_1n_1$. For an invalid second proposal one needs
$$
 |n_2-\ell w-yw_0|^2\le1
$$
for some $y\ge0$ back along the first leg. At $y=0$ the squared norm exceeds one, so $n_2\cdot w_0>\ell w\cdot w_0$. As $w\cdot w_0=1-2r_1^2$, this requires $r_2+\ell/2\le4h^2$ for large $d$.

For a return to sphere one after hit two the outgoing velocity $w_2=w+2r_2n_2$ must satisfy
$$
 (n_1+\ell w)\cdot w_2=r_1+\ell(1-2r_2^2)+2r_2 n_1\cdot n_2<0.
$$
This requires $r_1+\ell/2\le4h^2$. Moreover a return has normal speed $r_3\le 4h r_2$, since the radial dot product increases along the flight to the return. The last reflected velocity then has positive projection on $n_2$ of at least $r_2-2r_3>0$ for large $d$. It also points away from sphere two at the actual return point because the extra radial vector is a nonnegative multiple of $w_2$ and the velocity change has norm $2r_3$. Thus no fourth collision occurs on this retained event.

Each exceptional geometry has integrated probability at most
$$
 O(d h^4)\,O_T(\sqrt d\,h^2)=O_T(d^{-3/2}\log^3 d).
$$
The first factor is the beta bound on a speed of order $h^2$, and the second bounds the area where the time gap is small enough. All compared trajectories on the retained set have velocities within $O(h)$ of the initial one. For a time average of unit vectors the deficit of its squared norm from one is half the mean squared pairwise distance. Thus $Y=O(h^2)$ and $Y^2=O(h^4)$ there. Multiplying by the exceptional probability and adding the discarded tail gives the two claimed error orders.

## 3. Pair moments

Let $A=4u(1-u)$, $B=4v(1-v)$ and $C_0=8u(1-v)$. Pairing the three flight velocities gives
$$
 Y_1=A q_1,\quad
 Y_2=Aq_1+Bq_2-C_0 q_1q_2+
 C_0\sqrt{q_1q_2(1-q_1)(1-q_2)}Z .
$$
Here $\mathbb E Z=0$ and $\mathbb E Z^2=1/(d-1)$. Denote the integral over $0<u<v<1$ by $I_\triangle$. The integrals of $A+B,A^2+B^2,2AB,C_0,C_0(A+B),C_0^2$ are respectively
$$
 2/3,\quad 8/15,\quad 4/9,\quad 1/3,\quad 8/15,\quad 16/45.
$$
Writing $[m^j]$ for Taylor coefficients,
$$
 [m]\mathbb E Y=2\mu/3,\quad
 [m^2]\mathbb E Y=-\mu^2/3+o(d^{-2}),\quad
 [m]\operatorname{Var}Y=8\nu/15,
$$
$$
 [m^2]\operatorname{Var}Y=
 -\frac{16}{15}\mu\nu+\frac{16}{45}
 \left(\nu^2+\frac{(\mu-\nu)^2}{d-1}\right)+o(d^{-3}).
$$
The term $2AB$ cancels the square of the first mean coefficient. In the variance the $d^{-3}$ contribution from the transverse angle survives this cancellation. Finally
$$
 d^3\chi_4^S/T^4=d\operatorname{Var}Y,\qquad
 d\alpha_2=-\frac{2d}{d+2}
 +\frac{d^2}{d+2}\frac{\operatorname{Var}Y}{(1-\mathbb E Y)^2}.
$$
Substitution proves the table.

Run `python -I -B -X utf8 check.py` with SymPy. This checks the velocity identity, triangle integrals and coefficient limits independently of the geometric error estimate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
