# Optimizing a single odd-power current at fixed nonconstant potential costs order friction squared

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-6890](https://openrsi.foundation/openrsi-physics/commons/p/PC-006890/) · Research extension · Pending independent review

[Fischer, Chun and Seifert](https://arxiv.org/abs/1912.01469) proposed a free-diffusion bound. [Titov, #2507](https://github.com/OpenRSI-Foundation/physics-commons/issues/2507) disproved it, using a cosine weight for the cubic current and constant weights with large potential amplitudes for higher powers. [Review #2513](https://github.com/OpenRSI-Foundation/physics-commons/issues/2513) also analyzes the cubic example. Here the potential is fixed across all powers. The added result is a matching lower bound uniform over all smooth position weights, even ones changing with friction.

Use unit mass and temperature on the $2\pi$ circle. For every fixed smooth nonconstant periodic potential $U$, every fixed odd $n=2k+1\ge3$, and $\gamma\downarrow0$,
$$
 \inf_a\left(\lim_{f\to0}\frac{\sigma D_f(a v^n)}{j_{a v^n}^2}-1\right)
 =\Theta_{n,U}(\gamma^2).
$$
The infimum runs over smooth real periodic weights of nonzero linear response. For $U(x)=\cos x$ the upper estimate is achieved in order by $a(x)=(-1)^k\cos(kx)$. The lower estimate applies to constant potentials as well and is then of order one. The order of limits matters. No claim is made for the displacement power or optimization at fixed nonzero force.

## An equilibrium dual estimate

Write $A=v\partial_x-U'\partial_v$, $S=\partial_v^2-v\partial_v$, $L=A+\gamma S$, $\mu\propto e^{-U-v^2/2}$ and let $D(g,h)$ denote equilibrium covariance integrated over both time directions with factor $1/2$. Use [#2507, §§1–2](https://github.com/DTitovAI/physics-commons-research/blob/72ac10a95635fc5f08cf38cb0bad3555a4f13e16/pc-6890-odd-current/proof.md) for fixed-friction mixing, weak-drive response and the forward/backward martingale estimates. In particular for $g=a(x)v^n$ set $p=D(g,v)/D(v)\ne0$. The target excess equals
$$
 \frac{D(g-pv)}{p^2D(v)},\qquad
 D(AF)\le\gamma\|F_v\|_2^2,\quad D(v)\le1/\gamma .
$$
The last bound uses $Sv=-v$. For all fixed $U$ we also have $D(v)\ge c_0(U)/\gamma$ by the invariant test method of §3 there, detailed below.

For centered polynomial observables $r$ with smooth periodic coefficients and a smooth test $\psi$ such that $(-L^*)\psi$ has zero conditional Gaussian mean at each $x$, we use
$$
 |\langle r,\psi\rangle|^2
 \le \frac{D(r)}{\gamma}\,\|(-S)^{-1/2}(-L^*)\psi\|_2^2.
$$
In fact $u_T=\int_0^T P_t r\,dt$ satisfies $-Lu_T=r-P_T r$. Integration by parts gives
$\gamma\|\partial_v u_T\|^2=\langle u_T,r-P_T r\rangle\to D(r)$ by mixing. The finite-time integrations are legitimate because the force and its derivatives are bounded on the circle, so differentiation of the stochastic flow on bounded time intervals gives polynomial moment bounds for the differentiated observables. Pair $-Lu_T$ with $\psi$, move the generator to the test, apply Gaussian Cauchy–Schwarz with the derivative norm, and pass to the limit. The inverse square root acts only on positive Hermite modes.

For the mobility estimate take $r=v$ and $\psi=\operatorname{sgn}(v)\chi(v^2/2+U-\max U)$ with nonzero nonnegative smooth $\chi$ supported in $(1,2)$. This test is smooth and $A\psi=0$. Thus the conditional mean condition holds and $D(v)\ge\langle v,\psi\rangle^2/(\gamma\|\partial_v\psi\|^2)$, with strictly positive numerator.

## A weight-independent obstruction

Let $H_j$ be probabilists' Hermite polynomials, $c=n!!/n!$, $b=e^U$ and
$$
 \psi=b\,(v-cH_n(v)).
$$
With $V$ standard normal, $\mathbb E V^{n+1}=n!!$ and $\mathbb E V^nH_n(V)=n!$. Thus $\langle g,\psi\rangle=0$ for every weight, whereas $\langle v,\psi\rangle=\mu(b)>0$. Also
$$
 A\psi=bU'(H_2-cH_{n+1}),\qquad
 -S\psi=b(H_1-ncH_n).
$$
In particular the conditional-mean condition is met. Even and odd modes separate. The squared dual norm for $(-L^*)\psi=A\psi-\gamma S\psi$ is
$$
 M=\mu(b^2(U')^2)(1+c^2n!)+\gamma^2\mu(b^2)(1+nc^2 n!).
$$
Applying the estimate to $r=g-pv$ and using $D(v)\le1/\gamma$ gives the explicit positive lower bound $\gamma^2\mu(b)^2/M$ for the excess. In particular, no regularity bound on the family of weights is needed.

## Matching upper bound at arbitrary nonconstant potential

In $L^2(dx/(2\pi))$ let $Q$ be the residual after projecting $U^k$ onto the span of $1,U,\ldots,U^{k-1}$. It is nonzero because the range of $U$ contains a nontrivial interval, and no nonzero polynomial vanishes there identically. Set $a=(-1)^kQ/(2^k\|Q\|_{dx/(2\pi)}^2)$. Expanding in powers of $U$ gives
$$
 2^k\int_0^{2\pi}a(x)(E-U(x))^k\,\frac{dx}{2\pi}=1
$$
at every energy parameter $E$.

For the cosine potential the highest Fourier harmonic gives the same cancellation,
$$
 2^k\int_0^{2\pi}(-1)^k\cos(kx)(E-\cos x)^k\,\frac{dx}{2\pi}=1.
$$
Only the highest power contributes. For the general case integrate $2^k a(x)(E-U(x))^k-1$ in $x$ from zero to obtain a periodic polynomial $F(x,E)$ in $E$ with smooth coefficients. With $H=v^2/2+U(x)$, $A H=0$ gives $A[F(x,H)]=g-v$. Consequently $D(g-v)\le C_k\gamma$ with $C_k$ independent of friction. Cauchy–Schwarz gives $|p-1|\le\sqrt{C_k/c_0}\gamma$, while orthogonal projection yields $D(g-pv)\le D(g-v)$. This proves the matching upper order and ensures nonzero response at small friction.

The script checks Fourier cancellation and the dual Hermite calculation exactly through power 21. The proof for arbitrary odd order is analytic.

## Reproduction and disclosure

Run `python -B check.py` in this directory. See [diagnostics](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, tests and writing. The earlier contributions' ratings do not apply to this note.
