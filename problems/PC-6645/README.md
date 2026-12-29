# A sharp logarithmic volume regularity test for the third-law derivative

Partial result for [PC-6645](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6645)

Feng-Yuan Kuang, Huazhong University of Science and Technology

A low-temperature measurement of heat capacity across volumes can replace a curvature-sign assumption on pressure. For a logarithmic modulus of continuity of the rescaled heat capacity, the exponent must exceed **two** for the uniform implication proved here. At two it can fail even with heat capacity of order $T$ and stiffness increments of order $T^2$.

Use the equilibrium framework of [Lieb and Yngvason](https://arxiv.org/abs/cond-mat/9708200) with the constant boundary entropy of [Wreszinski and Abdalla](https://arxiv.org/abs/0710.4918). [Titov, #7044](https://github.com/OpenRSI-Foundation/physics-commons/issues/7044) gives a one-sided stiffness-slope test and a stiffness-increment test with pressure convexity or concavity along one isochore. That work also shows failure of power bounds alone. The new test allows both signs of pressure curvature, uses no temperature derivative of stiffness and controls the spatial resolution needed in calorimetry.

## 1. Assumptions and conclusion

Take a positive-temperature smooth single-phase chart with specific Helmholtz energy $f(v,T)$, $s=-f_T$, $p=-f_v$, heat capacity $c=-Tf_{TT}>0$ and bulk modulus $K=vf_{vv}>0$. Let $s(v,0)=s_0$ independent of volume, and assume the cold energy $f_0(v)=f(v,0)$ is twice differentiable with continuous second derivative. Fix $J=[v_*-r,v_*+r]$ inside the volume domain. Assume uniformly there, at small positive temperature,

$$
c(v,T)\le A T^a,\qquad
|K(v,T)/v-f_0''(v)|\le B T^b,
\qquad a>0,\quad b\ge0,\quad a+b>1.
$$

In addition assume that, for $0<|u|\le r$,

$$
|c(v_*+u,T)-c(v_*,T)|\le
\frac{A_1 T^a}{(1+\log(r/|u|))^q},\qquad q>2 .
\tag{1}
$$

Only one reference volume is used. This compares differences of two specific heats at the **same** temperature. Ordinary uniform Hölder continuity after dividing by $T^a$ suffices.

Then, with constants depending on these local bounds,

$$
|s_v(v_*,T)|=|p_T(v_*,T)|
\le C T^{\min\{a,(a+b-1)/2\}} .
\tag{2}
$$

For an extensive entropy at fixed particle number the derivative with respect to specific volume acquires just the fixed particle-number factor.

## 2. Anisotropic telescoping rectangles

Subtract the cold tangent and put $g=f-f_0+s_0T$. Integrating $s_T=c/T$ from zero gives $|g_T|\le AT^a/a$. On $[T,2T]$ we have $|g_{vv}|\le C T^b$, and the volume difference of $g_{TT}$ is bounded by (1) divided by the running temperature. All derivatives here are taken at positive temperature.

Write $\Delta_h^v g(v,T)=g(v+h,T)-g(v,T)$ and similarly for temperature. Consider

$$
M(h,k)=\frac{\Delta_h^v\Delta_k^T g(v_*,T)}{hk}.
$$

Choose $m=\max(0,(a+1-b)/2)$, $h_0=r T^m$ in fixed dimensionless units with $T<1$, and $k_0=T/8$. For $n\ge0$ use

$$
h_n=h_0 4^{-n},\qquad
k_n=k_0 4^{-n}(1+n/N)^{q/2},
$$

where a fixed sufficiently large integer $N$ ensures $k_{n+1}\le k_n/2$. The initial value satisfies $|M(h_0,k_0)|\le C T^a/h_0$.

First change $h_n$ to $h_{n+1}$ at fixed $k_n$. At each of the two temperatures, both secant slopes in volume differ from the derivative by at most $C T^b h_n$ by Taylor's theorem. Hence this change in $M$ costs at most $C T^b h_n/k_n$. Next change $k_n$ to $k_{n+1}$ at the new volume scale. Use Taylor's theorem in temperature on the **difference** $\Delta_{h_{n+1}}^v g$, whose second temperature derivative is bounded by $C T^{a-1}(1+n)^{-q}$ by (1). The cost is at most $C T^{a-1}(1+n)^{-q} k_n/h_{n+1}$. Consequently

$$
|M(h_{n+1},k_{n+1})-M(h_n,k_n)|
\le C(1+n)^{-q/2}(T^{b-1}h_0+T^a/h_0).
$$

The sum converges. At fixed $T>0$ the rectangular differences converge to $g_{vT}(v_*,T)$. Balancing the two powers, with the volume step capped at $r$, gives (2). This controls the boundary without differentiating an entropy limit.

## 3. Why exponent two fails

Here is a smooth and thermodynamically stable counterexample at $a=1,b=2,q=2$. Take $v_*=2$, $r=1$, $x=v-2$ and a smooth cutoff $\chi$ equal to one on $[-1/2,1/2]$, vanishing outside $(-1,1)$. Put $\psi(z)=z\chi(z)$. Take $T_j=4^{-j}$ for $j\ge1$ and use

$$
h_n=4^{-n},\qquad k_{jn}=T_j(n+1)h_n/8,\qquad
A_{jn}=T_j/(n+1),\qquad
m_j=2\cdot4^j,\quad N_j=2^{m_j}-1 .
$$

For a sufficiently small fixed $\epsilon>0$ set

$$
f(v,T)=\tfrac12 x^2-\tfrac12 T^2+
\epsilon\sum_{j\ge1}\sum_{n=1}^{N_j}
 A_{jn}h_n k_{jn}\,
 \psi(x/h_n)\psi((T-T_j)/k_{jn}).
\tag{3}
$$

The sums are locally finite at positive $T$. The outer temperature windows are disjoint, and each lies at $T\asymp T_j$. At any fixed point, among the terms for one $j$, at most one has nonzero second volume derivative since $\psi''$ is supported in $1/2\le |z|\le1$. The same holds for the second temperature derivative since successive $k_{jn}$ decrease at least by a factor two and cutoff derivatives vanish at the endpoints. Thus the pure derivative changes, up to cutoff constants times $\epsilon$, are bounded by

$$
A_{jn} k_{jn}/h_n=T_j^2/8,\qquad
A_{jn} h_n/k_{jn}=8/(n+1)^2
$$

respectively. The sum of first temperature derivatives of the bumps is bounded by a constant times $\epsilon\sum_n A_{jn}h_n=O(\epsilon T_j)$. The energy perturbation itself is uniformly $O(\epsilon T_j^2)$. This verifies the cold energy and zero entropy limit, the mechanical bound and $c\asymp T$ with strict stability at small fixed $\epsilon$.

At $x=0$ the thermal second-derivative perturbation vanishes. Away from zero its absolute size at an active scale is bounded by

$$
C\epsilon(n+1)^{-2}|x|/h_n,\qquad |x|\le h_n .
$$

Write $|x|=h_n e^{-w}$, $w\ge0$. Since $(1+n\log4+w)^2e^{-w}/(n+1)^2$ is bounded, this proves (1) at exponent two. The same example obeys every weaker positive logarithmic power.

Yet at $(2,T_j)$ **all** the mixed derivatives add. Their sum is

$$
f_{vT}(2,T_j)=\epsilon T_j\sum_{n=1}^{N_j}\frac1{n+1}\in[\epsilon,2\epsilon].
$$

Group $n+1$ in dyadic blocks $(2^l,2^{l+1}]$, each contributing between $1/2$ and one. At temperatures between successive outer windows $f_{vT}=0$. The Maxwell derivative therefore fails to converge.

For completeness, $c>0$ makes $T\mapsto s$ locally invertible. The specific energy $e=f+Ts$ in variables $(s,v)$ has $e_{ss}=T/c>0$ and Schur complement $f_{vv}>0$ by implicit differentiation. It is strictly convex on the single-phase domain, which here may be taken with $1<v<3$, $s>0$ by using the unperturbed formula above the windows. Its extensive perspective $N e(S/N,V/N)$ has the usual convexity and homogeneity. The example does not use a mechanical instability or a residual entropy varying with volume.

[check.py](check.py) tests the exact scale identities and block bounds without enumerating the exponentially many bumps. See [output](check_output.txt) and [record](log.md). This threshold refers to a guarantee from the stated bounds. There is no necessity claim for individual materials.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
