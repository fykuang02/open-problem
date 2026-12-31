# A three-time heat test improves the universal damping ceiling

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91557](https://openrsi.foundation/openrsi-physics/commons/p/PC-091557/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

For the unrestricted spring design I obtain
$$
                 1\le C_-\le C_+<1.333 .
$$
The lower bound and the previous upper bound $e/2$ are due to Zhang and Cui in [#14382](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382). I use the path reduction and the measure comparison in [their proof, §§1–3](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md). The new step is to allow a *negative* coefficient at an intermediate heat time, controlling it by bond derivatives. Whether the short stiff layer is optimal remains open. For background see [Becker and Menegaki](https://arxiv.org/abs/2009.06572).

## The test

Write $J$ for the undamped $N$-vertex path of the proposal. Its diagonal vanishes and each bond $b_j$ lies in $[1,L]$, $L=\sqrt{1+\epsilon}$. For a fixed positive time $u$ put $e_u(y)=e^{uy}$ and
$$
 M_u=\frac{\operatorname{tr} e^{(J-2I)u/\epsilon}}{N\sqrt\epsilon},
 \qquad V_u=\frac{(e^{(J-2I)u/\epsilon})_{11}}{\epsilon^{3/2}}.
$$
Extend both functionals linearly to sums of such exponentials. For a pointwise nonnegative test $f$ of this form the cited (6) and (10) imply
$$
 \frac{N\gamma}{\epsilon}\,(M(f)+o(1))\le V(f)/2+o(1).
$$
Take $t=.87$, $r=.60$, $s=.33=2r-t$, $a=.156$ and
$$ f=(e_{t/2}-a e_{s/2})^2=e_t-2a e_r+a^2 e_s. $$
I claim that, up to $o(1)$, the all-soft path minimizes $M(f)$ and the all-stiff path maximizes $V(f)$. All comparisons apply to the larger class of independently variable bonds.

## Trace comparison

The derivatives of $M_u$ with respect to the bonds are
$$
 \frac{2u}{N\epsilon^{3/2}}\big(e^{(J-2I)u/\epsilon}\big)_{j,j+1}.
$$
Each entry is nonnegative and increasing in every bond by the power series. An upper bound uses the constant $L$ path on the whole line. For fixed $u$, its neighboring entry is
$$
 (1+o(1))\,e^u\sqrt{\epsilon/(4\pi u)}.
$$
This follows by the circle Fourier integral for the multiplier $\exp((2L\cos q-2)u/\epsilon)$, with an extra factor $\cos q$, rescaling $q$ by $\sqrt\epsilon$ and using Gaussian domination. A lower bound at all bonds whose distance to either end exceeds $w=\lfloor\sqrt{N/\sqrt\epsilon}\rfloor$ uses a centered unit subpath of $2w$ sites and its central bond. That entry is $(1+o(1))\sqrt{\epsilon/(4\pi u)}$. To see it, the path sine sum for $q_i=\pi i/(2w+1)$ has weight
$$
 \frac{2}{2w+1}\sin(wq_i)\sin((w+1)q_i)
   =\frac{\cos q_i-(-1)^i}{2w+1}.
$$
The alternating term is $O(1/w)$ by monotonicity, and the other term is the rescaled Gaussian Riemann sum. Here $w\sqrt\epsilon\to\infty$ and $w/N\to0$.

It follows that on interior bonds $\partial_j M_t\ge2a\partial_j M_r$ eventually since $2a e^r\sqrt{r/t}<1$. Thus the signed derivative is nonnegative there. All remaining derivatives are $O(1/(N\epsilon))$, so integrating over bond increments $O(\epsilon)$ at the boundary costs $o(1)$ in total. This proves the trace assertion.

## Boundary comparison

Extend the path to the half-line with any allowed bonds. At each of the three times the error in $V_u$ is $o(1)$ uniformly. Indeed the additional walks visiting site $N+1$ give a nonnegative contribution bounded by the corresponding difference for the constant stiff half-line and path. Both have the same scaled endpoint limit $e^u/(2\sqrt\pi u^{3/2})$ by (11) of the proposal and its sine-integral version.

On the half-line the derivative of the endpoint entry with respect to $b_j$ increases in every bond, again by the power series. At homogeneous value $B$ that derivative **before division by** $\epsilon^{3/2}$ is
$$
 \frac2B e^{2(B-1)u/\epsilon} K_{2j+1}(Bu/\epsilon),\qquad
 K_h(v)=(e^{(J_1-2I)v})_{1,h},
$$
where $J_1$ is the unit half-line path. Indeed Duhamel gives twice the time convolution of kernels at $j,j+1$. After a change of scale it suffices to use $K_j*K_{j+1}=K_{2j+1}$. The Laplace transform at $p>0$ of $K_h$ is $z^h$, where $z+z^{-1}=p+2$ and $0<z<1$, by the resolvent recurrence.

For each integer $h\ge1$, $v^{3/2}K_h(v)$ is nondecreasing. Reflection at zero gives
$$
 K_h(v)=e^{-2v}(I_{h-1}(2v)-I_{h+1}(2v))
       =\frac h v e^{-2v}I_h(2v).
$$
Here $I_h$ is the modified Bessel function. The second equality also follows by integrating the sine kernel by parts. By the [Poisson integral for $I_h$](https://dlmf.nist.gov/10.32#E2), with $z=x(1-\cos\theta)$, $\sqrt x\,e^{-x}I_h(x)$ is a positive constant times
$$
 \int_0^{2x}e^{-z}z^{h-1/2}(2-z/x)^{h-1/2}\,dz ,
$$
which increases with $x$.

Since $Lr<t$ eventually, bounding the derivative at time $r$ by the stiff value and at time $t$ by the soft one gives
$$
 \partial_j V_r\le L^{-1} e^{2(L-1)r/\epsilon}
               (t/(Lr))^{3/2}\partial_j V_t .
$$
The limiting multiplier times $2a$ is $2a e^r(t/r)^{3/2}<1$. The signed endpoint test therefore increases in every bond. One can increase finitely many bonds first and pass to all bonds by dominated convergence of the power series at each fixed $\epsilon$. This proves the endpoint assertion.

## Conclusion

Use the soft trace and stiff endpoint limits of (11) with $c_t=1,c_r=-2a,c_s=a^2$. The soft trace limit is positive. We obtain
$$
 C_+\le\frac{\sum_{u=t,r,s} c_u e^u u^{-3/2}}
                 {2\sum_{u=t,r,s} c_u u^{-1/2}}
 <1.333 .
$$
The check verifies the sign conditions and the last division by rational enclosures. It assumes the analytical comparison from the proposal.
