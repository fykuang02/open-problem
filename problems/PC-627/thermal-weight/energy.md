# A square bound for the energy response

In the notation of [Domination](domination.md), write $G_\beta$ for the two-point function and $G_c$ for its critical value. We use the same normalization of the bonds. At each subcritical temperature,
$$
 \boxed{\quad
 \sup_w|\partial_\beta G_\beta(w)|^2
 \le C_J\,\partial_\beta\log\chi .
 \quad}                                                       \tag{1}
$$
In particular the zero-field energy per site in our sign convention is $U=\sum_i J_iG_\beta(e_i)$ and the dimensionless specific heat is $\beta^2 U'$. For every $1<s_1<s_2$,
$$
 \int_{b_J(s_1)}^{b_J(s_2)}
       \left(\sup_w|\partial_\beta G_\beta(w)|\right)^2d\beta
 \le C_J\log(s_2/s_1).                                        \tag{2}
$$
This bounds the integral on every fixed-ratio susceptibility interval, irrespective of how narrow it is in temperature. It bounds the specific heat in the same integral norm up to constants. It does not give a pointwise power law in temperature.

## 1. A concentration estimate using both sink marginals

Fix any distinct roots $a,b$, with $x=b-a$, and write $p_c(u)=G_\beta(u-c)/s$. For the joint law $D$ in [Domination §1](domination.md), dropping the disconnection requirement gives
$$
 D_{uv}\le\frac{p_a(u)p_b(v)+p_b(u)p_a(v)}{2A(x)}.
$$
Consequently the auxiliary law $r=2q-p_a$ satisfies
$$
 0\le r(v)\le [p_a(v)+p_b(v)]/A(x),\qquad \sum_v r(v)=1.         \tag{3}
$$
The point of the following argument is to use (3) on only one factor of the product bound for $D$.

More generally suppose that for some $p>2$ and constant $C$,
$$
 \#\{y:G_c(y)>t\}\le C t^{-p},\qquad 0<t<1 .
$$
This holds unconditionally for $p=3$ by [Field counts (6)](../layer-comparison/field-counts.md), using the infrared bound. By summing level sets, the $G_\beta$-mass of any $m$ sites is at most $C' m^{1-1/p}$, since one can integrate $\min(m,C t^{-p})$ over $0<t<1$. This applies to every translate by Griffiths monotonicity. For any $z$, apply (3) to the set where $G_\beta(v-z)>t$. We obtain
$$
 \Pr_{v\sim r}\{G_\beta(v-z)>t\}
 \le\min\left(1,\frac{C'}{s A(x)t^{p-1}}\right).
$$
Integrating in $t$, splitting at $(C'/(s A(x)))^{1/(p-1)}$ when this is below one, gives a bound $C''[s A(x)]^{-1/(p-1)}$ on $\mathbb E_r G_\beta(v-z)$. Apply [Domination (3)](domination.md) to the pairs $(u,u+w)$, keeping the expectation over $r$ in both terms. Uniformly in $w$,
$$
 sP_x(w)\le C'''\,[s A(x)]^{-1/(p-1)} .                         \tag{4}
$$
This applies to every root displacement. The constants for $p=3$ depend only on the shape.

## 2. Thermal and critical consequences

Put $a=(p-2)/(p-1)$. By [Kernel (1)](../signed-drift/kernel.md),
$$
 0\le\partial_\beta G_\beta(w)
   = 2s^2\sum_i J_i A(e_i)P_{e_i}(w)
   \le C\sum_i J_i[s A(e_i)]^a
   \le C_J(\partial_\beta\log s)^a .                            \tag{5}
$$
The last step uses concavity and $\partial_\beta\log s=2s\mathcal A$. This proves (1) and (2) when $p=3$.

Since $\mathcal A\ge c_J s^{-1/2}$ by [Thermal §§1–2](../fixed-ratios/thermal.md) and the infrared bubble bound $\sum G_\beta^2\le C_J\sqrt s$ (integrate $\min(s,C_J/|k|^2)^2$), division by $\partial_\beta s$ and integration give
$$
 0\le G_c(w)-G_{b_J(s)}(w)\le C_J s^{-1/4}                    \tag{6}
$$
uniformly in $w$. Here we used $p=3$, so $\partial_s G_{b_J(s)}(w)\le C_J s^{-5/4}$. The limit is the critical free row by domain monotonicity and continuity in every finite box, followed by exhaustion.

For context, (6) also follows from [Regularity (1)](../layer-comparison/regularity.md) and $\beta_c-b_J(s)\le C_J/\sqrt s$. The distinction here is the differential control in (4)–(5), which is used in [Modes §1](modes.md). The earlier regularity bound controls the **integrated** energy increment even across criticality.

Write $t=\beta_c-\beta$. If the disordered specific heat has a logarithmic power $\alpha$ (it is $t^{-\alpha+o(1)}$), then $\alpha\le1/2$. Indeed the integral of its square between distances $t$ and $2t$ is at most $O_J(\log(1/t))$ by (2) and $\chi(\beta_c-t)\le C_J t^{-2}$ from the thermal bounds. More generally (5) gives $\alpha\le(p-2)/(p-1)$ by integrating the $1/a$ power. In the notation of [Field counts](../layer-comparison/field-counts.md), one can take every $p>P=\max(2,p_+)$ and then let $p$ decrease to $P$. The same exponent implication follows from the earlier uniform regularity estimate by integrating the specific heat itself. None of these implications assumes an exponent exists at a different shape.

## 3. A limitation for thermal comparison

For example at each shape write $L_s=\partial_s G_{b_J(s)}$. Equation (1) gives a lower bound on the actual width density,
$$
 b'_J(s)\ge c_J\,s\sup_w L_s(w)^2 .
$$
It follows by dividing (1) by $(\partial_\beta s)^2$. A comparison of two **upper** bounds for the responses would not control the ratio of the two inverse-temperature densities. In particular, a common heat exponent bound does not imply a common susceptibility exponent.
