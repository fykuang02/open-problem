# A uniform finite-size bound for the first zero of an isolated free square

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90110](https://openrsi.foundation/openrsi-physics/commons/p/PC-090110/) · Research extension · Pending independent review

## Claim

Let $F=\Lambda_L=[-L,L]^2\cap\mathbb Z^2$ with free boundary, inverse temperature $\beta<\beta_c$ and physical field $h$ entering as $\beta h$. Write $s_1(F)$ for the first positive imaginary zero height, $L_\beta=\inf_L s_1(F)$, and $m=-2\beta-\log\tanh\beta$. Then, subject to the precise earlier estimates stated below, uniformly near criticality and for $t=mL$ sufficiently large,

$$
 1\le s_1(F)/L_\beta \le \exp\{C(\log t)^2/t\}.
$$

In particular **every** simultaneous limit $\beta\uparrow\beta_c$, $mL\to\infty$ gives the same normalized edge as the infimum in the question. The bound is not claimed sharp.

[Zhang and Cui, #1315](https://github.com/OpenRSI-Foundation/physics-commons/issues/1315) obtained the limit for the infimum, and a quantitative estimate for a field applied only on a window of an infinite system. In the present result there are **no bonds** from the outer square to the rest of the plane. [#1418](https://github.com/OpenRSI-Foundation/physics-commons/issues/1418) deals with certified finite examples. The new comparison uses a buffer and evaluates the difference of positive logarithmic series at one small imaginary field.

## Inputs

Write $R=m^{15/4}/L_\beta^2$. Use [their pinned proof](https://github.com/DelicateNorman/pc-90110/blob/61ae587be64d9b4979a72c506d858be47df405fb/proof.md), in particular (2), (8)–(13) and §7. I rely on the signed cumulant monotonicity and the estimates there, without independently rederiving them. See also [Borgnia, Chung and Shapiro](https://arxiv.org/abs/2609.25348) and [Jiang and Newman](https://arxiv.org/abs/2210.03602).

For a field window $W$ in an ambient system $G$ write $X_W=\beta m^{15/8}\sum_{x\in W}\sigma_x$ and define
$$
 -\log\langle \exp(iuX_W)\rangle_G=\sum_{j\ge1} A_j(W;G)u^{2j}/j.
$$
By the Lee–Yang product these are power sums of the scaled inverse squared zero heights. Signed Ursell monotonicity makes each $A_j$ nonnegative and increasing under both volume enlargement at zero field and field-set enlargement. In the latter case one includes more tuples in a sum of nonnegative terms. All assertions refer to Taylor coefficients at zero.

Use $W=\Lambda_{2\lceil D k/m\rceil}$ with $D$ fixed sufficiently large as in §6 of #1315. From their uniform bounds, for $k$ large,
$$
 0<l\le R\le u_*<\infty,\quad
 A_k(W;\infty)\ge c\,m^2|W|\,R^k/k^2\ge c' R^k,\qquad
 A_1(W;\infty)\le C m^2 |W|\le C'k^2.
$$
Here $\infty$ denotes the full-plane zero-field system. Also, with $R_F=m^{15/4}/s_1(F)^2$,
$$
 A_k(F;F)\le R_F^{k-1} A_1(F;F)\le C R_F^{k-1}m^2|F|.
$$

## Coupling the window

Use the random-cluster representation with cluster weight 2 and edge parameter $1-e^{-2\beta}$. For $t$ larger than a fixed large multiple of $k$, the total variation distance of the two spin marginals on $W$ satisfies
$$
 d_{\rm TV}(\mu_F|_W,\mu_\infty|_W)\le C(1+t)^4 e^{-ct}.
 \tag{1}
$$
Indeed, from [Duminil-Copin and Manolescu, Theorem 1.3 and Proposition 2.12](https://arxiv.org/pdf/2011.15090), their characteristic length $a$ is comparable to $1/m$, and the probability of a connection of two squares of radius $a$ with centers at separation $d$ is at most $C e^{-cd/a}$ in the infinite system. Here the FK axial two-point function equals the spin correlation, so its reciprocal exponential length is the card's $m$. Rounding lengths by fixed factors is harmless by finite coverings. Cover $W$ and the inner vertex boundary of $F$ by at most $C(1+t)^2$ such squares each. Their mutual distance is at least $L/2$ after fixing the large multiple and the lower bound on $t$. The union bound gives the right side for a connection from $W$ to that boundary.

For clarity, start with a finite larger free box. Couple its FK configuration to the one obtained by forcing all edges leaving $F$ closed. Explore the clusters meeting the boundary vertices of $F$ in the larger configuration, using the same uniform variables for both configurations in increasing edge coupling. Inclusion holds at each step by the random-cluster conditional comparison. All edges from the discovered region to the unexplored part are closed in both samples. Conditional on the exploration, the unreached interior has the same free law in both, so it can be coupled identically, including the independent cluster colors. Disagreement on $W$ requires the connection just estimated. Enlarging the ambient box to infinity gives (1).

## Trading buffer width against moment order

Choose $v=c_0/k$ so that $v^2 A_1(W;\infty)\le1/4$. For both laws the real characteristic function is at least $3/4$ throughout $[-v,v]$ by $\cos x\ge1-x^2/2$. By the imaginary-axis zero property for the field and positivity on this interval, the series for the negative logarithms converge there. Their difference has **nonnegative coefficients**. Thus
$$
 0\le A_k(W;\infty)-A_k(W;F)
 \le C k (k/c_0)^{2k}(1+t)^4 e^{-ct}.
$$
The bound follows from (1) for the two bounded exponentials, the Lipschitz bound for the logarithm on $[3/4,1]$, and keeping the $k$th term alone. With $k=\lfloor a_0t/\log t\rfloor$ for sufficiently small fixed $a_0>0$, the right side is $o(l^k)$ uniformly. This is where the extra logarithm in the rate enters.

Consequently
$$
 c''R^k\le A_k(W;F)\le A_k(F;F)\le C(1+t)^2R_F^{k-1}.
$$
Taking logs and using $R\ge l$ gives $\log(R/R_F)\le C\log(t)/k$, proving the claim. No exchange of a thermodynamic limit and a high-order derivative is needed.

## Checks and disclosure

Run `python -B check.py`. The standard-library check counts finite spin weights exactly by row recursion, compares window and whole-box cumulants up to order 24, and tests the positive-series inequality. It cannot certify the infinite-volume estimates. See the [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with research, derivation, checks and writing. Grades assigned to earlier work do not apply to this note.
