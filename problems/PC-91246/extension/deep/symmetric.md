# The nearly symmetric end of the deep-well theorem

Combining this argument with the [fixed-shape proof](README.md) and [shrinking-width argument](shrinking.md) gives a single existential barrier threshold uniform over $0<a<1/2$. This note covers $a\to1/2$ from below, using the same notation as the fixed-shape proof. All estimates hold in a fixed small neighborhood of $a=1/2$. Put $d=b-a>0$ and use $a=(1-d)/2$, $b=(1+d)/2$. The endpoint $d=0$ itself has zero current by reflection and is excluded.

## 1. Bounded rates

The compact-rate approximation in Section 1 of the fixed-shape proof holds with error $O(1/H)$ also after one $d$ derivative. To verify this, parametrize each branch by height fraction $y\in[0,1]$ with positions $a y$ and $1-b y$. Work on the direct sum of two fixed $L^1([0,1])$ spaces with unweighted norms, uniformly equivalent here to the physical $L^1$ norm. Integration on each branch multiplies by its length. The two densities $W_\pm$ in these coordinates are functions of $y$ independent of $d$, and the projection $P$ has bounded derivative. The operator $R$ is integration from $0$ to $y$ against $e^{-H(y-z)}$ times $-a$ or $b$. Its norm and that of its $d$ derivative are $O(1/H)$. The kernels $h_f(x-y)$ in the convolution and scalar functional, written in the new variables, have bounded shape derivatives. The sign of the unwrapped spatial difference depends only on the branch labels and the order of the two height fractions, up to null boundaries. Thus there is no moving jump in these coordinates. On the resulting closed one-sided interval the kernel and its first two spatial derivatives are uniformly bounded for $f$ in the prescribed compact complex neighborhood.

The bounded-rate inverse series and its $d$ derivative now give $u-W_-=O(1/H)$ in $C^1$ of shape with values in this fixed space. The evaluation $L_f W_-=h_f(a)+O(1/H)$ also holds in $C^1$: in every branch pair the maximum and minimum weights concentrate at height fractions $1$ and $0$, with expected deviations $O(1/H)$. Evaluating the kernel there gives $h_f(a)$ and evaluating its $d$ derivative gives $\partial_d h_f(a)$. The errors have the stated bound by Lipschitz continuity near these endpoints and exponential decay outside, including derivatives of the branch weights whose sum is zero.

At $d=0$, both exact and limiting currents vanish. Subtract at zero, divide by $d$ and use Cauchy estimates. Along $H\to\infty$, $d\to0^+$,
$$
 J/d\ \longrightarrow\ \frac{f w}{8\sinh(w/2)}
$$
with two derivatives on bounded rate intervals. This has positive low-rate slope and strictly decreasing log derivative $3-(w/2)\coth(w/2)$ in $\log w$, giving a unique nondegenerate peak, as before.

## 2. High rates away from the fast-switching cancellation

We show negativity of $DJ$ for $D=w\partial_w$ at fixed $H,d$ along $w,H\to\infty$. First take either $t=H/w$ in a compact subinterval of $(0,\infty)$, or $t\to\infty$. Let $Z=1/t$. Use the scaled system in Section 4 of the fixed-shape proof when $Z\to0$. In that case put $P_*=Z$, and take $P_*=1$ in the compact case. Define
$$
 B=wM,\quad K=k/P_*,\quad
 \lambda_a=w a r_a,\quad \lambda_b=w b r_b,\quad
 A=e^{-\lambda_a}=E_2,\quad C=e^{-\lambda_b}=E_3.
$$
All roots are evaluated with the relevant shape. The following bounds are uniform:
$$
 \lambda_i\asymp w,\qquad D\lambda_i\asymp w,\qquad
 \lambda_b-\lambda_a\asymp wd,\qquad
 |D\lambda_b-D\lambda_a|\le C_0 w d.                       \tag{Y1}
$$
For verification, write $\lambda_\ell=w\ell r(t/\ell)$ with $r$ the positive inverse of $r+r/(1-r^2)$. Then $\partial_\ell\lambda_\ell=w(r-Fr')$, $D\lambda_\ell=w\ell(r-Fr')$ for $F=t/\ell$. The quantity $r-Fr'$ is strictly positive by strict convexity of the defining function, and tends to 1 at $F\to\infty$. Its shape derivative stays bounded, by the analytic expansion in $Z$. This gives (Y1).

Equations (1)–(3) give the decomposition
$$
 K=U(d) A-V(d) C+\mathcal E(d),
 \qquad U=L(x_2)/P_*,\qquad V=-c_3^{(0)}L(x_3)/P_* ,            \tag{Y2}
$$
where $c_3^{(0)}$ is the solution at zero attenuations and we suppress the rate variables. $U,V$ are positive, bounded above and below, with bounded first $d,D$ and mixed derivatives. This follows from the invertible limiting matrices and the regular expansions for the two ratios of $L$ to $P_*$. At $d=0$, symmetry gives $c_3^{(0)}=-1$ and $L(x_2)=L(x_3)$, hence $U=V$, also after applying $D$.

Here are explicit error controls for (Y2). The bottom fast terms in (3), after scaling, are exponentially small relative to $A$. In the compact case their exponents exceed $\lambda_a$ by $c w$ or more. For large $t$ they decay at least as $e^{-cH}$ and any factors $Z^{-1}=H/w$ are absorbed. Each $D$ or $d$ derivative of the exponentials costs at most a polynomial in $w$ in the compact case. For large $t$ it costs a polynomial in $H$ on the bottom fast terms and in $w$ on the others. The four-by-two split of (1), with the row and column rescaling of Section 4 when needed, has bounded regular coefficients and bounded inverse near zero attenuation. The perturbation of $c_3^{(0)}$ is therefore $O(e^{-cw})$, also under $\partial_d,D,\partial_dD$ after reducing $c$. Multiplying it by $C$ and absorbing derivative powers gives
$$
 |\mathcal E|+|D\mathcal E|+|\partial_d\mathcal E|
     +|\partial_dD\mathcal E|\le C_1 A e^{-cw}.
$$
The mass $B$ stays bounded above and below with $DB$ bounded, by the mass formulas in Sections 3–4. In particular the term $w d k$ is exponentially small. At $d=0$ the exact $k$ is zero by symmetry and nonzero mass, so $\mathcal E(0)=D\mathcal E(0)=0$. On integrating the shape derivative from $0$ to $d$, $A$ never exceeds its final value since $\partial_\ell\lambda_\ell>0$. Hence $|\mathcal E|+|D\mathcal E|\le C_1 d A e^{-cw}$.

Let $\Delta=1-C/A\asymp\min(1,wd)$. Then $d/\Delta\to0$. From (Y2),
$$
 K=U A\Delta+O(d A),\qquad
 DK=-U A(D\lambda_a)\Delta+O(A\Delta+w d A).
$$
Indeed the derivative of $U,V$ cancels to $O(d)$ at equal attenuation and (Y1) controls the derivative difference of the exponents. Thus $K>0$ and $D\log K\le-cw$. Since $J=H wP_* K/(2B)$ and the other factors have bounded logarithmic derivatives, $DJ<0$.

## 3. Fast switching, including exponentially small asymmetry

Let $t\to0$, $q=t^2$. Use the notation $A=E_2$, $C=E_3$, $\Delta=1-C/A$ and $\alpha_\ell=-\partial_q G_\ell$ as in Section 5 of the fixed-shape proof. The analytic expansion of $G_\ell$ with shape derivatives gives
$$
 \alpha_a-\alpha_b\asymp d,\quad
 \alpha_b\asymp1,\quad G_b-G_a\asymp qd,\quad
 \Delta\asymp\min(1,Hqd).
$$
Consequently
$$
 (A-C)_q=H A(\alpha_a-\alpha_b+\alpha_b\Delta)
             \asymp H A(d+\Delta).
$$
In the reduced formula (4), write $U=L(x_2)$ and $V=L(x_3)P_3(x_2)$. At $d=0$, $P_3(x_2)=1$ by the symmetry of $x_1,x_4$ and $x_2=-x_3$, hence $U=V$. Both have expansion $1+O(t^2)$ analytically in $t,d$. It follows that $U-V=O(qd)$ and $U_q-V_q=O(d)$. Writing the numerator as $U(A-C)+(U-V)C$ gives size $O(A(\Delta+qd))$ and derivative
$$
 U(A-C)_q+O\bigl(A(\Delta+d+Hqd)\bigr).
$$
The error is $o(HA(d+\Delta))$. The denominator tends to one and its derivative is $O(HC)$, also giving a negligible correction. The error in $k$ from the discarded fast attenuations and its $q$ derivative both vanish at $d=0$, since the reduced and full currents vanish there. Their $d$ derivatives are $O(e^{-cH/t})$ by the same bounded inverse argument as in Section 5, allowing for extra polynomial factors from differentiating in shape. Thus the errors are $O(d e^{-cH/t})$ even when $d$ is arbitrarily small.

We obtain $k_q\ge c H A (d+\Delta)$ and $|k|\le C_2 A(d+\Delta)$. The bounds $HM=2+o(1)$ and $(HM)_q=O(1+H^2 A)$ from Section 5 require no separation between $a,b$ and remain uniform. Hence $J_q>0$ and $DJ<0$. Together with Section 1, this excludes any additional critical point as $a\to1/2$. Compactness of the closed shape interval after treating both limiting shapes proves the uniform large-height assertion.
