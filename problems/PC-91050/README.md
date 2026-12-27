# PC-91050 · A moving zero-spacing law for near-critical restitution

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091050/). **Proposed full solution and extension.** I obtain the proposed expansion and a generalization in which the leading coefficient can fail to converge. The main result is a bounded-error formula involving the **largest** spacing of consecutive zeros ending before the logarithmic speed budget. It applies even when the coefficient of the inverse square oscillates indefinitely.

[The proposal #9203](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203) and its [technical note](https://github.com/DelicateNorman/four-particle-impact-count/blob/0624323d73edf2aae67b91ceb21f1c1767844287/proof.tex) give the order bound, periodic reduction, gap construction and heuristic Euler equation. See also the [constant-restitution setting](https://arxiv.org/abs/2512.24812). During final comparison I found [Soga's #10134](https://github.com/OpenRSI-Foundation/physics-commons/issues/10134) and [proof](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91050/solution.md) already giving the requested two terms for the specified law. The slow-plane normalization and endpoint argument overlap closely. I claim no priority for that case. The increment here is the nonautonomous theorem, its consequences for changing coefficients and slowly drifting corrections, and a direct terminal shooting argument.

## Statement

Use the same collision and resolution conditions as the question, taking
$$
 r(g)=r_*+p(12+\log(1/g)),\qquad r_*\le r(g)\le0.2.
$$
Take $p$ continuously differentiable and, for all sufficiently large $t$, suppose
$$
 \frac14<q_-\le \frac{\kappa}{\beta^2}t^2 p(t)\le q_+<\infty,\qquad
 |p'(t)|\le C t^{-3}. \tag{A}
$$
The constants $\beta,\kappa$ are exactly those of the question. For each sufficiently large $U$, let $a(U)$ be the zero immediately before $U$ of a nontrivial solution of
$$
 y''+\frac{\kappa}{\beta^2}p(t)y=0,\qquad y(U)=0. \tag{B}
$$
Define $M(W)=\max_{U_0\le U\le W}(U-a(U))$ with any sufficiently large fixed $U_0$. Then
$$
 N(\delta)=\frac{2}{\beta} M(L-\log L)+O(1),\qquad L=\log(1/\delta). \tag{C}
$$
For $p(t)=t^{-2}$ the adjacent zero is $a(U)=e^{-\pi/\nu}U$ from the solutions $\sqrt t\sin(\nu\log t+\phi)$. Hence (C) gives precisely $C(L-\log L)+O(1)$ in the question. The choices of $U_0$ have no eventual effect.

Here are some facts used below. With $z=\log t$ and $y(t)=\sqrt t\,Y(z)$, the transformed equation has coefficient $\kappa t^2p(t)/\beta^2-1/4$ between two strictly positive constants. The angle of $(Y',Y)$ increases at speed $(Y'^2+(\kappa t^2p(t)/\beta^2-1/4)Y^2)/(Y'^2+Y^2)$. Hence adjacent zero ratios are bounded above and away from one. In particular $M(W)\asymp W$. Also $a$ and $M$ are uniformly Lipschitz on their ranges. For a solution $y_U$ of (B) normalized by $y_U'(U)=1$, the Wronskian with its derivative in $U$ gives $a'(U)=1/y_U'(a(U))^2$. The denominator is bounded above and away from zero by rescaling $t=Us$, $y=U Z(s)$ and using bounded forward and backward fundamental matrices on the common compact range of $s$. This proves the assertion about $a$, and taking a running maximum preserves a Lipschitz bound. The same estimates control the next zero to the right of any large starting point.

## 1. Uniform interior of a finite string

Use the three closing speeds $q_i=v_i-v_{i+1}$, indexed by $0,1,2$. Impact $i$ with coefficient $r$ acts by $D_i(r)$, replacing $q_i$ by $-r q_i$ and adding $\alpha(r) q_i$ to each adjacent component using the old $q_i$, where $\alpha(r)=(1+r)/2$. The physical gaps have derivative $-q$. Each coefficient lies in $[r_*,0.2]$. In five successive impacts every type occurs. Without the middle type the outer ones cannot repeat. Without one outer type the other two must alternate, giving successive speeds $g_{i+2}\le0.6g_{i+1}-r_*g_i$ and hence
$$
g_5\le(0.36-r_*)g_3-0.6r_*g_2\le0.6(0.36-2r_*)g_2<0.
$$
The mean-zero velocity norm is equivalent to the closing-speed norm. Every five-step product of this kind contracts it by a common factor below one, by compactness and energy dissipation. Equality would force all three relative velocities to vanish, since each equality step acts trivially. Thus every resolved string has length $O(L)$ and the velocities relative to the center of mass are uniformly exponentially small at late indices.

Here is the finite fact used for the limiting word. For **constant** $r_*$ every two-sided infinite velocity string with positive incoming speeds is a shift of repeated 0121. To check this, for each word form the rows
$$
u_j=e_{w_j}D_{w_{j-1}}\cdots D_{w_0}
$$
with $u_0=e_{w_0}$. They must be simultaneously positive on one vector. Disallow 00, 11, 22, 020, 202 and the four length-five nearest-neighbor alternations by the sign and five-step arguments. Generate allowed words by appending a letter and requiring the suffix of the previous length to be allowed too. For length at least four, delete whenever the first row, two interior rows and the last row have strictly same-sign alternating minors. These are the four $3$-row determinants omitting one row in succession, with signs $+,-,+,-$. They give a positive dependence after a possible global sign change.

The program uses the sextic to bracket $r_*$ on the grid $1/D$, $D=10^{64}$, using the unique root specified in the question. Start with the identity and update its rows with the lower bracket and rounding down to the grid. At step $j\le19$ every true entry has magnitude at most $2^j$. Entrywise error satisfies $E_{j+1}\le2E_j+(2^j+1)/D$, hence is below $10^{-54}$. Expanding the three-row determinants shows error below $10^{-38}$, using the bound $2^{20}$ on all factors. Only signs with computed magnitude above $10^{-35}$ are used. The integer loop leaves 2456 words at length 20. Simultaneously discard words having no predecessor or no successor by 19-letter overlap, and repeat. After 37 simultaneous deletion rounds there are just the four phases of 0121 repeated five times. Each has a unique continuation. All windows of any two-sided positive string must survive, proving the fact.

Let $J$ reverse the three coordinates. At an outer contact reflect if needed to put that contact first. One pair of contacts and reflection has matrix
$$
 F(r_0,r_1)=J D_1(r_1)D_0(r_0),\qquad F_*=F(r_*,r_*).
$$
Use $F(r)$ for equal arguments. With $x=q_0$, $y=\alpha x+q_1$ at common coefficient, the next reflected inputs satisfy $x'=q_2+\alpha y$, $y'=\alpha x'-r y$ and $x''=-rx+\alpha y+\alpha y'$. Thus $x,x',x''$ determine $q$. Expansion gives the characteristic polynomial $f$ in the question. The roots at $r_*$ are the double $\lambda$ and $-\eta$ with $\eta>\lambda>0$. Indeed with $d=(1-r_*)^2/4$, $\lambda=(d+\sqrt{d^2+3d})/3$ and $\eta=2\lambda-d$. The positive eigendirection is
$$
 v=(1,y_*-\alpha,\lambda-\alpha y_*)^\top,\quad
 y_*=\alpha\lambda/(\lambda+r_*),\qquad \alpha=\alpha(r_*).
$$
Every two-sided solution with all outer inputs positive has $x_j=(a+bj)\lambda^j+c(-\eta)^j$ with $c=0$ by forward positivity and $b=0$ by two-sided positivity. Hence it follows the ray $v$. Neither $v$ nor $D_0(r_*)v$ has a zero coordinate, as is also seen from $.191659<r_*<.191660$.

For finite resolved strings, center at any event whose distances in events from **both** ends tend to infinity and normalize the closing velocities there to norm one. Uniform boundedness of the update matrices and their inverses, exponential cooling and subsequence extraction on every finite window give a two-sided constant-$r_*$ limit with nonnegative incident speeds and nonzero velocity vectors. Delete zero-speed impacts, which do nothing. There cannot be five consecutive deletions since every five original types cover the three components. The retained two-sided string therefore follows the periodic ray just proved. No deleted event could be inserted since all coordinates at each phase are nonzero. This proves two uniform statements by contradiction. Beyond a fixed number of events at each end the length-four words are periodic phases, forcing a single periodic segment by overlap. For any fixed desired directional accuracy a further fixed trimming puts all reflected block starts in that accuracy about $v$ in projective coordinates. Both trimming costs are independent of $L$.

## 2. A uniform absolute approximation

Choose a fixed Jordan basis beginning with $v$ in which
$$
T=\lambda^{-1}F_*=
\begin{pmatrix}1&1&0\\0&1&0\\0&0&-\eta/\lambda\end{pmatrix}.
$$
The nontrivial block follows from observability by the three outer speeds. For $H=\lambda^{-1} F'(r_*)$ along the common-coefficient family in these coordinates, $H_{21}=-\kappa$ with one-based indices. Compare the coefficient of $h$ in $\det((1+z)I-T-hH)$ at $z=0$ with $\lambda^{-3}f(\lambda,\ r_*+h)$ and use $f_{xx}=2(\lambda+\eta)$ there.

Consider $m=O(L)$ full blocks with states $j=0,\ldots,m$. Write their Jordan coordinates as
$$
 q_j=e^{-S-\beta j}(A_j,B_j,C_j),\quad
 s_j=(S+\beta j)/L,\qquad D_j^{\,s}=L B_j .
$$
Here and below the coordinate tuple means synthesis in the Jordan basis. We use $D_j^{\,s}$ only for the scaled second coordinate, distinct from the impact matrices. First assume $s_j$ stays in a fixed compact subinterval of $(0,\infty)$ and the unscaled tuples $(A_j,B_j,C_j)$ are bounded. The block equation is
$$
 U_{j+1}=\left(T+p(Ls_j)H\right)U_j+O(L^{-3}),\qquad U_j=(A_j,B_j,C_j)^\top. \tag{1}
$$
This is an **absolute**, uniform error, including at small components. For either impact with incoming speed $e^{-Ls_j}u$, its excess coefficient times its normalized incoming speed differs from $u p(Ls_j)$ by at most
$$
 C |u|(1+|\log |u||)/L^3
$$
for bounded $u$, by the derivative bound (A) between $Ls_j$ and $12+Ls_j-\log|u|$. The expression extends by zero at zero. Each update changes only by this error when using the common excess $p(Ls_j)$. Apply the estimate at the actual second input and propagate the first error by the bounded common matrix. A Taylor expansion then gives (1). The same estimate holds for signed inputs with the law extended using absolute value.

On a segment with $m\ge cL$ and bounded tuples, $B_{j+1}-B_j=O(L^{-2})$ and $A_{j+1}-A_j=B_j+O(L^{-2})$. Averaging this last relation gives $B_j=O(1/L)$ uniformly. Backwards substitution in the third equation gives
$$
 |C_j|\le C(L^{-2}+(\lambda/\eta)^{m-j}),\qquad \sum_j |C_j|=O(1).
$$
The rescaled equations are
$$
 \beta Y'(s)=V(s),\qquad \beta V'(s)=-\kappa L^2 p(Ls)Y(s). \tag{2}
$$
Indeed (1) gives the Euler step of size $\beta/L$ with residual bounded by $C/L^2+C|C_j|/L$ per step. The coefficients in (2) are uniformly bounded and Lipschitz on the compact clock interval by (A). Thus the exact flow has local truncation error $O(L^{-2})$ on bounded sets. Sum residuals and use amplification at most $(1+C/L)^m$ in either direction. One may match initial or terminal two-component data. This proves uniform error $O(1/L)$ for the pair $(A_j,L B_j)$ on that mesh. The constants require no lower bound on the endpoint amplitudes.

I record the phase comparison for these varying equations. If $A_j\ge0$ with maximum one and the scaled data are bounded on a compact clock range, then $Y\ge-C/L$ by interpolation and $Y$ is bounded positively somewhere. The state norm is bounded away from zero throughout by the inverse flow bound. The angle of $(Y',Y)$ increases at a rate bounded above and below by positive constants on the range, by the positive coefficient in (2). Thus the interval lies within one nonnegative half-cycle enlarged by at most $O(1/L)$ at either end. Equivalently in the original clock $t=Ls$ the interval $[S,U]$ with $U=S+\beta m$ lies within a positive zero interval $[l,r]$ enlarged by $O(1)$, with $l=a(r)$. The enclosing zeros are comparable to $L$ by the zero ratio bounds. In particular
$$
 S\ge a(U)-O(1),\qquad
 A_m\le \frac{C}{L}\big(1+\max(0,S-a(U))\big). \tag{F}
$$
Indeed $r\ge U-O(1)$ and $S\ge a(r)-O(1)$. The derivative of $a$ is bounded above and below by strictly positive constants. Therefore $|r-U|\le C(1+\max(0,S-a(U)))$. Apply the derivative bound on $Y$ up to the nearby right zero, extending the compact range by a fixed factor if needed.

## 3. Upper bound and endpoint penalty

It suffices to consider a sequence of long strings with $m\ge c L$ for fixed $c>0$ after the bounded trimming in Section 1. Trim to complete pairs with the final state still a resolved outer input. Choose the cone narrow enough that the first Jordan coordinate $a_j$ of the physical vector is strictly positive and comparable to each incident speed. Normalize by
$$
 e^{-S}=\max_{0\le j\le m} e^{\beta j}a_j.
$$
Thus $0<A_j\le1$, $\max A_j=1$, and the other two components are bounded. The resolution at the final state gives
$$
 S+\beta m\le L+\log A_m+O(1). \tag{3}
$$

I justify that $S/L$ stays bounded away from zero, so (1) can be used on the whole segment. By the uniform interior statement, $a_{j+1}/a_j\to\lambda$ uniformly as the two distances to the ends grow, and on the trimmed cone these ratios stay bounded above and below. Thus the total oscillation of $\log(e^{\beta j}a_j)$ is $o(L)$, by first fixing any small tolerance outside bounded end layers. The energy bound gives $S\ge-o(L)$. If $S/L\to0$ along a subsequence, discard the first $j_0=\lfloor\epsilon L\rfloor$ blocks for a fixed small $\epsilon>0$ and renormalize the maximum over the remaining indices to one, retaining the **original** index $j$ in the exponential. The new intercept differs by $o(L)$. The new $s$ range starts at $\beta\epsilon+o(1)$ and ends at $\ge\beta c+o(1)$. The last clock value is bounded above by (3) with this new normalization. Apply Section 2 on the shortened segment. By (F) its start must be at least a fixed positive fraction of the last clock up to an additive $O(1)$ in the original units. The fraction is independent of $\epsilon$ by (A), and the additive constant can depend on fixed $\epsilon$. This contradicts the start and end estimates for sufficiently small fixed $\epsilon$. Thus $S/L$ stays bounded below by a positive constant.

Now apply (F) to the full trimmed segment. Write $h=\max(0,S-a(U))$ and $W=L-\log L$. By (3),
$$
 U\le W+\log(1+h)+O(1),\quad
 \beta m=U-S\le U-a(U)-h+O(1)
 \le M(W)+C\log(1+h)-h+O(1).
$$
The last inequality uses the Lipschitz bound even if $U>W$. The $h$-dependent part is bounded above. Returning the $O(1)$ discarded impacts proves the upper bound.

## 4. A backward construction up to bounded endpoint losses

Choose $U\le W$ maximizing $U-a(U)$ in the definition of $M(W)$. Then $U$ and $a(U)$ are comparable to $L$. For a large fixed $K$ take
$$
 m=\left\lfloor\frac{U-a(U)-2K}{\beta}\right\rfloor,\qquad S=U-K-\beta m .
$$
The clock segment starts at $(a(U)+K+O(1))/L$ with nonnegative floor error and ends at $(U-K)/L$. Take the solution $Y$ of (2) with $Y(U/L)=0$ and $Y'(U/L)=-1$. It is positive between the consecutive zeros $a(U)/L$ and $U/L$, with uniform derivative bounds on a common compact interval. The state norm is bounded below there, and its phase speed is bounded above and below by positive constants. Hence $Y(s_j)\ge c K/L$ throughout the trimmed clock range, with $c>0$ independent of $K$ for large enough $L$.

Prescribe $(A_m,B_m,C_m)=(Y(s_m),V(s_m)/L,0)$ and invert each reflected pair in turn. Use signed speeds temporarily. The map $g\mapsto r(|g|)g$, defined at zero by continuity, is strictly increasing on a small interval about zero with derivative at least $r_*/2$, since its derivative off zero is $r_*+p(t)-p'(t)$ there. An individual inverse therefore exists for small outputs and has bounded norm amplification, by solving for the old incident speed from its new reversed value and subtracting the adjacent impulses. The rescaling between neighboring steps is a fixed factor. Thus bounded normalized output gives a bounded normalized predecessor since all physical scales are exponentially small.

Here is a continuation argument making the backward approximation uniform. Choose a fixed bound for $|A|,|LB|,|C|$ exceeding the suprema of the reference components by at least two on the common compact clock range. On a terminal interval where this holds, include one further predecessor. Its unscaled tuple is bounded as just shown, so (1) also applies there. Backward solution of the third recurrence from zero gives $C_j=O(L^{-2})$ throughout this enlarged segment. The second recurrence gives a change in $LB$ of at most $O(1/L)$, including at the additional step. Consequently all scaled components there satisfy a fixed enlarged bound. The backward Euler comparison of Section 2 now gives
$$
 |A_j-Y(s_j)|+|L B_j-V(s_j)|\le C_0/L
$$
on the enlarged segment, with $C_0$ independent of the stopping index and $K$. This improves the original bound, so induction reaches zero. Only $L$ sufficiently large for fixed $K$ is required.

Choose $K$ so large that $A_j\ge cK/(2L)$ and the ratios $|B_j|/A_j,|C_j|/A_j$ put every velocity in any previously specified small cone about $v$. Both actual incident speeds per pair are then at least $c' K e^{-W+K}/L=c' K e^K\delta$ for a fixed $c'>0$, hence above resolution by the same choice of $K$. They are positive, validating the physical coefficient rather than its signed extension. Reconstruct initial velocities by differences and subtract their mean. The initial norm is $O(e^{-S})$ and respects the cap.

## 5. Realizing the letters

For clarity the gap argument is included, adapting Sections 6, 7 and 10 of the proposal. Freeze the coefficient pairs along the constructed velocities. On the generalized plane $E$ of $\lambda$ one has
$$
 x'=-D x+B y,\qquad D=\lambda^2/r_*,\qquad
 B=(2\lambda+r_*+D)/\alpha>\alpha .
$$
Indeed the second coordinate satisfies $y'=\alpha x'-r_* y$. The trace and determinant on the plane give the two constants. The coordinates $(x,y)$ distinguish points on the plane by combining $x''=2\lambda x'-\lambda^2 x$ with the formula in Section 1 and $2\lambda>\alpha^2$.

At the first contact take a gap vector $(0,h,(B-\alpha)h)$ in $E$ with $h>0$. At the reference data $q=v$, impact 0 is followed by a flight of length in time $h/y$, ending with the outer gaps $r_* x h/y$ and $D h x/y$. After the middle impact the next outer contact occurs after $D h x/(y x')$, with middle gap $r_*D h x/x'>0$. The other gap is also positive. To see this, each update fixes any gap vector with zero at the colliding index. Thus the reflected final gap vector is $F_*(p-\Delta t\,q)$ where $p$ was the initial gap vector and $\Delta t$ the total flight time. This lies in $E$ with first entry zero, so the third is $B-\alpha$ times the second. Linear interpolation and positive incoming speeds give strict noncolliding gaps between the events.

For the actual blocks set $E_m=E$ and pull back $E_j=F_j^{-1}E_{j+1}$ using the frozen matrices. These planes are uniformly $O(L^{-2})$ from $E$. In the splitting into $E$ and the negative eigenline, write a block as $\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)$ locally. The backward map of a graph $Z$ is $(D-ZB)^{-1}(ZA-C)$. At the critical matrix its linear norm is below one after choosing a Jordan norm with $\|F_*|_E\|<\eta$. On a small graph ball the perturbed maps are common contractions, displacing zero by $O(L^{-2})$ since the incident speeds are exponentially small. The terminal velocity belongs to $E_m$, and therefore every velocity belongs to its corresponding plane.

Choose in $E_j$ the ray with zero first gap and positive second gap. All strict flight tests persist by continuity for these planes, coefficients and velocity directions near the reference, after separately normalizing gap and velocity sizes with coefficients frozen. The final reflected gaps lie in $F_j E_j=E_{j+1}$ by the same free-flight identity. Thus the rays concatenate physically. Going back a sufficiently short time before the first collision makes all initial gaps strictly positive. If required, perturb initial gaps slightly while maintaining all strict tests of the finite prefix. For fixed initial velocities, each prospective finite word determines its coefficients. With cumulative update matrix $D$ before the next contact, the gaps at absolute time $t$ from the initial point are $D(p_0-tq_0)$ by the free-flight identity. A pair of simultaneous transverse contacts therefore constrains $p_0$ to a proper hyperplane by eliminating time, since $D$ is invertible. A zero-speed contact requires the corresponding row of $D p_0$ to vanish. Countably many such hyperplanes can be avoided inside the open set preserving the prefix. This constructs $2m$ resolved collisions and proves the matching lower bound.

The core exhaustion uses only the critical coefficient. Compactness connects it to finite strings with varying coefficients. The continuous approximation is used only on the positive compact range of the rescaled clock justified in Section 3.

## 6. Two consequences beyond the constant coefficient

**Logarithmic drift.** Take, for large $t$,
$$
 p(t)=\frac{A}{(t-\sigma\log t)^2}+O(t^{-3}),\qquad
 \nu_A^2=\kappa A/\beta^2-1/4>0,\qquad \rho_A=e^{-\pi/\nu_A},
$$
retaining (A). Then
$$
 N(\delta)=\frac2\beta(1-\rho_A)[L-(1+\sigma)\log L]+O(1).
$$
Indeed on $[\rho_A U/2,U]$ replace $\sigma\log t$ by $\sigma\log U$. This changes $p$ by $O(U^{-3})$, hence the coefficient after rescaling by $U$ by $O(U^{-1})$. Solutions with common normalized terminal data at one differ in $C^1$ by $O(U^{-1})$ by the integral equation and Gronwall. The shifted Euler equation has preceding zero at $\rho_A U+(1-\rho_A)\sigma\log U$. This zero is simple with rescaled derivative bounded away from zero, so its displacement is $O(1)$ in physical clock units. The zero remains the preceding one by the same derivative bound near both endpoints and strict sign away from the endpoints (or restrict the comparison to a small extension of the positive interval). Since $U-\sigma\log U$ eventually increases, the same bounded error holds after taking the running maximum. Substitute $W=L-\log L$ to conclude. In particular $\sigma=-1$ removes the entire log correction without changing the leading inverse-square strength. The law can be smoothly joined at bounded clock times to respect the coefficient ceiling.

**Failure of a single leading coefficient.** Choose two distinct constants $A_1,A_2$ above the critical value. Take $t^2p(t)$ alternating between their values on plateaus of increasing length in $\log t$, with smooth transitions of fixed log length and bounded derivative in $\log t$. Start the pattern sufficiently late to respect the ceiling. Along right ends $W$ of such plateaus with left end $D$, $D/W\to0$. For $U\in[D/\rho_{A_i},W]$ the spacing is exactly $(1-\rho_{A_i})U$ within that plateau, whereas earlier endpoints give spacings at most $D/\rho_{A_i}$. Thus on the two successive subsequences with $L-\log L=W$, the ratio $N(\delta)/L$ has the distinct limits $2(1-\rho_{A_i})/\beta$. This illustrates why the variable-coefficient formula keeps the running maximum.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
