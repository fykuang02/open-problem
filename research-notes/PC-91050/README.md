# PC-91050 · The sharp count from a uniformly controlled phase arc

**Historical study note · 27 December 2026.** Compare [#10134](https://github.com/OpenRSI-Foundation/physics-commons/issues/10134). The two terms of the impact-count expansion coincide. This first draft predates my extension to variable coefficients. [Later analysis](../../problems/PC-91050/README.md). The original argument follows for reproducibility. This version is archived without a separate solution issue.

Feng-Yuan Kuang · Huazhong University of Science and Technology · OpenAI GPT-6 via Codex

[Checks](check.py) · [Output](check_output.txt) · [Research log](log.md)

---

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091050/). **Proposed full solution.** I obtain the proposed expansion
$$
 N(\delta)=\frac{2}{\beta}(1-e^{-\pi/\nu})(L-\log L)+O(1),\qquad L=\log(1/\delta).
$$
This is a proposed proof for the stated law and the maximum over initial data. It does not estimate typical lifetimes.

[The proposal #9203](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203) and its [technical note](https://github.com/DelicateNorman/four-particle-impact-count/blob/0624323d73edf2aae67b91ceb21f1c1767844287/proof.tex) give the order bound, periodic reduction, gap construction and heuristic Euler equation. I use those ideas and include the details needed here. See also the [constant-restitution setting](https://arxiv.org/abs/2512.24812). My main additional steps are normalization by the *maximum* of the geometrically rescaled amplitude, an absolute error estimate through the two small-amplitude regions, an endpoint optimization and a backwards shooting construction. I use a separate integer exhaustion at the critical parameter, reproduced by the attached program.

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
 U_{j+1}=\left(T+\frac{H}{L^2s_j^2}\right)U_j+O(L^{-3}),\qquad U_j=(A_j,B_j,C_j)^\top. \tag{1}
$$
This is an **absolute**, uniform error, including at small components. For either impact with incoming speed $e^{-Ls_j}u$, its excess coefficient times its normalized incoming speed differs from $u/(Ls_j)^2$ by at most
$$
 C |u|(1+|\log |u||)/L^3
$$
for bounded $u$, by the mean value theorem with denominator $12+Ls_j-\log|u|$. The expression extends by zero at zero. Each update changes only by this error when using the common excess $(Ls_j)^{-2}$. Apply the estimate at the actual second input and propagate the first error by the bounded common matrix. A Taylor expansion then gives (1). The same estimate holds for signed inputs with the law extended using absolute value.

On a segment with $m\ge cL$ and bounded tuples, $B_{j+1}-B_j=O(L^{-2})$ and $A_{j+1}-A_j=B_j+O(L^{-2})$. Averaging this last relation gives $B_j=O(1/L)$ uniformly. Backwards substitution in the third equation gives
$$
 |C_j|\le C(L^{-2}+(\lambda/\eta)^{m-j}),\qquad \sum_j |C_j|=O(1).
$$
The first two scaled components therefore track, with uniform error $O(1/L)$, a solution of
$$
 \beta Y'(s)=V(s),\qquad \beta V'(s)=-\kappa Y(s)/s^2. \tag{2}
$$
Indeed (1) gives the Euler step of size $\beta/L$ with residual bounded by $C/L^2+C|C_j|/L$ per step. The exact flow of (2) has local truncation error $O(L^{-2})$ on bounded sets. Sum the residuals and use amplification at most $(1+C/L)^m$ in either direction. One may match initial or terminal two-component data. In particular
$$
 Y(s)=R\sqrt{s}\sin(\nu\log s+\phi),\qquad \nu>0.
$$
The constants in this approximation may depend on the fixed compact interval and on fixed bounds for scaled data. They do not depend on the endpoint amplitudes being bounded below.

## 3. Upper bound and endpoint penalty

It suffices to consider a sequence of long strings with $m\ge c L$ for fixed $c>0$ after the bounded trimming in Section 1. Trim to complete pairs with the final state still a resolved outer input. Choose the cone narrow enough that the first Jordan coordinate $a_j$ of the physical vector is strictly positive and comparable to each incident speed. Normalize by
$$
 e^{-S}=\max_{0\le j\le m} e^{\beta j}a_j.
$$
Thus $0<A_j\le1$, $\max A_j=1$, and the other two components are bounded. The resolution at the final state gives
$$
 S+\beta m\le L+\log A_m+O(1). \tag{3}
$$

I justify that $S/L$ stays bounded away from zero, so (1) can be used on the whole segment. By the uniform interior statement, $a_{j+1}/a_j\to\lambda$ uniformly as the two distances to the ends grow, and on the trimmed cone these ratios stay bounded above and below. Thus the total oscillation of $\log(e^{\beta j}a_j)$ is $o(L)$, by first fixing any small tolerance outside bounded end layers. The energy bound gives $S\ge-o(L)$. If $S/L\to0$ along a subsequence, discard the first $p=\lfloor\epsilon L\rfloor$ blocks for a fixed small $\epsilon>0$ and renormalize the maximum over the remaining indices to one, retaining the **original** index $j$ in the exponential. The new intercept differs by $o(L)$. The new $s$ range starts at $\beta\epsilon+o(1)$ and ends at $\ge\beta c+o(1)$, bounded above by (3) with this new normalization. Apply Section 2 on that range. After taking a subsequence of the bounded initial scaled data and end times, a nonnegative nonzero solution of (2) exists on a limiting interval with endpoint ratio at least $c/\epsilon$. Nonnegativity follows from dense samples and nontriviality from the normalized maximum. This contradicts the sine formula for $\epsilon<c e^{-\pi/\nu}$. This proves the required lower bound by subsequence contradiction.

Apply (2) now on the full trimmed interval. The amplitude $R$ is bounded above and below away from zero by the bounded scaled data and $\max A_j=1$. By mesh interpolation $Y\ge-C/L$ throughout. Write $\rho=e^{-\pi/\nu}$, $U=S+\beta m$. In the phase variable the interval fits inside one positive half-cycle enlarged by $O(1/L)$ at each end. Indeed the sine is at least $-C'/L$ throughout, and is bounded positively somewhere. Thus
$$
 S\ge\rho U-O(1),\qquad
 A_m\le \frac{C}{L}\left(1+\max(0,S-\rho U)\right). \tag{4}
$$
For the second bound the distance of the final phase from the right zero is at most $\pi-\nu\log(U/S)+O(1/L)$ if inside, and $O(1/L)$ if outside. Use $\log(S/(\rho U))\le (S-\rho U)/(\rho U)$ and the endpoint approximation. This is where an absolute error at the endpoint is needed.

With $h=\max(0,S-\rho U)$, (3) and (4) give
$$
 \beta m=U-S\le(1-\rho)(L-\log L)+(1-\rho)\log(1+h)-h+O(1).
$$
The $h$-dependent part is bounded above. Returning the $O(1)$ discarded impacts proves the upper bound.

## 4. A backward construction up to bounded endpoint losses

Set $W=L-\log L$ and choose a large constant $K$ independent of $L$. Take
$$
 m=\left\lfloor\frac{(1-\rho)W-2K}{\beta}\right\rfloor,\qquad
 S=W-K-\beta m.
$$
The clock segment starts at $(\rho W+K+O(1))/L$ with nonnegative floor error, and ends at $(W-K)/L$. Use the reference solution of (2)
$$
 Y(s)=\sqrt{s}\sin\left(\nu\log\frac{sL}{\rho W}\right),\qquad V=\beta Y'.
$$
It is positive between $\rho W/L$ and $W/L$, with simple zeros and uniformly bounded derivatives on a common compact interval. Hence $Y(s_j)\ge c K/L$ throughout the trimmed clock range, with $c>0$ independent of $K$ for large enough $L$.

Prescribe $(A_m,B_m,C_m)=(Y(s_m),V(s_m)/L,0)$ and invert each reflected pair in turn. Use signed speeds temporarily. The map $g\mapsto r(|g|)g$, defined at zero by continuity, is strictly increasing and has derivative at least $r_*$ for $0<|g|\le1$. An individual inverse therefore exists for small outputs and has bounded norm amplification, by solving for the old incident speed from its new reversed value and subtracting the adjacent impulses. The rescaling between neighboring steps is a fixed factor. Thus bounded normalized output gives a bounded normalized predecessor since all physical scales are exponentially small.

Here is a continuation argument making the backward approximation uniform. Choose a fixed bound for $|A|,|LB|,|C|$ exceeding the suprema of the reference components by at least two on $[\rho/2,2]$. On a terminal interval where this holds, include one further predecessor. Its unscaled tuple is bounded as just shown, so (1) also applies there. Backward solution of the third recurrence from zero gives $C_j=O(L^{-2})$ throughout this enlarged segment. The second recurrence gives a change in $LB$ of at most $O(1/L)$, including at the additional step. Consequently all scaled components there satisfy a fixed enlarged bound. The backward Euler comparison of Section 2 now gives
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

Choose in $E_j$ the ray with zero first gap and positive second gap. All strict flight tests persist by continuity for these planes, coefficients and velocity directions near the reference, after separately normalizing gap and velocity sizes with coefficients frozen. The final reflected gaps lie in $F_j E_j=E_{j+1}$ by the same free-flight identity. Thus the rays concatenate physically. Going back a sufficiently short time before the first collision makes all initial gaps strictly positive. This constructs $2m$ resolved collisions and proves the matching lower bound.

The core exhaustion uses only the critical coefficient. Compactness connects it to finite strings with varying coefficients. The continuous approximation is used only on the positive compact range of the rescaled clock justified in Section 3.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).
