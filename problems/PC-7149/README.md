# PC-7149 · Testing an extra phonon hydrodynamic regime in the symmetric chain

## Main conclusion and qualifications

There is a distinction between weak Umklapp for a **single acoustic mode** and long-lived **collective quasimomentum**. I obtain a negative test for the second mechanism in the usual classical four-wave theory, together with a prediction for what both observables would do if Umklapp were independently weakened. I also give a uniform comparison on finite momentum grids in a common-linewidth model. These results concern specified kinetic approximations. A derivation on all the required times and sizes from the deterministic chain remains open.

* In acoustic units the diagonal rate of momentum-relaxing four-wave collisions is $\sim4|q|^3$, whereas the total diagonal rate is $\sim w_*|q|^{5/3}$ in the units below. Their ratio vanishes at small $q$. Nevertheless the undiminished collision operator has no quasimomentum wave on a scale parametrically longer than its kinetic time.
* Multiply only Umklapp by $0\le\zeta\le1$. In the limit of large kinetic time $\tau$ with $\zeta\tau\to0$, the current approaches a fraction **$\log 2$ of its initial value**. A pulse of energy has the Fourier signature of a pair of waves of speed $\sqrt{(\log 2)/2}$. At $\zeta\tau=O(1)$ the limiting pulse obeys a telegraph equation. I give a two-term resolvent expansion that also locates the later crossover for the integrated current and the energy second moment at $\tau\asymp\zeta^{-5/2}$.
* In the actual leading classical theory both sectors carry the same factor proportional to $g^2$, so $\zeta=1$ independent of $g$. The two additional scales then do not separate as $g\to0$. For a cutoff at a sound traversal the kinetic variable is proportional to $Ng^2$ in lattice units. Large or small numerical constants at fixed coupling do not imply a new asymptotic region.

This addresses the proposal in [From Near-Integrable to Far-from-Integrable, conclusion](https://arxiv.org/pdf/2508.15566). The $3/5$ current exponent at full scattering and the basic weighted-operator theory used here come from [Lukkarinen and Spohn, §§2–5](https://arxiv.org/pdf/0704.1607), abbreviated LS. My calculation resolves the normal-only kernel, the two limits of weak momentum relaxation and the finite-grid comparison. I do not assume that a finite-temperature, finite-time kinetic equation is exact in the joint microscopic limit, or that a fitted phonon linewidth is purely a relaxation rate.

## 1. Operator and observables

Use $q\in(-\pi,\pi]$, $\omega(q)=2|\sin(q/2)|$, $v(q)=\omega'(q)$ and Hilbert measure $dq/(2\pi)$. The group speed is one at the positive acoustic edge. Write $F=\omega f$ and $\Delta F=F(q_0)+F(q_1)-F(q_2)-F(q_3)$, similarly $\Delta q,\Delta\omega$. Let
$$
 d\mu=\frac{dq_0}{2\pi}\,dq_1\,dq_2\,dq_3
 \sum_{j\in\mathbb Z}\delta(\Delta q-2\pi j)\,\delta(\Delta\omega)
$$
on the nontrivial resonant sheets, excluding the permutations of the incoming pair. The coarea measure is the one in the LS representation (4.30) after shifting the cell and doubling their frequency. In particular the frequency delta gains a factor $1/2$. Use
$$
 \langle f,L_\zeta f\rangle=\frac14\int |\Delta F|^2
 [1_{\{\Delta q=0\}}+\zeta 1_{\{|\Delta q|=2\pi\}}]\,d\mu,
 \qquad L_\zeta=L_{\rm N}+\zeta L_{\rm U}.
$$
Exactly trivial resonances give zero here, whatever frequency shift they produce. Quasimomentum means the **principal-zone** momentum, not the chain's conserved mechanical momentum. Energy is the vector $1$ in this normalization and quasimomentum is $q/\omega(q)$. The operators are bounded, nonnegative and parity preserving.

Time $\tau$ absorbs the overall scattering coefficient. At this scale also use the corresponding ballistic length unit. The observables of the linearized spatial kinetic equation are
$$
 C_\zeta(\tau)=\langle v,e^{-\tau L_\zeta}v\rangle,\qquad
 E_\zeta(k,\tau)=\langle1,e^{-\tau(L_\zeta+ikv)}1\rangle .
$$
The latter is the Fourier component of a localized energy perturbation of unit integrated weight. Here $v$ inside the exponential denotes multiplication. Its second moment in space is
$$
 M_\zeta(\tau)=-\partial_k^2 E_\zeta(0,\tau)
 =2\int_0^\tau(\tau-u)C_\zeta(u)\,du .\tag{1}
$$
Indeed insert two streaming operators by Duhamel's formula and use $L_\zeta1=0$. This identity is for the linear response, without assuming a positive real-space kernel.

## 2. Soft Umklapp and the normal-only invariants

Let $W$ be the full diagonal loss multiplier and $W_{\rm U}$ its Umklapp part. Thus $W$ is $\omega(q_0)^2$ times the three-variable delta integral in $d\mu$ at fixed $q_0$. By LS Lemma 4.1 it is positive and continuous off zero with
$$
 W(q)\sim w_* |q|^{5/3}.
$$
With our units $w_*=\int_0^\infty du/\sqrt{u^4/64+u}$. This follows also by scaling the LS integral (2.6)–(2.8) near its opposite endpoint $2\pi-y=|q|^{1/3}u$, with the frequency and measure convention above.

Every interior event with $\Delta q=2\pi$ has two positive incoming and two negative outgoing momenta. To see this put $s=q_0+q_1$. If $0<s\le\pi$, the outgoing pair is negative, and the minimum possible outgoing energy is $2+2\cos(s/2)$. This is also the supremum for a mixed incoming pair, reached only at the zone boundary. Use concavity on the positive half-zone for the first claim and monotonicity for the second. Exchange and reflect for $\pi<s<2\pi$. Other orientations follow by parity.

Take $q_0=u\downarrow0$. Write the four magnitudes as
$$
 u,\quad \pi-y,\quad x,\quad \pi-(u+x-y).
$$
Up to exchange of the last two legs, $x,y\to0$. Indeed at $u=0$ the incoming energy is at most two and the preceding outgoing lower bound forces the endpoint configuration. Write $h(a)=2\sin(a/2)$ on the positive side. In the energy constraint
$$
 h(u)+h(\pi-y)=h(x)+h(\pi-u-x+y)
$$
the derivative of the right side in $x$ tends to one. The solution has $x=u+O((u+y)^2)$. The allowed interval for $y$ is $0\le y\le u+x$, so has length $2u+O(u^2)$ by the implicit function theorem. Both outgoing orderings contribute, giving
$$
 W_{\rm U}(u)=4u^3(1+O(u)),\qquad
 W_{\rm U}(u)/W(u)\sim (4/w_*)u^{4/3}. \tag{2}
$$

We need more than (2). I claim the locally integrable normal collision invariants in the open sign branches have the form
$$
 F(q)=a+b\,\omega(q)+c\,q \quad\text{a.e.} \tag{3}
$$
For a fixed $p\in(0,\pi)$ and sufficiently small $u>0$ the normal event $(p,u)\to(p+u+x,-x)$ exists with
$$
 x=r(p)u+O(u^2),\qquad r(p)=\frac{1-\cos(p/2)}{1+\cos(p/2)}.
$$
It is obtained by solving $h(p)+h(u)=h(p+u+x)+h(x)$. Write $F_\pm(p)=F(\pm p)$. On this regular patch,
$$
 F_+(p)+F_+(u)=F_+(p+u+x)+F_-(x). \tag{4}
$$
To see that $F_+$ admits a smooth representative on the open branch, average (4) over $u$ against a smooth unit-integral bump supported in a sufficiently small positive interval, locally uniformly in $p$. Both $u\mapsto x$ and $u\mapsto p+u+x$ are smooth diffeomorphisms there, with derivatives bounded away from zero. Changing variables gives smooth compactly supported integration kernels in the right side. Reflection gives the other representative. Equation (4) then holds pointwise inside these patches.

Differentiate in $p$. Since $x_p=r'(p)u+O(u^2)$ with $r'(p)>0$,
$$
 F_-'(x)=\frac{F_+'(p)-F_+'(p+u+x)(1+x_p)}{x_p}
$$
has a finite limit as $u\downarrow0$. As $x$ covers a whole right neighborhood of zero this gives the one-sided derivative limit. Repeat by reflection. The two function limits at zero agree by (4). Denote the branch derivative limits by $A_+,A_-$. Comparing first powers of $u$ gives
$$
 F_+'(p)=\frac{A_+-r(p)A_-}{1+r(p)}
 =\frac{A_+-A_-}2+\frac{A_++A_-}2\cos(p/2).
$$
Integration and reflection prove (3). Conversely these functions conserve the stated quantities. The constant in $F$ is excluded by $f=F/\omega\in L^2$, so
$$
 \ker L_{\rm N}=\operatorname{span}\{1,e\},\qquad
 e=\frac{q/\omega}{\sqrt{2\log2}} .
$$
With any $\zeta>0$ only $1$ survives, since $\Delta q$ is nonzero on an Umklapp patch of positive measure.

The coefficients of the two-mode dynamics are
$$
 c=\langle v,e\rangle=\sqrt{\frac{\log2}{2}},\qquad
 d=\langle e,L_{\rm U} e\rangle
 =\frac{\pi^2}{2\log 2}\int_{\rm U}d\mu>0 .
 \tag{5}
$$
Indeed $\langle v,q/\omega\rangle=\log2$ and $\|q/\omega\|^2=2\log2$ by integrating $x\cot x$ and $x^2\csc^2 x$ on $[0,\pi/2]$ with $x=q/2$. Also $\|v\|^2=1/2$.

## 3. A joint wave and current diagnostic

Take $\tau\to\infty$, $\zeta\tau\to h_0\in[0,\infty)$ and $k\tau\to\kappa$. Then
$$
 C_\zeta(\tau)\ \longrightarrow\ c^2 e^{-d h_0},\qquad
 E_\zeta(k,\tau)\ \longrightarrow\ Y(1),
$$
where
$$
 Y''(s)+d h_0 Y'(s)+c^2\kappa^2Y(s)=0,\qquad
 Y(0)=1,\quad Y'(0)=0. \tag{6}
$$
Expand the exponential on the unit interval around $\tau L_{\rm N}$ with bounded perturbation $\tau\zeta L_{\rm U}+i\tau k v$. At each strictly positive segment length the unperturbed semigroup converges strongly to the kernel projection by the spectral theorem. Dominated convergence on the time simplices and the exponential-series majorant yield the projected two-dimensional evolution. The compressed perturbation in the basis $1,e$ has diagonal $(0,d h_0)$ and off-diagonals $i\kappa c$. This proves (6) and the current formula without a gap assumption in unweighted $L^2$.

In particular for $1\ll\tau\ll\zeta^{-1}$ the predictions are $E\to\cos(c\kappa)$ and $C/C(0)\to\log2$. For fixed $\zeta>0$, the same argument expanding around $\tau L_\zeta$ gives $E\to1$ on this scale $k\tau\to\kappa$ and $C\to0$. Thus the mere scarcity of soft Umklapp does not generate an additional ballistic pulse of nonvanishing weight in that limit.


## 4. A uniform resolvent expansion

On the odd subspace let
$$
 R_\zeta(\lambda)=\langle v,(\lambda+L_\zeta)^{-1}v\rangle,
 \qquad
 A_*=\frac{w_*^{-3/5}}{\pi}\int_0^\infty\frac{du}{1+u^{5/3}} .
$$
In the unrestricted joint limit $\lambda\downarrow0$, $\zeta\downarrow0$,
$$
 R_\zeta(\lambda)=
 \frac{c^2}{\lambda+d\zeta}+A_*\lambda^{-2/5}
 +o\left(\frac1{\lambda+\zeta}+\lambda^{-2/5}\right). \tag{7}
$$
The error is relative to the sum, not separately to the smaller term. For each fixed $0<\zeta\le1$ the leading asymptotic is $A_*\lambda^{-2/5}$ with the **same** coefficient.

### Weighted coercivity

Set $A_j=W^{-1/2}L_jW^{-1/2}$ for $j={\rm N},{\rm U}$, defined by the quadratic forms. They are bounded since $|\Delta F|^2\le4\sum_i |F(q_i)|^2$ and the coarea measure has all leg symmetries. They have the form
$$
 A_j=W_j/W-B_j
$$
with compact $B_j$. Indeed the absolute kernels of the off-diagonal pieces are bounded by sums of the two nonnegative weighted pair kernels in LS (2.6), (2.9), as restricting the positive resonance measure can only decrease a pair marginal. Both dominating integral operators are compact by LS Propositions 4.3–4.4 and Lemma 4.1. For clarity, domination of the kernels suffices here. In a bilinear test on two unit vectors, parts where either vector has magnitude above $M$ give uniformly small contributions as $M\to\infty$: their absolute values have $L^1$ norm $\le1/M$, are bounded in $L^2$ and thus weakly null, to which compactness applies. With bounded vectors truncate the kernel at large height in $L^1$ (the positive majorant is integrable by testing on constants). The truncated kernels are Hilbert–Schmidt, proving compactness.

The ratio $W_{\rm N}/W$ is bounded below. Near zero this follows from (2). On a compact interval up to $\pi$ use a normal collision with the specified positive $q$ as the large **outgoing** momentum. Put $p=q-u-x$ and solve $h(p)+h(u)=h(q)+h(x)$ for small $u>0$. At $u=0$ the derivative in $x$ of the difference is $-1-h'(q)$, bounded away from zero, and $x/u\to r(q)>0$ uniformly there. Thus a uniform positive coarea patch remains, even approaching the zone end. Use reflection for negative $q$.

Consequently $A_{\rm N}$ has a spectral gap off its kernel by compact perturbation of a strictly positive multiplier. Its odd kernel consists exactly of multiples of $W^{1/2}e$. In (3) take $F=\omega W^{-1/2}\psi$ for a weighted test vector $\psi$. The patches used in the proof require only local integrability away from zero. The form representation extends by continuity to these vectors since the form $\frac14\int|\Delta F|^2\,d\mu$ is at most $4\|\psi\|^2$. The full weighted operator $A_{\rm N}+A_{\rm U}$ is strictly positive on the odd subspace by (3) and (5).

### Separating the near-null direction

Define
$$
 D_\lambda=\sqrt{W/(\lambda+W)},\quad
 M=\frac{\lambda}{\lambda+W}+D_\lambda(A_{\rm N}+\zeta A_{\rm U})D_\lambda,\quad
 f_\lambda=\frac{v}{\sqrt{\lambda+W}},\quad h_\lambda=\sqrt{\lambda+W}\, e .
$$
Then $R_\zeta=\langle f_\lambda,M^{-1} f_\lambda\rangle$. The difference $M-(A_{\rm N}+\zeta A_{\rm U})$ tends to zero in operator norm uniformly in $\zeta\in[0,1]$. The compact parts use strong convergence of $D_\lambda$ and self-adjointness. The multiplication difference equals $(1-\zeta)\lambda W_{\rm U}/[(\lambda+W)W]$, uniformly small by (2). With $Q_\lambda$ the projection off $h_\lambda$, the inverse $G=(Q_\lambda M Q_\lambda)^{-1}$ on its range, extended by zero, is therefore uniformly bounded in the joint limit by the weighted gap and $h_\lambda\to W^{1/2}e$.

The squared norm $\|f_\lambda\|^2\sim A_*\lambda^{-2/5}$ follows by scaling $q$ by $(\lambda/w_*)^{3/5}$. The normalized vectors are weakly null and concentrate at $q=0$. Hence $\|(M-I)f_\lambda\|=o(\|f_\lambda\|)$ by compactness and (2). The component parallel to $h_\lambda$ is bounded since $\langle h_\lambda,f_\lambda\rangle=c$. Applying the bounded compressed inverse gives
$$
 \langle f_\lambda,G f_\lambda\rangle
 =A_*\lambda^{-2/5}(1+o(1)).
$$
For fixed $\zeta>0$ the full inverse is uniformly bounded by the same argument using $A_{\rm N}+\zeta A_{\rm U}\ge\zeta(A_{\rm N}+A_{\rm U})$. This proves the fixed-$\zeta$ claim.

For the remaining Schur term, the identities
$$
 \langle h_\lambda,M h_\lambda\rangle=\lambda+\zeta d,\qquad
 \|M h_\lambda\|\le
 \lambda\|e/\sqrt{\lambda+W}\|+\zeta\|D_\lambda A_{\rm U} W^{1/2}e\|
 =O(\lambda^{4/5}+\zeta)
$$
give $\|M h_\lambda\|^2=o(\lambda+\zeta)$. The exact extra term in the resolvent is
$$
 \frac{|c-\langle M h_\lambda,G f_\lambda\rangle|^2}
 {\lambda+d\zeta-\langle M h_\lambda,G M h_\lambda\rangle}.
$$
The denominator is $(\lambda+d\zeta)(1+o(1))$ and the numerator correction **before squaring** is $o(\sqrt{\lambda+\zeta}\,\|f_\lambda\|)$. Expanding the square and applying the arithmetic-geometric mean inequality proves (7).

## 5. A later crossover of integrated observables

Write $K_\zeta(\tau)=\int_0^\tau C_\zeta(s)\,ds$. For $\zeta\downarrow0$ and $\tau\zeta\to\infty$, (7) yields
$$
 \begin{aligned}
 K_\zeta(\tau)&=\frac{c^2}{d\zeta}
 +\frac{A_*\tau^{2/5}}{\Gamma(7/5)}
 +o(\zeta^{-1}+\tau^{2/5}),\\
 M_\zeta(\tau)&=\frac{2c^2\tau}{d\zeta}
 +\frac{2A_*\tau^{7/5}}{\Gamma(12/5)}
 +o(\tau/\zeta+\tau^{7/5}). \tag{8}
 \end{aligned}
$$
Indeed consider the positive measures $\tau C_\zeta(\tau s)\,ds/(\zeta^{-1}+\tau^{2/5})$. Along any subsequence where the normalized weights of $\zeta^{-1}$ and $\tau^{2/5}$ tend to $\alpha$ and $1-\alpha$, their Laplace transforms at $r>0$ tend by (7) to $\alpha c^2/d+(1-\alpha)A_* r^{-2/5}$. Hence the limit is an atom of mass $\alpha c^2/d$ at zero plus the density $(1-\alpha)A_*s^{-3/5}/\Gamma(2/5)$. This use of Laplace convergence follows by exponential tilting to finite measures, using the transform at half the tilt for tightness and uniqueness for the limit. Integrate over $[0,1]$ and against $(1-s)_+$, using (1). There is no atom at one. The argument for every such subsequence proves (8).

Thus the integrated current has an extended near-constant range and the energy second moment is linear in time for $\zeta^{-1}\ll\tau\ll\zeta^{-5/2}$. A linear second moment alone does not prove a Gaussian pulse shape. For any fixed $\zeta>0$, only the power terms are leading as $\tau\to\infty$, and monotonicity gives $C_\zeta(\tau)\sim A_*\tau^{-3/5}/\Gamma(2/5)$ by taking difference quotients of $K_\zeta$ on $[(1-h)\tau,\tau]$ and $[\tau,(1+h)\tau]$ and letting $h\downarrow0$. In particular a kinetic algebraic tail at fixed positive $\zeta$ does not measure the strength of Umklapp.


## 6. A finite-grid diagnostic for broadened resonances

A possible loophole in the continuum test is that discrete momenta might exclude nearly all Umklapp events. Here is a sufficient resolution threshold in a **specified** common-linewidth model. Use $N$ equally spaced momenta in the principal zone, omit $q=0$ and replace the energy delta by $\Gamma/[\pi(\Gamma^2+x^2)]$, $0<\Gamma\le\Gamma_0$ for a sufficiently small fixed $\Gamma_0$. Keep exact momentum modulo $2\pi$. Call the two forms $\mathcal D_{\rm N,U}^{N,\Gamma}$, with mesh factor $(1/N)(2\pi/N)^2$ for the three free legs. For fixed profiles with $F=\omega f$ twice continuously differentiable up to each sign-branch endpoint, using the corresponding one-sided zone value, one has
$$
 \begin{aligned}
 \mathcal D_{\rm N}^{N,\Gamma}(f)&\le C_f(1+N^{-4/3}/\Gamma),\\
 \mathcal D_{\rm U}^{N,\Gamma}(e)&\ge c_0
 \qquad \text{if }\Gamma\ge C_0 N^{-4/3}.
 \end{aligned} \tag{9}
$$
These are independent of parity for all large $N$. In addition for even $N$ and **all** such $\Gamma$, the Umklapp form on $e$ is at least $c_1/(N^2\Gamma)$ by the order-$N$ exact flips $(q,\pi-q)\to(-q,-\pi+q)$. Here $q$ ranges over a fixed interior interval. Each event has a nonzero, constant squared jump of quasimomentum. The bound (9) includes $f=v$, for which $F=\sin q$. Thus for $\Gamma\gtrsim N^{-4/3}$ with sufficient constant there is no divergent ratio of normal entropy production on fixed smooth tests to quasimomentum dissipation. This statement is about rates evaluated on those test profiles. A bound on every finite-grid eigenvalue does not follow.

### Reduction to a curved graph

For normal processes with both pairs of the same sign it suffices by reflection to treat positive legs of sum $s\in(0,2\pi]$. Write the incoming pair as $s/2\pm t$ and the outgoing as $s/2\pm u$. Then $|\Delta F|\le C|t^2-u^2|$ by the second derivative bound. The energy difference has magnitude at least $c\sin(s/4)|t^2-u^2|$ by the cosine difference formula. The Lorentzian times the squared jump is bounded uniformly, since $|t|,|u|\le s/2$ and the Lorentzian is bounded by $C/|\Delta\omega|$ off zero. At a permutation the jump vanishes. For two mixed-sign pairs with total $s\ge0$, let their positive legs be $a,c\in[s,\pi]$. The energy of such a pair as a function of $a$ has derivative $\cos(a/2)+\cos((a-s)/2)\ge c'(\pi-a)$. Hence $|\Delta\omega|\ge c''|a-c|^2$ and $|\Delta F|\le C|a-c|$, again sufficient. Negative $s$ follows by reflection. A zone endpoint in one of these estimates is simply interpreted on the chosen branch.

In the remaining normal case one pair is positive and the other mixed, up to exchanging legs and reversing signs. Write the first pair as $s/2\pm t$, $0<s<\pi$, $|t|<s/2$, and the second as $s+x,-x$, $0\le x\le\pi-s$. The exact graph solves
$$
 x_0(t)=2\arcsin(\tan(s/4)\cos(t/2))-s/2.
 \tag{10}
$$
For the normal range, $|\Delta\omega|\ge c|x-x_0|$ even if the solution is outside the allowed interval. Indeed the mismatch is
$4\cos(s/4)[\sin(s/4+x_0/2)-\sin(s/4+x/2)]$.
Both angles are in $[0,\pi/2]$, with at least one uniformly away from $\pi/2$: for $s\ge\pi/2$ use the allowed upper bound on $x$, and otherwise use (10). This proves the comparison by the sine difference formula.

The **same** graph supplies Umklapp when $s+x_0>\pi$, by wrapping $s+x$ to $s+x-2\pi$. There is a compact rectangle in $(s,t)$ where $0<s<\pi$, both incoming legs are interior, $x_0$ stays strictly inside $(0,\pi)$ and $s+x_0$ stays strictly inside $(\pi,2\pi)$. Take $t$ near zero and $s$ sufficiently close to $\pi$ from below. On a fixed small neighborhood of the graph there, the mismatch is bounded above by $C|x-x_0|$ and the Umklapp jump on $e$ is constant.

### Counting within less than a mesh spacing

For completeness the mesh estimate is given explicitly. At fixed grid sum $s$, $t$ runs over a shifted grid of step $\Delta=2\pi/N$ in $(-s/2,s/2)$. Put $T_s=\tan(s/4)$. On that interval
$$
 |x_0''(t)|=\frac{T_s(1-T_s^2)\cos(t/2)}
 {2(1-T_s^2\cos^2(t/2))^{3/2}},
 \qquad
 h_s=c s(\pi-s)\le |x_0''|\le H_s=C(\pi-s)^{-1/2}.
$$
The magnitude decreases with $|t|$. On any subinterval of this grid the exponential sums obey, for integer $j\ge1$,
$$
 \left|\sum_t \exp(2\pi i j x_0(t)/\Delta)\right|
 \le C\left(\sqrt{j N H_s}+\sqrt{N/(j h_s)}\right). \tag{11}
$$
Split into the two half intervals and dyadic curvature bands. On a band with curvature comparable to $r$ the phase in turns, as a function of the **integer grid index**, has second derivative comparable to $\lambda=j r/N$ of fixed sign. The second derivative test over $M$ terms gives $C(M\sqrt\lambda+1/\sqrt\lambda)$. To recall a proof, use the trivial bound for $\lambda$ bounded below. Otherwise remove indices where the phase derivative is within $2\sqrt\lambda$ of an integer. There are $O(M\lambda+1)$ such integer crossings or neighborhoods, each costing $O(1/\sqrt\lambda)$ indices by the lower curvature bound. The remaining intervals have monotone consecutive phase differences separated from integers by order $\sqrt\lambda$, discarding one endpoint per interval if needed. Summation by parts using $1/(e^{2\pi i d}-1)$ for the consecutive difference $d$ gives $O(1/\sqrt\lambda)$ per interval by the total variation on that separated range. Summing the band estimates gives (11) by a geometric series for the inverse square roots.

For $N^{-1/3}\le a\le1/4$, count grid points with $\operatorname{dist}(x_0(t)/\Delta,\mathbb Z)\le a$. Majorize and minorize this indicator by periodic smooth bumps of width proportional to $a$, integrals comparable to $a$, and Fourier coefficients bounded by $C a(1+|j|a)^{-2}$. These follow by scaling a fixed cutoff and integrating twice by parts. The zero terms are constant multiples of $a$ times the number of grid points. The absolute error from (11) is at most
$$
 C\left(\sqrt{N H_s/a}+\sqrt{N a/h_s}\right).
$$
The sums of $\sqrt{H_s}$ and $1/\sqrt{h_s}$ over $0<s<\pi$ on the grid are $O(N)$, including the last row which is at least $\pi/N$ from $\pi$. Thus the total error over all sums is $O(N^{5/3})$.

For the normal upper bound this gives at most $C(N^3 z+N^{5/3})$ triples with $|x-x_0|\le z$. Use $a=\max(z/\Delta,N^{-1/3})$ for small $z$, and direct counting when $z/\Delta\ge1/4$. Splitting into $|x-x_0|\le\Gamma$ and dyadic annuli beyond, with Lorentzian bound $C2^{-2j}/\Gamma$ on the $j$th annulus, proves the first line of (9). On the compact Umklapp rectangle the minorant instead gives at least $cN^3\Gamma$ triples with $|x-x_0|\le\Gamma$ when $C_0N^{-4/3}\le\Gamma\le\Delta/4$ for sufficiently large $C_0$. For $\Gamma$ between $\Delta/4$ and $2\Delta$ use the lower count at $\Delta/4$, and for larger widths count directly, keeping $\Gamma_0$ inside the fixed patch. The Lorentzian on these triples is at least $c/\Gamma$, proving the second line.

## Interpretation and limitations

A numerical test can compare the jump forms for signed quasimomentum and a smooth heat profile at the measured width, and test (6) simultaneously on a local pulse and the equilibrium current. In the idealized model a transient algebraic current tail or a diverging ratio of single-mode lifetimes alone is insufficient. If a common dimensionless width were proportional to $g^2$, the resolved-grid criterion in (9) would require $N\ge C g^{-3/2}$. This conditional criterion is not a microscopic phase boundary. For a mode-dependent broadening, one must recheck the weighting. For example uniform comparability of all widths to $\Gamma$ suffices for (9) up to constants by comparison of Lorentzians.

The damping parameter $\zeta$ is a controlled deformation of the collision kernel. No derivation makes it small for the physical classical chain. The bounds do not rule out a different mechanism involving higher collisions, extreme under-resolution or coupling to other hydrodynamic variables. They do not claim a Gaussian propagator from (8), an exact time law for the microscopic lattice, or a complete $(g,N)$ diagram. For related finite-size and transient work see [the resonance-network study](https://arxiv.org/abs/2603.23347) and [the weak-anharmonicity study](https://arxiv.org/abs/2610.09936).

Run `python -B -I -X utf8 check.py` with NumPy and SciPy for targeted checks of the coarea factors, acoustic rates, projected constants and the finite-grid diagnostic. [Output](check_output.txt) · [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
