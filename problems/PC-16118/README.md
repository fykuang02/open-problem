# PC-16118 · Diffusion at every positive exchange-noise strength in an isotropic spin chain

**Result for a stochastic integrability-breaking perturbation at infinite temperature.** For the qubit Heisenberg chain with independent temporally white exchange noise of variance rate $\gamma>0$ and coherent swap coupling $J$, I obtain a diffusive Gaussian limit with
$$
 \mathcal D=\gamma+J^2/\gamma .
$$
The proof works for any ratio $|J|/\gamma$. There is a joint weak-noise and large-time window, including $t\gg J^2/\gamma^3$ for fixed nonzero $J$ as $\gamma\downarrow0$. This is an upper timescale for an order-one superdiffusive signal, not a matching lower bound on its lifetime. For noise amplitude $g=\sqrt\gamma$ in fixed microscopic units it scales as $g^{-6}$. The proof does not cover low temperatures, the zero-noise long-time behavior of static deformations, or an individual noise realization. Section 7 adds an all-time exclusion estimate for noisy power-law exchanges. Sections 9–13 establish diffusion for joint stationary ergodic bounded spatial disorder with uniformly positive swap noise. In particular independent fluctuations of the coherent couplings enter the weak-exchange coefficient with a factor $2/\pi$, while a spatially constant exchange has factor one.

The model is the fluctuating exchange process in [Claeys, Lamacraft and Herzog-Arbeitman, Eqs. (3)–(5)](https://arxiv.org/pdf/2110.06951). Their Eq. (13) gives the coefficient to second order at strong noise in units $\gamma=1$. The argument below identifies the exact coefficient of the long-time **integrated** second moment, without a noise expansion or closure of the two-body equations. See [De Nardis et al.](https://arxiv.org/abs/2102.02219) and [McCarthy, Gopalakrishnan and Vasseur](https://arxiv.org/abs/2402.18661) for the context of transient superdiffusion. An exponent of six here does not identify the mechanism of a static perturbation.

## 1. Statement and convention

On a ring of $N$ sites let $P_x$ interchange the qubits at $x,x+1$. The averaged Heisenberg generator and normalized trace inner product are
$$
 L A=\sum_x\big(iJ[P_x,A]+\gamma(P_x A P_x-A)\big),\qquad
 \langle A,B\rangle=2^{-N}\operatorname{Tr}(A^\dagger B).
$$
Independent Poisson swap events of rate $\gamma$ together with the coherent evolution yield the same averaged generator. Global SU(2) is preserved. At $\gamma=0$ the Hamiltonian is the isotropic chain up to normalization and a constant. For $\gamma>0$ a stationary operator on a finite ring must commute with every swap by the dissipation identity below. In particular the extra local charges of the clean chain are not conserved as a family.

Let $e=N^{-1/2}\sum_x e^{ikx} Z_x$ with allowed momentum $k$. Denote the thermodynamic limit of $\langle e,e^{tL} e\rangle$ by $C(k,t)$. This is the spatial transform of the averaged normalized two-point function $C_x(t)$ of one spin component at zero field. Set $b=1-e^{ik}$, $\omega=|b|^2$, $a=\mathcal D\omega$ and $c=J/\gamma$. Then
$$
 0\le1-C(k,t)\le a t,\qquad
 \sup_{t\ge0}|C(k,t)-e^{-at}|\le 5|c|\sqrt{|b|}\quad (0<|b|\le1). \tag{1}
$$
In addition the signed second moment $M_2(t)=\sum_x x^2 C_x(t)$ satisfies
$$
 0\le 1-\frac{M_2(t)}{2\mathcal D t}
 \le 5 |c|(\mathcal D t)^{-1/4},\qquad \mathcal D t\ge1. \tag{2}
$$
Spatial reflection makes the first moment zero. No positivity of each real-space correlator is assumed.

All estimates will be made on finite rings before the thermodynamic limit. For clarity, convergence at fixed time and finite spatial moments follow from the local bounded-generator propagation bound, for instance [Poulin, Lieb–Robinson bound for general Markovian quantum dynamics](https://arxiv.org/abs/1003.3675). Each term is a bounded nearest-neighbor generator annihilating the identity, and all sums over subsets generate unital contractions in operator norm. Cutting bonds at distance $r$ from a local observable thus gives error at most $C e^{v t-\mu r}$, by Duhamel across the two boundary bonds and the propagation bound. Tracing against a traceless distant spin gives the same decay outside the cone. Hence ring momenta tending to arbitrary real $k$ give the claimed Fourier function and its fixed-time derivatives.

## 2. Gradient structure and energy

Use the direct sum of one copy of the operator Hilbert space per bond. Define
$$
 (\nabla A)_x=\frac{A-P_x A P_x}{\sqrt2},\qquad
 (B U)_x=iP_x U_x .
$$
Then $B^*=-B$, $B^2=-1$, and
$$
 L=-\nabla^* H\nabla,\qquad H=\gamma I-J B,\qquad
 \|H\|=\sqrt{\gamma^2+J^2}=\sqrt{\gamma\mathcal D}.
$$
Indeed $\nabla_x^*\nabla_x=I-\operatorname{Ad}_{P_x}$ and $\nabla_x^* iP_x\nabla_x A=i[P_x,A]$, where $P_x$ in the middle acts by left multiplication. Write
$$
 u_x=\frac{e^{ikx}}{\sqrt{2N}}(Z_x-Z_{x+1}),\qquad w=Bu.
$$
We have $\nabla e=b u$, $\nabla^*\nabla e=\omega e$, $\|u\|=\|w\|=1$ and $\langle u,w\rangle=0$.

For $U(t)=e^{tL^*}e$,
$$
 \gamma\int_0^t\|\nabla U(s)\|^2ds
 =\frac{1-\|U(t)\|^2}{2}\le1-\Re C(k,t),
$$
using $C$ also for its finite-size version. It is real by reflection and preservation of Hermitian operators. Integrating $\partial_t C=-\langle\nabla U,H\nabla e\rangle$ and using Cauchy–Schwarz bounds $1-C$ by $\sqrt{at}\sqrt{1-C}$. This proves the first part of (1). It also gives
$$
 \|U(s)-e\|\le\sqrt{2as}.
 \tag{3}
$$

## 3. Two-spin corrector

Here is the mechanism for saturation of the energy bound. Set
$$
 W_{x,y}=(Y_x X_y-X_x Y_y)/\sqrt2,\qquad
 F_R=\frac{1}{\sqrt{2N}}\sum_x e^{ikx}\sum_{r=1}^R h_r W_{x,x+r},
 \qquad h_r=1-\frac{r-1}R,\quad h_{R+1}=0 .
$$
For integer $R\ge1$, $N>2R+4$, the Pauli basis gives
$$
 \langle e,F_R\rangle=0,\quad
 \|F_R\|^2=\tfrac12\sum_{r=1}^R h_r^2\le R/2,\quad
 \|\nabla F_R-w\|^2=
 \tfrac12\sum_{r=1}^R
 \big[(h_r-h_{r+1})^2+|h_{r+1}-e^{ik}h_r|^2\big].
 \tag{4}
$$
In fact $iP_x(Z_x-Z_{x+1})=Y_x X_{x+1}-X_xY_{x+1}$. The two sites straddling the differentiated bond give $w_x$ exactly, since interchanging them negates $W$. For a third site to the left, the coefficient difference is $h_r-h_{r+1}$ times a phase. To the right it is $h_{r+1}-e^{ik}h_r$ times a phase. These are orthogonal pairs of Pauli strings. Thus, with $E_R=\nabla F_R-w$,
$$
 \|E_R\|\le R^{-1/2}+|b|\sqrt{R/2}.
$$
Take $\psi=e+z$ with $z=c b F_R$. The key local cancellation is
$$
 H(u+cw)=\mathcal D u .
$$
It uses the exact complex structure $B^2=-I$. Therefore
$$
 L\psi=-a e-\nabla^* G,\qquad G=c b H E_R .
 \tag{5}
$$
The residual need only be small as a divergence. Bounding its ordinary norm before integration would lose a power of wavelength.

## 4. Uniform Fourier limit and second moment

Let $g(s)=\langle U(s),z\rangle$, so $g(0)=0$. Equations (3)–(5) yield
$$
 C(t)-e^{-at}=-g(t)+a\int_0^t e^{-a(t-s)}g(s)\,ds
 -\int_0^t e^{-a(t-s)}\langle\nabla U(s),G\rangle\,ds .
 \tag{6}
$$
For the first two terms use $2\|z\|$. For the last use
$\int_0^t e^{-2a(t-s)}ds\le 1/(2a)$ and the energy integral at most $1/(2\gamma)$. This gives the time-uniform bound
$$
 |C(t)-e^{-at}|
 \le |c|\left(\sqrt{2R}|b|+\tfrac12\|E_R\|\right).
$$
Taking $R=\lceil1/|b|\rceil$ proves (1).

For the second moment use $|g(s)|\le\sqrt{2at}\|z\|$ by (3). In the last term use instead the integral bounds $t$ for the squared exponential and $at/\gamma$ for the squared gradient. Thus for $k\ne0$,
$$
 \frac{|C(t)-e^{-at}|}{at}\le |c|\left(2\sqrt{\frac{R}{\mathcal D t}}+\|E_R\|\right).
$$
First take the thermodynamic limit at fixed $R$, then $k\to0$. The left side tends to $|1-M_2(t)/(2\mathcal D t)|$. Choose $R=\lceil\sqrt{\mathcal D t}\rceil$ and use the first inequality of (1) for the sign to prove (2). The case $k=0$ in (1) follows directly from conservation.

## 5. Which crossover statement follows

For fixed $p$ set $k=p/\sqrt{\mathcal D t}$. The Fourier limit is $e^{-p^2}$ whenever $\mathcal D t\to\infty$ and $|c|(\mathcal D t)^{-1/4}\to0$. Equivalently there is a weak Gaussian limit on smooth rapidly decreasing test functions by Fourier inversion and $|C|\le1$. The limiting density in the scaled coordinate is $(4\pi)^{-1/2}\exp(-x^2/4)$. This avoids claiming a lattice local limit from a small-momentum argument.

At weak noise and fixed $J\ne0$, the sufficient timescale $c^4/\mathcal D$ is asymptotic to $J^2/\gamma^3$. In the other direction, an order-one loss $1-C(p t^{-2/3},t)\ge\delta>0$ implies $t\le(\mathcal D p^2/\delta)^3$ directly by (1). This excludes an indefinite KPZ window of nonvanishing amplitude in this model. It neither proves KPZ for the clean chain nor proves that the transient lasts to the upper scale. A bound on $M_2(t)/t$ by itself also would not prove convergence of its instantaneous derivative.

## 6. Lower comparison to the clean evolution

For the nearest-neighbor problem let $C_0$ denote the clean Fourier correlator with the same $J$. There is a constant $K$, independent of momentum and noise strength, such that
$$
 |C(k,t)-C_0(k,t)|\le K\gamma t(1+|J|t). \tag{7}
$$
This is a weak but complementary statement at early times. To verify it, put $S=\nabla^*\nabla$. On Pauli strings $S$ preserves the number $m$ of nonidentity factors and has norm at most $4m$ on that subspace. Indeed it is the graph Laplacian of adjacent letter exchanges with degree at most $2m$. Write $e_s$ for the clean evolved normalized Fourier vector. For $m$ larger than a sufficiently large multiple of $1+|J|s$, its projection to strings with at least $m$ letters has norm at most $C e^{-c_0 m}$, uniformly in $N$. To see this, truncate the evolved single-site operator at radii $r$ by evolving on the corresponding interval. A radius-$r$ difference from the preceding truncation is traceless and has norm at most $C e^{v|J|s-\mu r}$ by locality. The normalized momentum sum of translates of this difference has norm at most $\sqrt{4r+1}$ times that bound by orthogonality of disjoint translates. When the support wraps around the ring use the full evolution as the last truncation and $\sqrt N$ instead. The terms with $2r+1<m$ project to zero, and summing the remaining tail gives the estimate. Since $\|e_s\|=1$, it follows that $\|S e_s\|\le C(1+|J|s)$. Apply Duhamel with perturbation $-\gamma S$ and the noisy contraction on the other side to get (7).

Thus if the clean spin correlator has a nontrivial KPZ Fourier limit along $k=p t^{-2/3}$, the same limit holds in the joint window $t\to\infty$, $\gamma t(1+|J|t)\to0$. This conditional lower window and the upper scale of §5 leave a large gap.

## 7. An exclusion bound for power-law and disordered exchanges

The following variant needs no translation invariance. Keep the same nearest-neighbor swap noise but use a static coherent Hamiltonian
$$
 H_{\rm spin}=\sum_{x,r}J_{x,r}P_{x,x+r},\qquad
 |J_{x,r}|\le j_r,\quad 1\le r<N/2.
$$
Write $C_N(k,t)$ for the spatially averaged mode matrix element on the ring. We need no reality assumption for this estimate. In particular the estimate applies when a power-law exchange is added to the nearest-neighbor chain. Define
$$
 B(k)^2=2\sum_{s\ge1}
 \left(\sum_{r\ge s} j_r\min(r|b|,2)\right)^2 .
$$
For finite systems truncate the sums at the largest range present. Then
$$
 |1-C_N(k,t)|\le \frac{t}{\gamma}\big(\gamma|b|+B(k)\big)^2. \tag{8}
$$
For the proof set $v_{x,r}=\langle W_{x,x+r},U\rangle$ for arbitrary $U$, with $v_{x,0}=0$. The nearest-neighbor form controls a discrete radial derivative:
$$
 \sum_{x,r}|v_{x,r}-v_{x,r-1}|^2\le\|\nabla U\|^2.
$$
At $r=1$ antisymmetry on the bond gives twice the needed squared modulus. For $r\ge2$ the swap at $(x+r-1,x+r)$ interchanges the two indicated orthonormal strings. Their antisymmetric combination contributes the squared difference. These comparisons are orthogonal for each bond, since the other endpoint $x$ is distinct. A commutator with the mode gives
$$
 i[H_{\rm spin},e]=
 \sqrt{2/N}\sum_{x,r}e^{ikx}J_{x,r}(1-e^{ikr})W_{x,x+r}.
$$
Telescope each $v_{x,r}$ from zero and apply Cauchy–Schwarz to the increments. The coherent contribution to the mode derivative is bounded by $B(k)\|\nabla U\|$. The noise costs $\gamma |b|\,\|\nabla U\|$. The same integrated dissipation as in §2 with $1-\Re C_N\le |1-C_N|$ proves (8).

In particular if $\sum_{s\ge1}(\sum_{r\ge s} r j_r)^2<\infty$, (8) is $O(t|k|^2)$ at fixed $\gamma$. This includes a bounded disordered **dipolar** envelope $j_r\le C r^{-3}$, with no logarithmic loss. For $j_r\le C r^{-\alpha}$ with $2<\alpha<5/2$, splitting both sums at $1/|b|$ gives $B(k)^2=O(|b|^{2\alpha-3})$. Indeed the inner sum is $O(|b|s^{2-\alpha})$ below the split and $O(s^{1-\alpha})$ above. At $5/2$ the bound is $O(|b|^2\log(e/|b|))$. Consequently an order-one KPZ Fourier signal at fixed nonzero noise is excluded for every $\alpha>9/4$. The exclusion passes to any thermodynamic limit of these observables. It supplies no Gaussian limit for the long-range case. In the qubit case (8) holds unchanged if $P_{x,y}$ in the coherent Hamiltonian is replaced by $(X_x X_y+Y_x Y_y)/2$, with arbitrary additional real terms diagonal in the $Z$ basis. Indeed $P_{x,y}$ differs by a diagonal operator, so the commutator with $e$ is unchanged and the full coherent evolution remains skew-adjoint. This includes the longitudinal response of noisy XY and XXZ chains, even though their continuous symmetry may be smaller. It does not extend the exact nearest-neighbor coefficient (2) to these Hamiltonians. Unbounded close-pair couplings without a summable envelope and evolution without swap noise are outside (8).

## 8. Other onsite dimensions

The same estimates and nearest-neighbor diffusion constant hold on fundamental $\mathrm{SU}(m)$ swap chains. Use any traceless Hermitian one-site matrix $Z$ with normalized squared trace one and define $W=iP(Z\otimes I-I\otimes Z)/\sqrt2$. This is a unit antisymmetric pair under site interchange, with both partial traces zero because the partial traces of $P(Z\otimes I)$ and $P(I\otimes Z)$ coincide. Thus distinct unordered pairs are orthogonal and (4) and the radial estimate remain valid. Use an orthonormal onsite matrix basis containing the identity in §6. This extension concerns swaps, which need not equal the bilinear exchange of higher spins.

## 9. Static disorder on top of the temporal noise

Here is a more general result for the infinite qubit chain. Replace $(J,\gamma)$ on bond $x$ by a stationary ergodic process $(J_x,\gamma_x)$, with both variables bounded and $\gamma_x\ge\gamma_*>0$. Keep the independent white noises conditional on this environment. There is a deterministic coefficient $D>0$ such that, for the environment-averaged correlation,
$$
 \lim_{k\to0}\sup_{t\ge0}|C(k,t)-e^{-D|1-e^{ik}|^2t}|=0,\qquad
 \lim_{t\to\infty} M_2(t)/(2t)=D . \tag{9}
$$
In fact the Fourier assertion holds in mean square over the stationary environment for a fixed observation site with a plane-wave input. The supremum in this assertion is **outside** the mean square. The result uses no mixing rate. It makes no claim of an almost-sure rate for a single sample. A nonzero lower bound on the temporal noise is central here. In particular static disorder alone is a different question.

The method uses a Hilbert space of gradients, as in the homogenization of interacting particle systems. See [Funaki, Gu and Wang](https://arxiv.org/abs/2404.12234) for a different, classical non-gradient setting. Here the antisymmetric part couples Pauli strings of different degrees. We need continuity of an unweighted gradient projection, which can be proved degree by degree independently of that coupling. Sections 12–13 give explicit information on $D$, including a correction proportional to $2/\pi$ for spatially independent weak exchange at constant noise.

### The momentum space of a stationary environment

Take a probability space of environments $\xi$ with invertible shift $T$, so $J_x=J_0(T^x\xi)$ and similarly for the noise. A vector at momentum $k$ is a coefficient function on nonempty finite Pauli strings $A$, with
$$
 f_{A+x}(\xi)=e^{ikx}f_A(T^x\xi),\qquad
 \|f\|^2=\sum_{A:\ \min\operatorname{supp} A=0}\mathbb E |f_A|^2 .
$$
Here $A+x$ translates the entire string. Identify the spaces for different $k$ by these representatives. The normalized mode $e$ is the constant coefficient one on the representative $Z_0$. The bond space sums over **all** strings at a distinguished bond $(0,1)$, with environment expectation and no quotient by translations. Set
$$
 (\partial_k f)_A=(f_A-f_{P_0 A P_0})/\sqrt2,
 \qquad H=\gamma_0 I-J_0 B,\quad B U=iP_0 U .
$$
The gradient $\partial_k$ is a closed direct sum by the number $n$ of nonidentity letters. On each degree $\|\partial_k\|^2\le4n$, by summing over at most $2n$ affected bonds per string and changing anchors by stationarity. In particular vectors of finite shape support and bounded coefficients are a core, and their gradients are continuous in $k$. The closed sectorial form $\langle\partial_k f,H\partial_k g\rangle$ gives a contraction semigroup with generator $L_k=-\partial_k^*H\partial_k$. The adjoint uses $H^*$ and gives the same dissipation estimate with $\gamma_*$. Calculations on the core agree with the physical generator lifted by the displayed translation rule. Indeed taking the adjoint of the bond difference sums over translates of the bond, with the phase and shift undone. The two local identities in §2 then recover the commutator and the noise.

To justify the use of the semigroup for a plane wave of infinite extent, first differentiate at zero time. Each application of $L_k$ increases degree by at most one, since the input to $B$ is antisymmetric on that bond. Its norm from degrees through $n$ is at most $4\|H\|\sqrt{n(n+1)}$. Hence $e$ is an analytic vector, with $\|L_k^m e\|\le C^m(m+1)!$. The same factorial bound in operator norm holds for $L_{\rm phys}^m Z_x$, supported within $m$ of $x$, by counting the bonds meeting the growing interval. For any compact time interval the propagation estimate in §1 bounds the sum over $x$ of
$$
 \big|\langle Z_0,e^{t L_{\rm phys}} L_{\rm phys}^m Z_x\rangle\big|
$$
by $C_t (C')^m(m+1)!$, uniformly in the environment. Inside the enlarged support one uses contraction, outside it one sums the exponential tail, absorbing polynomial support factors in $C'$. The same argument works for each fixed finite output string. Consequently the physical plane-wave output at each representative and the corresponding coefficient of $e^{tL_k} e$ are real analytic in time as environment $L^2$ functions. They agree to every order at zero by the core computation, hence agree at all finite times. In particular $C(k,t)=\langle e,e^{tL_k}e\rangle$. The fixed-environment two-point matrix is symmetric because matrix transposition in the computational basis exchanges $L_{\rm phys}$ with its adjoint and fixes each $Z_x$. Stationarity then makes $C$ real and even without requiring reflection invariance of the disorder law.

## 10. The projection at zero momentum

Write $G_k=\overline{\operatorname{ran}\partial_k}$, with unweighted orthogonal projection $\Pi_k$. Define $u=(Z_0-Z_1)/\sqrt2$ and $w=Bu=W_{0,1}$. Write $u_X,u_Y,u_Z=u$ for the three such single-letter differences. Then
$$
 \partial_k e=b u,\qquad \partial_k^*u=\bar b e,\qquad
 \underset{k\to0,\ k\ne0}{\operatorname{s-lim}}\,\Pi_k
 =\Pi_0+\operatorname{proj}_{\operatorname{span}\{u_X,u_Y,u_Z\}} . \tag{10}
$$
The single-letter formulas follow by reanchoring. In particular the extra three vectors are orthogonal to $G_0$.

**Proof of the projection assertion.** Work separately with fixed counts of each of the three letters, of total degree $n$. Constants in the argument may depend on $n$. At $n=1$ the range on each letter is $u$ for that letter times the range of $1-e^{ik}T$ on environment functions, where $T$ also denotes the unitary shift. The corresponding closed range projection tends strongly to the identity on that coefficient as $k\to0$ through nonzero momenta by the spectral theorem. At $k=0$ it misses exactly the constants by ergodicity.

For $n\ge2$ use the following comparison to labelled particles. A vertex is a tuple of $n$ distinct sites with a fixed assignment of letters to labels. Edges move a label to a vacant neighbor or exchange labels on adjacent occupied sites. Include equal-letter exchanges, with zero gradient on symmetric potentials. A potential obeys the same translation rule and is symmetric under permutations of labels with the same letter. Its edge differences are the lifted bond coefficients times $\sqrt2$. Indeed one can sum over directed edges modulo simultaneous translation by anchoring the affected bond at zero. Dividing the squared edge norm by twice the product of the factorials of the letter counts then gives the bond norm. Equivalently one can anchor the first label at zero, with unitary phases and environment shifts. Write $I_k$ for this isometric embedding of physical antisymmetric bond fields. With the affected bond at zero it assigns $\sqrt2$ times the coefficient at the source word to a directed edge, and zero on edges that do not change the word. Thus the gradient here uses source minus target. On general fields use the antisymmetric projection first. These maps and their adjoints are strongly continuous in $k$, by finite support approximation. The edge space includes both orientations.

First drop the distinct-site restriction and use the ordinary single-coordinate edges on $\mathbb Z^n$. On this free graph the projection onto closed gradients is strongly continuous at zero. To see it, anchor the first label and Fourier transform the $n-1$ relative coordinates. In the spectral representation $e^{iq}$ of $T$, the gradient multiplier for the forward edges has entries up to one common sign
$$
 e^{i(k+q-\sum_{j=2}^n p_j)}-1,\qquad e^{ip_j}-1\quad(2\le j\le n).
$$
Include the inverse shifts for reverse edges. The projection onto this column is continuous at zero momentum for almost every relative momentum, since all $p_j=0$ is a Haar null set. Dominated convergence works even for atoms of the environment spectrum.

To transfer weak limits of gradients, define a retraction of free vertices to distinct-site vertices. Sort the coordinates, breaking ties by labels, then move each successively to the right only as far as required to make the sorted list strictly increasing. Restore the labels. This rule commutes with translation, fixes distinct configurations and moves each label by at most $n$. It need not respect equal-letter symmetry. For each free edge connect the retracted endpoints by a translation-equivariant path of bounded length in the labelled exchange graph. Each label has to move at most $2n+1$ sites. On each connected component of the union of the intervals between the corresponding start and end sites, reorder particles and vacancies by adjacent exchanges in a fixed order. The combined length of the intervals is bounded in terms of $n$ alone. Path overlap is bounded too, since at every intermediate point every label is within a bounded distance of its starting coordinate. Conversely a move to a vacancy is a free edge and a label exchange is two free edges through a coincident configuration.

These two path sums give uniformly bounded edge maps $A_k$ from the distinct graph to the free one and $R_k$ in the opposite direction. Their adjoints as well as the maps are strongly continuous by the overlap bounds and finite support approximation. On gradients they implement respectively extension of a potential by the retraction and restriction. In particular $R_k A_k$ is the identity on closed labelled gradients. The extension and restriction of finite support modulo translations still have finite support modulo translations.

If $g_j\in G_{k_j}$ tends weakly to $g$ as $k_j\to0$, then $A_{k_j}I_{k_j}g_j$ tends weakly to $A_0 I_0 g$, necessarily in the closed free gradient space by the projection continuity there. Restricting gives $I_0 g=R_0 A_0 I_0 g$ in the closed labelled gradients. Average approximating potentials over equal-letter permutations before removing labels. This preserves the limit because $I_0 g$ already has that symmetry. Thus $g\in G_0$ for $n\ge2$. Conversely every core gradient at zero is the strong limit of the same potential's gradients at $k_j$. Applying both facts to $\Pi_{k_j}v$ identifies any weak limit as $\Pi_0 v$ and also gives norm convergence by $\|\Pi_{k_j}v\|^2=\langle v,\Pi_{k_j}v\rangle$. Degree zero has no gradients. Truncating the orthogonal direct sum and using contractivity finishes (10).

## 11. Disorder cell equation and the Gaussian limit

Solve for $F\in G_0$ by
$$
 X=u+F,\qquad \Pi_0 H X=0,\qquad D=\langle u,H X\rangle . \tag{11}
$$
The bounded compression of $H$ on $G_0$ is invertible by coercivity. Its action preserves the real Hermitian subspace after projection, since a bond gradient anticommutes with $P_0$ and $iP_0$ then maps Hermitian operators to Hermitian operators. Thus $X$ has real Pauli coefficients and
$$
 D=\langle X,H X\rangle=\mathbb E\gamma_0\|X\|_{\rm bond}^2\ge\gamma_* ,
$$
where the norm inside the expectation is at one environment. A global rotation by $\pi$ around $Z$ fixes $u$ and reverses $u_X,u_Y$. It commutes with the cell problem, so $H X-Du$ is orthogonal to all three extra currents in (10).

Choose a core $f\perp e$ with $\|\partial_0 f-F\|<\epsilon$, subtracting the $e$ component if necessary. Set
$$
 R_k=\Pi_k[H(u+\partial_k f)-D u],\qquad
 \limsup_{k\to0}\|R_k\|\le\|H\|\epsilon .
$$
This is the step using (10). We have the exact weak identity
$$
 L_k(e+b f)=-D|b|^2 e - b\partial_k^* R_k .
$$
Test against $e^{tL_k^*}v$ and integrate as in (6), now allowing any unit vector $v$. The term containing $bf$ includes its initial value. Since $e^{-at}+a\int_0^t e^{-a(t-s)}ds=1$ with $a=D|b|^2$, the sum of all terms from that correction is at most $2|b|\|f\|$. Cauchy–Schwarz for the divergence uses the integrated dissipation at most $1/(2\gamma_*)$. Therefore
$$
 \sup_{t\ge0}\| e^{tL_k}e-e^{-at}e\|
 \le 2|b|\|f\|+\frac{\|R_k\|}{2\sqrt{D\gamma_*}} .
$$
Send $k$ to zero first and $\epsilon$ to zero second. The mean-square assertion follows by projecting onto the $Z_0$ coefficient. Equivalently this bounds the structure factor starting at a given site by reciprocity.

For the signed second moment put $A=\|H\|^2/\gamma_*$. The energy proof of §2 gives $1-C\le A|b|^2t$. Testing instead with $v=e$, the initial correction vanishes and the bound (3) holds with $A$ replacing $\mathcal D$. Just as in §4,
$$
 \frac{|C(k,t)-e^{-at}|}{at}\le
 \frac{2\sqrt{2A}\|f\|}{D\sqrt t}
 +\frac{\sqrt{A/\gamma_*}}{D}\|R_k\|.
$$
Taking $k\to0$ at fixed $t$, then $t\to\infty$, then $\epsilon\to0$ proves the second part of (9). This argument supplies no sign for the deviation in (9).

**Finite interaction ranges.** Equation (9) and the cell construction also apply with additional bounded real coherent swap interactions at finitely many larger separations. All rates and exchange coefficients must be jointly stationary and ergodic on the same shifted environment. For instance independently choosing one common random coupling for the entire chain can otherwise leave a mixture of diffusion coefficients. For range $r$ express that transposition as $2r-1$ adjacent transpositions. Telescope $I-\operatorname{Ad}_{P_{0,r}}$ through this product, which factors the normalized range-$r$ gradient as $A_{r,k}\partial_k$. Each summand in $A_{r,k}$ reanchors a bond and conjugates by a permutation. Hence $\|A_{r,k}\|\le 2r-1$ and both it and its adjoint are strongly continuous. Replace $H$ throughout the proof of (9) by
$$
 H_k=H-\sum_{r>1} A_{r,k}^* J_{0,r}\,(iP_{0,r}) A_{r,k}
$$
with left multiplication in parentheses, and use $H_0$ in (11). Take $A=(\sup_k\|H_k\|)^2/\gamma_*$ in the moment estimate. These terms are skew-adjoint. At $k=0$, $A_{r,0}$ sends $G_0$ into fields antisymmetric under the long swap and does the same for $u$ by taking the limit of $\partial_k e/b$. The Hermitian and rotation arguments still hold. Finite range changes only constants and the support radius in the analyticity argument. This extension does not give a uniform bound on the cell operator as the cutoff tends to infinity for a dipolar envelope. For the untruncated dipolar case the conclusion remains (8).

## 12. Bounds, rigidity and a two-particle energy

Return to nearest neighbors only. Omit the subscript 0 on the random bond variables and set
$$
 c=\gamma+J^2/\gamma,\qquad r=1/c,\qquad s=J/(\gamma^2+J^2),\qquad
 \theta=\frac{\mathbb E(J/\gamma)}{\mathbb E c},\qquad
 L=\left[\mathbb E(1/\gamma)-\frac{(\mathbb E(J/\gamma))^2}{\mathbb E c}\right]^{-1}.
$$
Here $c$ is a local diffusivity, unrelated to the homogeneous ratio used in §§1–6. Cauchy–Schwarz gives a strictly positive denominator. The bounds are
$$
 L\le D\le (\mathbb E r)^{-1}. \tag{12}
$$
Both are equalities when $s$ is constant almost surely, and both are strict otherwise. Thus a nonconstant medium can have an exact coefficient even with coherent exchange present.

Write $X=a u+d w+V$ with $V$ pointwise orthogonal to $u,w$. The two-dimensional plane is invariant under $H$ and $H^*$. Every centered scalar times $u$ belongs to $G_0$ by the one-letter argument, and the constant field $w$ belongs to $G_0$ by the ramp in (4). Therefore
$$
 \mathbb E a=1,\qquad \gamma a+Jd=D,\qquad \mathbb E(\gamma d-Ja)=0.
$$
Using $\|Y\|_\gamma^2=\mathbb E\gamma\|Y\|_{\rm bond}^2$, completion of squares gives
$$
 D-L=\|X-X_L\|_\gamma^2,\qquad
 X_L=L\left[\frac{1-\theta J}{\gamma}u+\theta w\right],
 \qquad
 D-D^2\mathbb E r=\|X-D(ru+sw)\|_\gamma^2 . \tag{13}
$$
Indeed $\|X_L\|_\gamma^2=L$ and the weighted cross term with $X$ is $L$ by the two mean identities. The second square uses the pointwise middle identity. If $s$ is constant, $D'=(\mathbb E r)^{-1}$ gives $D'(ru+sw)\in u+G_0$ with image $D'u$ under $H$, and $\theta=s$. This proves equality. Conversely if $D=L$, then $H X_L=L[u+c(\theta-s)w]$ must be orthogonal to $G_0$. The potential with coefficient $h(\xi)/\sqrt2$ on $W_{0,1}$ and its prescribed translates has gradient with $w$ component $h$ and no $u$ component. Testing all bounded $h$ forces $s=\theta$.

For the other equality and a sharper bound, let $T$ act on $L^2$ of the environment, put $Q=|I-T|/2$ and $K=(I+Q)^{-1}(I+T)/2$. On the two-particle antisymmetric sector with potential coefficients $f_\ell/\sqrt2$ on $W_{0,\ell}$, $\ell\ge1$, the squared gradient norm is
$$
 \|f_1\|^2+
 \frac12\sum_{\ell\ge1}
 \left(\|f_\ell-f_{\ell+1}\|^2+\|Tf_\ell-f_{\ell+1}\|^2\right).
$$
Its $w$ component is $f_1$. This follows by the same two placements of a third site as in (4), now averaging the shifted coefficients. All remaining word sectors give orthogonal gradients since swapping sites preserves the antisymmetric $X,Y$ sector and its orthogonal complement. Each summand including the factor $1/2$ is
$$
 \langle f_\ell,Q f_\ell\rangle-\langle f_{\ell+1},Q f_{\ell+1}\rangle
 +\|(I+Q)^{1/2}(f_{\ell+1}-K f_\ell)\|^2 .
$$
This is obtained by expansion using $K^*K=(I-Q)/(I+Q)$. For prescribed $f_1$ the infimum of the sum is $\langle f_1,Q f_1\rangle$. The lower bound telescopes. On the complement of constants use $f_\ell=K^{\ell-1}f_1$ and truncate, since $\|K^\ell f_1\|\to0$ there by the spectral theorem. For the constant component use the ramp.

In particular $\|V\|^2\ge\langle d,Q d\rangle$ by closure. The last square in (13) is at least $\gamma_*(\|d-Ds\|^2+\langle d,Qd\rangle)$. Minimizing this expression in $d$ gives
$$
 D\le \left[\mathbb E r + \gamma_* \langle s,Q(I+Q)^{-1}s\rangle\right]^{-1}.
$$
Ergodicity gives the claimed strictness. Slow spatial modulation at phase $q$ contributes weight $|\sin(q/2)|/(1+|\sin(q/2)|)$ in this refinement.

## 13. Explicit weak coherent exchange with spatial disorder

Fix $\gamma$ constant and take $J_x=\lambda j(T^x\xi)$ with $j$ real and bounded. Let $h=\Pi_0(jw)$ and $S=\Pi_0 j B$ restricted to $G_0$. This operator is skew-adjoint on $G_0$. With $\rho=\lambda/\gamma$, (11) gives
$$
 F=\rho(I-\rho S)^{-1}h,\qquad
 D=\gamma+\frac{\lambda^2}{\gamma}
 \langle h,(I+\rho^2 S^*S)^{-1}h\rangle .
$$
By projecting onto the two-particle sector of §12,
$$
 \|h\|^2=\sup_f\{2\Re\langle j,f\rangle-\|f\|^2-\langle f,Q f\rangle\}
 =\langle j,(I+Q)^{-1}j\rangle=:A_j .
$$
Here $f$ is the first coefficient, and all later coefficients have been optimized. Thus for every real $\lambda$,
$$
 \gamma+\frac{\lambda^2 A_j}{\gamma(1+\rho^2\|j\|_\infty^2)}
 \le D\le\gamma+\frac{\lambda^2 A_j}{\gamma} .
$$
For independent identically distributed $j_x$ of mean $\mu$ and variance $\sigma^2$, the spectral measure of $j-\mu$ is flat, so
$$
 A_j=\mu^2+\frac{2}{\pi}\sigma^2,\qquad
 \frac1{2\pi}\int_0^{2\pi}\frac{dq}{1+|\sin(q/2)|}=\frac2\pi .
$$
The error in replacing $D$ by the upper expression is at most $\lambda^4 A_j\|j\|_\infty^2/\gamma^3$. The formula is for weak **coherent** exchange at fixed temporal noise. It cannot be used as an expansion at vanishing temporal noise and fixed static disorder.

**Control of the next term.** In the lower bound one can replace $\|j\|_\infty^2$ by $\|j\|_\infty^2-A_j$. In fact $\langle u,jBh\rangle=-A_j$, so deleting the $u$ component in the projection gives $\|Sh\|^2\le A_j(\|j\|_\infty^2-A_j)$. Apply Jensen's inequality to the spectral measure of $S^*S$ in $h$, treating $h=0$ separately.

For nondegenerate iid disorder and $\lambda\ne0$ the upper bound is strict. The $w$ coefficient of $h$ is $f=(I+Q)^{-1}j$ by the same optimization. Projecting $jBh$ onto centered multiples of $u$ shows $\|Sh\|^2\ge\operatorname{Var}(jf)$. In $L^2$,
$$
 f=\mu+\sum_m c_m (j_m-\mu),
$$
where $c_m$ are the Fourier coefficients of $(1+|\sin(q/2)|)^{-1}$. This follows from the flat spectral measure of the centered process. Given $j_0=j$, the conditional variance of $jf$ is $j^2\sigma^2\sum_{m\ne0}|c_m|^2$. By Parseval the sum is $4/(3\pi)-4/\pi^2$, using the integral of the squared multiplier. The resolvent identity therefore yields
$$
 \gamma+\lambda^2 A_j/\gamma-D
 \ \ge\ \frac{\lambda^2}{\gamma}
 \frac{\rho^2 (\mu^2+\sigma^2)\sigma^2}{1+\rho^2\|j\|_\infty^2}
 \left(\frac4{3\pi}-\frac4{\pi^2}\right) .
$$
Thus the second-order formula for the coefficient has a genuine fourth-order correction in a nonconstant iid medium, in contrast to the exactly quadratic homogeneous result.

**Rigidity beyond iid disorder.** In fact, for a stationary ergodic bounded $j$ at $\lambda\ne0$, equality in the quadratic upper bound requires $j$ constant. The resolvent shows that equality requires $Sh=0$. With $f=(I+Q)^{-1}j$ as above, the centered single-letter test forces $jf=A_j$ almost surely. If $A_j=0$, $j=0$. Otherwise $j$ cannot vanish. Let $f_2=Kf$, the second coefficient of the minimizing extension, with the constant part understood by the ramp limit. The coefficients of $\partial_0^* jBh$ at $Z_0X_1X_2$ and $X_0X_1Z_2$ are respectively
$$
 -j(f_2-Tf)/2,\qquad -(Tj)(f-f_2)/2 .
$$
To see this, apply the two commutators with $P_0$ and $P_1$ to the adjacent and gap-two pairs, using $i[P_0,Y_0]=X_0Z_1-Z_0X_1$ and translating it. Pairs touching an exterior site do not contribute to these two strings. This computation passes from finite potentials to $h$ since the adjoint restricted to three-letter fields is bounded and the optimizing sequence in §12 has the stated first two coefficients in the limit. Both expressions must vanish when $Sh=0$. Thus $Tf=f_2=f$ and ergodicity makes $f$, hence $j=(I+Q)f$, constant. Conversely the homogeneous result attains the bound.

## Reproduction

Run `python -B -I -X utf8 check.py`. Independent checks use direct Pauli multiplication on a small ring, exact strings for the gradient defect at larger cutoffs and evolution of the unclosed many-spin generator at different noise strengths. Additional tests assemble the real gradient matrix on all words through four sites for a period-two medium, check both completed squares, and compare direct minimization in the separation variable with the two-particle spectral symbol. The period-two truncations are tests of the identities, without any assumption that their diffusivities approximate the full cell result monotonically. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
