# Exact zero-field ground states on the infinite lattice

Use the Hubbard Hamiltonian and singlet $\Delta_x$ in [the main note](README.md). This result concerns a state of the infinite CAR algebra on $\mathbb Z^2$. The pair averages below are taken **in that state**. In particular, the volume limit precedes the long-distance limit for states obtained as local limits of tori.

## 1. Variational states and the statement

Let $n_x=n_{x\uparrow}+n_{x\downarrow}$, $r=5/6$, and
$$
 h_x=4n_{x\uparrow}n_{x\downarrow}-
 \sum_{j=1}^2\sum_\sigma
 (c^\dagger_{x\sigma}c_{x+e_j,\sigma}+c^\dagger_{x+e_j,\sigma}c_{x\sigma}).
$$
For $0\le u\le2$ let $\mathcal T_u$ consist of translation-invariant, fermion-parity-even states with $\omega(n_0)=u$. Define
$$
 e(u)=\min_{\omega\in\mathcal T_u}\omega(h_0),\qquad
 \mathcal G_u=\{\omega\in\mathcal T_u: \omega(h_0)=e(u)\},\qquad
 m(u)=\max_{\omega\in\mathcal G_u}|\omega(\Delta_0)|.
$$
These optimizations are over compact sets in the topology of local expectations. Indeed, use diagonal subsequences on nested finite algebras and extend compatible normalized positive functionals by continuity. Product states diagonal in occupation numbers realize all $u$. Averaging over spin rotations preserves $n_x,h_x,\Delta_x$ and gives both spin means $u/2$. No assumption of spin symmetry of the original state is required.

At the prescribed density, $e(r)=e$ and $m(r)=m=-F'_+(0)/2$ in [the field convention of the main note](README.md). In fact
$$
 \mathcal K=\{(\omega(h_0),\omega(\Delta_0)):\omega\in\mathcal T_r\}.
$$
For inclusion from left to right, average the torus states over parity and translations and pass to local limits on fixed boxes embedded in the tori. Local expectation values are compatible since each fixed box eventually embeds without identifications. Conversely average over spin rotations, restrict to a box and insert the periodic seams. The spin means are exact and only $O(L)$ local terms change in the two unnormalized sums. Now apply [the compact variational identity](LOCALIZATION.md).

In the **infinite** system write $\Lambda_\ell=\{0,\ldots,\ell-1\}^2$ and
$$
 B_\ell=\ell^{-2}\sum_{x\in\Lambda_\ell}\Delta_x,\qquad
 D_\ell=\ell^{-2}\sum_{x\in\Lambda_\ell}n_x,\qquad
 A_\infty(\omega)=\lim_{\ell\to\infty}\omega(|B_\ell|),\qquad
 P_\infty(\omega)=\lim_{\ell\to\infty}\omega(B_\ell^\dagger B_\ell).
$$
The local pairs use their actual lattice neighbors, including those outside the box, and $|B_\ell|=(B_\ell^\dagger B_\ell)^{1/2}$. We prove the following statements.

1. Every $\omega\in\mathcal G_r$ is a zero-field ground state on the local number-conserving algebra in the local stability sense below. It is also a ground state on the full CAR algebra for $H-\mu N$ at **any** supporting slope $\mu$ of $e(u)$ at $r$.
2. The limits exist and
   $$
   \max_{\omega\in\mathcal G_r}A_\infty(\omega)=m,\qquad
   m^2\le\max_{\omega\in\mathcal G_r}P_\infty(\omega)\le m. \tag{I}
   $$
   Thus $m>0$ is equivalent to positive $P_\infty$ in some such ground state. Both maxima are unchanged if the states must also be spin-rotation and gauge invariant. Section 4 gives the exact second maximum even with density coexistence.
3. If $\omega\in\mathcal G_r$ has **concentrated total density**, meaning $\lim_\ell\omega((D_\ell-r)^2)=0$, then $P_\infty(\omega)\le m^2$. Such a state with $A_\infty=m$ has $P_\infty=m^2$. In particular if a supporting line touches $e(u)$ only at $r$, the maximum of $P_\infty$ equals $m^2$ and is attained by an invariant zero-field ground state.

For a specified state, the argument uses saturation of $A_\infty$ in addition to concentration to prove equality. No strict convexity assumption is made in (I).

## 2. Local stability with no pairing interaction

The function $e(u)$ is convex by mixing states and lower semicontinuous by compactness. Since $r$ is interior there is a finite $\mu$ such that $e(u)\ge e(r)+\mu(u-r)$ everywhere. For each such $\mu$, every $\omega\in\mathcal G_r$ minimizes the mean of $g_0=h_0-\mu n_0$ over all even translation-invariant states, with no density restriction. Set $G=H-\mu N=\sum_x g_x$ as a formal sum. We will prove
$$
 \omega(C^\dagger[G,C])\ge0\qquad\text{for every local CAR operator } C. \tag{II}
$$
Only finitely many commutators enter because each $g_x$ is local and even. This is the algebraic ground-state condition on local operators. On observables conserving total particle number, $[G,C]=[H,C]$, in particular on the smaller algebra preserving both spin counts.

First suppose $C$ has definite parity. For small $t\ge0$, set $K=(1-tC^\dagger C)^{1/2}$ and apply the unital completely positive map
$$
 \Phi_t(O)=KOK+t C^\dagger O C .
$$
It preserves parity and fixes every even observable disjoint from $\operatorname{supp} C$. Repeat the map at translates by $M\mathbb Z^2$, with $M$ so large that supports are disjoint and no $g_x$ meets two copies. The translated maps commute. Indeed their Kraus operators have definite parity and exchanging two disjoint ones introduces the same sign on each side of $O$. On each local even observable only finitely many copies matter, since all disjoint ones can be applied first. This defines a unital positive map on the even algebra by extension from local observables. Compose $\omega$ with it, extend to the full algebra by parity averaging, and average the resulting periodic state over the $M^2$ shifts of a period cell.

The mean of $g_0$ changes by exactly
$$
 M^{-2}\sum_{x: \operatorname{supp}g_x\cap\operatorname{supp} C\ne\varnothing}
 \omega(\Phi_t(g_x)-g_x).
$$
Indeed each term meeting the array meets only one copy, and summing the shifts enumerates all terms meeting the original support once. The displayed change is nonnegative by minimality. With $G_C$ the finite sum of the indicated $g_x$, the right derivative at zero gives
$$
 \omega\!\left(C^\dagger G_C C-\tfrac12\{C^\dagger C,G_C\}\right)\ge0.
$$
The same array construction with a local even unitary $\exp(itJ)$, $J=J^\dagger$, allows either sign of $t$. Its derivative gives $\omega([G,J])=0$. Apply this to $J=C^\dagger C$ to obtain (II). For mixed parity the cross terms have zero expectation in the even state. This proves (II) on the whole local algebra, including odd test operators. The chemical potential accounts only for the conserved charge and introduces no pair source.

## 3. Macroscopic observables and conditioning

Take the GNS representation $(\pi,\mathcal H,\Omega)$ of an even translation-invariant state $\omega$ and let $U_x$ implement translations, fixing $\Omega$. Write $\Pi$ for the orthogonal projection onto the joint translation-invariant subspace. The averages of $U_x$ over $\Lambda_\ell$ converge strongly to $\Pi$. On vectors $(1-U_{e_i})v$ the averages telescope to a boundary error. These spans are dense in the orthogonal complement of the invariant subspace, by taking orthogonal complements, and the averages are contractions.

Consequently $\pi(B_\ell)\Omega$ converges to $\Pi\pi(\Delta_0)\Omega$. For each fixed local $C$, $\|[B_\ell,C]\|\to0$ by evenness and finite support of $\Delta_x$. Moving $B_\ell$ past $C$ proves convergence on the dense set $\pi(C)\Omega$ and uniform boundedness gives strong convergence everywhere. Apply the same argument to $B_\ell^\dagger,D_\ell$. The limits $Z,Z^\dagger,D$ belong to $\pi(\mathrm{CAR})''$ and commute with all local operators, hence are central. They are fixed by translations and parity. In particular $Z$ is normal and commutes with $D$. Strong convergence of products on bounded sets and polynomial approximation of the square root give
$$
 \omega(\Delta_0)=\langle Z\rangle,\quad
 \omega(n_0)=\langle D\rangle,\quad
 A_\infty=\langle |Z|\rangle,\quad
 P_\infty=\langle |Z|^2\rangle,\quad
 \lim_\ell\omega((D_\ell-r)^2)=\langle(D-r)^2\rangle ,
$$
where brackets denote the vector state of $\Omega$. Since $\|Z\|\le1$,
$$
 |\omega(\Delta_0)|\le A_\infty,\qquad A_\infty^2\le P_\infty\le A_\infty . \tag{III}
$$

For $\omega\in\mathcal G_r$ let $\nu$ be the joint spectral probability law of $(D,Z)$ in $\Omega$. For any Borel set $S$ of positive mass let $J_S$ be its joint spectral projection. The state
$$
 \omega_S(C)=\langle J_S\pi(C)\rangle/\nu(S)
$$
is positive by centrality, even and translation invariant. Its density and pair mean are the conditional averages of $D$ and $Z$ on $S$, by translation invariance and the strong limits. Since $\omega$ splits over $S$ and its complement and minimizes the mean of $g_0$, each positive-weight piece minimizes the same mean. Thus
$$
 u_S=\omega_S(n_0)\in C_\mu,\qquad \omega_S\in\mathcal G_{u_S},\qquad
 C_\mu=\{u:e(u)=e(r)+\mu(u-r)\}. \tag{IV}
$$
The contact set $C_\mu$ is a compact interval, possibly a singleton. The set of all states attaining the minimum of the mean of $g_0$ among even translation-invariant states is compact, as are its images under local expectations. In particular every point $(u,z)$ in the support of $\nu$ satisfies
$$
 u\in C_\mu,\qquad |z|\le m(u). \tag{V}
$$
To see this, use balls of decreasing radius about the point in (IV) and take a convergent subsequence of the states. Their densities and pair means tend to $u,z$. This argument requires no decomposition into pure phases.

## 4. Optimal modulus and the exact second moment

For a finite partition of the unit disk into Borel cells of diameter at most $\delta$, condition on each positive-weight cell of $Z$. Rotate that state's gauge so its pair mean is real nonnegative, and mix back with the original weights. The mixture still lies in $\mathcal G_r$ since gauge rotations preserve energy and density. Its pair mean is at least $\int |z|\,d\nu-\delta$, by the triangle inequality inside each cell. Therefore $A_\infty\le m$. Starting with a state with $|\omega(\Delta_0)|=m$ gives the opposite bound by (III). Together these prove (I) except for attainment of the second maximum, shown below. Averaging a maximizing state over spin and gauge rotations preserves both moments since every finite $|B_\ell|$ and $B_\ell^\dagger B_\ell$ is invariant.

If the density concentrates, $\nu$ is supported at $u=r$, so (V) gives $P_\infty\le m^2$. If $C_\mu=\{r\}$, (V) ensures concentration for all these states. This proves the claims for concentrated states, including equality when $A_\infty=m$.

For general $C_\mu$ the precise formula is
$$
 \max_{\omega\in\mathcal G_r}P_\infty(\omega)
 =
 \max_{\substack{u,v\in C_\mu,\ 0\le t\le1\\tu+(1-t)v=r}}
 \big[t\,m(u)^2+(1-t)\,m(v)^2\big]. \tag{VI}
$$
This is the upper concave envelope of $m(u)^2$ on $C_\mu$ evaluated at $r$. Here is a finite-dimensional proof. The image
$$
 S_\mu=\{(\rho(n_0),|\rho(\Delta_0)|^2):\rho\in\mathcal G_u,\ u\in C_\mu\}
$$
is compact by the minimum property for $g_0$. The proof of (V) puts $(u,|z|^2)$ itself in $S_\mu$ for every support point. Its barycenter $(r,P_\infty)$ lies in the compact convex hull of $S_\mu$. The top point at abscissa $r$ in this hull is a convex combination of at most two points of $S_\mu$. Indeed any finite combination reduces to at most three by eliminating an affine dependence, which also proves compactness of the hull. A boundary point cannot be interior to a nondegenerate triangle, so at most two points suffice there. For each chosen abscissa one may use its greatest ordinate $m(u)^2$, since this cannot decrease the ordinate of the combination. This proves the upper bound in (VI) and attainment on the right. Conversely take states attaining $m(u),m(v)$ and mix them with the displayed weights. By the supporting-line equality in (IV) the result belongs to $\mathcal G_r$. The moment $P_\infty$ is affine in finite mixtures and each component contributes at least its squared pair mean by (III). This proves (VI) and attainment on the left.

## 5. Distant pairs and the order of limits

For finite displacement sets $S_\ell\subset\mathbb Z^2$ with $|S_\ell|\to\infty$ and $|(S_\ell+e_i)\mathbin{\triangle}S_\ell|/|S_\ell|\to0$ for $i=1,2$,
$$
 \lim_{\ell\to\infty}|S_\ell|^{-1}\sum_{x\in S_\ell}
 \omega(\Delta_0^\dagger\Delta_x)
 =\langle\pi(\Delta_0)\Omega,\Pi\pi(\Delta_0)\Omega\rangle=P_\infty .
$$
The same translation averaging proof applies to these sets, including large annuli. The normal contractions in [the distant-pair convention](DISTANCE.md) change the average by $o(1)$. Each row of the one-body matrix has squared sum at most one by $0\le\gamma\le I$ from CAR. For fixed spin indices and offsets the sum over $x$ of the absolute product of two such entries is bounded by one by Cauchy–Schwarz. There are only finitely many terms. In a gauge-invariant maximizing state anomalous one-point terms vanish as well.

Finally suppose translation-averaged, exact-count ground states on tori converge locally along a subsequence to $\omega$. Their energy densities converge to $e$ by [the canonical energy comparison](README.md), so $\omega\in\mathcal G_r$. For any fixed $\ell$ the torus uniform pair is the average of translates of the $\ell$-box pair once the torus is large enough. The squared norm of an average of vectors is at most the average of their squared norms. Taking the volume limit first gives
$$
 \limsup_L P_L(0)\le \omega(B_\ell^\dagger B_\ell),\qquad
 \limsup_L P_L(0)\le P_\infty(\omega)
$$
on that subsequence. This implication supplies no reverse bound. Neither the maximizer in (I) nor that in (VI) has been shown to arise from exact periodic finite-volume ground states. The annular identity in this section concerns a single infinite-volume state and does not exchange the two limits in the H14 diagonal observable.

## 6. A quantitative charge test at zero pairing field

If $m>0$, there is just one supporting slope $\mu=e'(r)$, and
$$
 0\le e(r+\delta)-e(r)-\mu\delta
 \le 12\,\delta^2/m^2
 \qquad (|\delta|\le m^2). \tag{VII}
$$
The test uses only the density dependence of the original Hubbard energy. For instance, an upward corner at $r$ forces $m=0$. More generally if
$$
 s_\delta=e(r+\delta)+e(r-\delta)-2e(r)>0,\qquad
 0<\delta\le\min(r,2-r),
$$
then
$$
 m^2\le\max\{\delta,24\delta^2/s_\delta\}. \tag{VIII}
$$
Indeed if $m^2\ge\delta$, add the bounds (VII) and otherwise use the first entry of the maximum. These statements do not assert that the H14 density has a corner.

Choose $\omega\in\mathcal G_r$ with $\omega(\Delta_0)=m>0$. Applying the stationarity in Section 2 to the real and imaginary parts of $\Delta_0$ at two different supporting slopes would give $\omega([N,\Delta_0])=0$, contradicting $[N,\Delta_0]=-2\Delta_0$. This proves uniqueness of $\mu$. Also $e(0)=0$, $e(2)=4$ since these densities force empty or full occupation. Each spin hopping term on $i,j$ is bounded below by $-n_{i\sigma}-n_{j\sigma}$ by positivity of $(c_{i\sigma}-c_{j\sigma})^\dagger(c_{i\sigma}-c_{j\sigma})$. Thus $e(r)\ge-4r$. Evaluating the supporting line at the endpoints gives
$$
 -4\le\mu\le (4+4r)/(2-r)=44/7,\qquad |2-\mu|\le6 .
$$

The singlet $\Delta_0$ is the signed average of four normalized bond operators $D_{ij}$ as in [the local calculation](LOCALIZATION.md). Choose a bond with $|\omega(D_{ij})|=a\ge m$ and rotate the state by a global gauge so that $\omega(D_{ij})=a$. Tile the lattice by disjoint parallel dimers in this direction. On each dimer write $D_b=D_{ij}$, $N_b=n_i+n_j$ and $X_b=D_b-D_b^\dagger$. For each of its four annihilators $c$ the CAR give
$$
 \|D_b+D_b^\dagger\|,\ \|X_b\|\le\sqrt2,\qquad
 [X_b,N_b]=2(D_b+D_b^\dagger),\qquad
 [X_b,[X_b,N_b]]=4I-2N_b,\qquad
 [X_b,[X_b,c]]=-c/2.
$$
Indeed the singlet is the difference of two annihilating pairs on disjoint modes divided by $\sqrt2$. For each pair $p=c_i c_j$ the operators $p\pm p^\dagger$ have norm one, $[p,p^\dagger]=1-n_i-n_j$, and commuting $p-p^\dagger$ twice with an annihilator in the pair gives minus that annihilator. Operators of even parity from the other pair commute with it. In particular $m^2\le a^2\le1/2$.

Act on observables by conjugation with the commuting factors $\exp(tX_b)$, with the positive exponent on the left. Only dimers meeting a given local observable contribute. Apply the resulting automorphism to the argument of $\omega$, then average over the two shifts of the dimer tiling to obtain an even translation-invariant state $\omega_t$. Write $u(t)=\omega_t(n_0)$ and $f(t)=\omega_t(h_0-\mu n_0)$. Translation invariance of the input and averaging the two positions within a dimer give $u(t)$ as half the rotated mean of $N_b$. Hence
$$
 u(0)=r,\qquad u'(0)=2a,\qquad u''(t)=2(1-u(t)).
$$
As $0\le u(t)\le2$, we have $|u''(t)|\le2$. On $[-m,m]$ it follows that $u'(t)\ge2m-2|t|\ge0$ and
$$
 |u(t)-r|\ge 2m|t|-t^2\ge m|t|.
$$
Every $|\delta|\le m^2$ therefore occurs as $u(t)-r$ with $|t|\le|\delta|/m$. Between zero and this $t$ we have the stronger bound $|u''|\le2(|1-r|+m^2)\le4/3$ by monotonicity.

For the energy estimate, each rotated annihilator is a linear combination with coefficients $\cos(t/\sqrt2)$ and $\sin(t/\sqrt2)$ by the last double commutator. The same holds for creators. Thus every rotated spin-summed hopping bond $T(t)$ is a sum of a constant and harmonics of frequency $\sqrt2$, even when its endpoints belong to different dimers. Consequently
$$
 T''(t)=T(t+\pi/\sqrt2)-T(t),\qquad \|T''(t)\|\le4
$$
by the hopping norm two. There are two bonds per site. Write the onsite grand energy as
$$
 4(n_\uparrow-1/2)(n_\downarrow-1/2)+(2-\mu)n-1.
$$
The first operator has norm one and meets one dimer, so its rotated second derivative has norm at most $4\|X_b\|^2\le8$. Combining terms, along the segment from zero to the chosen $t$,
$$
 |f''|\le 2\cdot4+8+6\cdot(4/3)=24.
$$
Because $f(0)=e(r)-\mu r$ is a global minimum, $f'(0)=0$. The variational principle at density $r+\delta$ yields (VII) by $f(t)-f(0)\le12t^2$. Only trial states undergo dimer rotations. No term is added to the Hubbard Hamiltonian to select its ground states.

The [integer check](verify_contact.py) verifies the two-site identities and norms and the rational arithmetic in (VII) and (VIII). The variational, limiting and differentiability arguments are analytic.
