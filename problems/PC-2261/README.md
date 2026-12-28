# PC-2261 · Matched quenches with either sign of an extensive entropy difference

For one fixed pair of rings and $0<w_s,w_c<1$, the two mean interval entropies in nats satisfy

$$
\overline S_b=\frac{N\log 2}{8}\, w_b\, F(2f)+o(N),\qquad b=s,c,\qquad
F(r)=\int_{-1}^1 p_r(x)(1-p_r(x))\,\frac{dx}{2},
$$

$$
p_r(x)=\pi^{-1}\arccos\!\left(\operatorname{clip}
  \left(\frac{1-2r}{\sqrt{1-x^2}},-1,1\right)\right).
$$

Here $s$ denotes singlet, $c$ commuting, $f=\lim N_A/N\in(0,1/2)$. The endpoint values of the integrand are immaterial. Thus $(w_s,w_c)=(3/4,1/4)$ gives a positive linear difference, reversing them gives its negative, and at $f=1/4$ the two differences are $\pm N\log(2)/64+o(N)$. The energy distributions match for **every** pair of weights. The Haar difference is positive of order $1/N$ [Majidy et al., Eqs. (9)–(11)](https://arxiv.org/pdf/2209.14303) with leading term $f^2/[(1-f)N]$. It misses the entire linear coefficient, and can miss the sign. Both individual entropies also fall extensively below Haar since $F(2f)\le 2f$.

This is a partial answer to [PC-2261](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2261) with a specific nonintegrability diagnostic. We exclude a tower of exact conserved sums of bounded-range densities on the full chain. The commuting chain's one-cell symmetry algebra is Abelian. There are extra symmetries and a deliberately embedded, solvable subspace. No assertion of chaos, thermalization in that subspace or a causal effect of the designated charges is intended. The states bias which half is active. Translating the interval by half a ring can change the answer. In contrast with [#7145](https://github.com/OpenRSI-Foundation/physics-commons/issues/7145), the effect persists at whole-cell cuts and under any bounded displacement, and both entropy densities are positive. That submission's exchange obstruction enters the proof below.

## Two physical Hamiltonians

Use $M=N/4$ cells of dimension 256, indexed cyclically. In a singlet cell fix first-qubit singlets on $(1,2)$ and $(3,4)$ and take the first ten lexicographic second-qubit strings. In a commuting cell take the first ten lexicographic permutations of the four Bell labels (ordered $\Phi^+,\Phi^-,\Psi^+,\Psi^-$). All ten vectors are neutral for the respective three cell charges. On vectors 1 and 2 put Pauli matrices $X,Y,Z$, extended by zero elsewhere. Define $D_X,D_Y,D_Z$ as differences of rank-one projectors on pairs $(3,4),(5,6),(7,8)$, respectively. Reserve 9 and 10 as a second, auxiliary two-dimensional space.

Write $P$ for full cell swap. Take $g_i$ alternating $+1,-1$ for even $M$. For odd $M$ use alternating pairs followed by $(1,-1/2,-1/2)$. Let $L=\lfloor M/2\rfloor$. Within each of the two paths $1,\ldots,L$ and $L+1,\ldots,2L$ the bond from position $j$ to $j+1$ has $J_i=\sqrt{j(L-j)}/(2L)$. Elsewhere $J_i=0$. In particular the full physical couplings below stay nonzero there. Put

$$
H=\sum_i (B_i+g_i h_i),\qquad
B_i=g_i\left[P-\frac12\sum_{u=X,Y,Z}u\otimes u
 +\frac12\sum_{u=X,Y,Z}(u\otimes D_u+D_u\otimes u)\right]
 +\frac{J_i}2(X\otimes X+Y\otimes Y).
$$

The cell field $h$ in the commuting model is diagonal in the Bell-string basis, zero on 1 and 2, with the other 254 entries $1/254,\ldots,1$ in lexicographic order after these two are removed. In the singlet model choose $h=I-\Pi_{12}$, subtracting the projector onto the span of 1 and 2. Thus both fields have norm one. The bond operators in the two systems are unitarily equivalent cell by cell, with support at most eight physical sites, and the projected dynamics agree exactly. The full spectra need not agree. All terms commute with the three specified total charges. The construction specifies size-dependent bounded couplings.

Both sector trace means of $H$ vanish. All terms proportional to $g_i$ cancel by cell permutation symmetry and zero sum. A single logical $X$ or $Y$ has zero trace on a neutral cell and is supported there, hence the remaining exchange terms have zero sector trace as well. On the tensor power of the logical two-state space, the swap identity reduces each $B_i$ to $g_i I/2+J_i(X X+Y Y)/2$, the fields vanish and the scalar sums to zero. This space is invariant. There are two independent open hopping paths and for odd $M$ one inert logical cell.

## Initial states and energy

On a path let $v$ be the vacuum (all vector 1) and $a$ the alternating occupation string with vector 2 on odd positions. Use

$$
|\psi_b\rangle=\sqrt{w_b}|a,v\rangle+\sqrt{1-w_b}|v,a\rangle
$$

and append the vacuum on an unused cell. Initial entropies are bounded for all cuts. The branches have different conserved path occupations in the embedded dynamics, so there is no spectral interference. They are related by path interchange. Thus even the full spectral measures of the initial states match. The mean is zero and variance is

$$
\sum_{j=1}^{L-1} \frac{j(L-j)}{4L^2}=\frac{L^2-1}{24L}.
$$

Indeed each allowed hop produces a different product string. This gives a sharply central energy density at positive extensive variance. Zero is also in the interior on the extensive scale, as the embedded hopping spectrum contains energies of both signs proportional to $L$.

Take the interval from cell 1 through $m=\lfloor N_A/4\rfloor$ whole cells. The rest of a partially included cell changes entropy by at most $3\log 4$ by subadditivity and Araki–Lieb. Tracing out path two kills the cross terms at every time. Entropy concavity and the entropy bound for a binary mixture sandwich the entropy between $w_b S_m(t)$ and $w_b S_m(t)+\log 2$, where $S_m$ refers to the first path evolved from $a$. Time averages exist at fixed size by the periodic spin evolution below.

## Exact leading coefficient

Under the ordered occupation basis the first path is free hopping. The fermionic lowering operators acquire the usual string of preceding occupation parities, which cancels between nearest neighbors. A prefix has the same reduced spectrum in the occupation and spin representations. The state remains a Slater determinant. Its prefix entropy is $\operatorname{Tr} h_2(C_m)$ for the compressed one-particle projector $C_m$, where $h_2$ is the binary entropy in nats. One way to see this is to diagonalize the prefix Gram matrix of the occupied orbitals. Their restrictions to either side are separately orthogonal, yielding independent binary Schmidt factors.

In the spin-$s'=(L-1)/2$ representation ordered by decreasing $S_z$, the hopping matrix is $S_x/L$. Write $P_m$ for the first $m$ levels, $D=\operatorname{diag}(1,-1,1,\ldots)$ and $U=\exp(-2itS_x/L)$. The alternating projector is $(1+D)/2$ and $D S_x D=-S_x$, so on the prefix

$$
2C_m-I=P_m U D P_m,\qquad
(2C_m-I)^2=P_m Q P_m,\qquad Q=U P_m U^\dagger .
$$

Consequently $S_m(t)=\operatorname{Tr}_{P_m}G(P_m Q P_m)$ with $G(y)=h_2((1+\sqrt y)/2)$. This is periodic in $\theta=2t/L$ modulo $2\pi$, even for half-integral spin. We take the full-period mean before taking the size limit.

Here is the semiclassical step in detail. The normalized trace of any fixed polynomial in $\mathbf S/s'$ tends to its classical uniform sphere average. The normalized components are contractions and their commutators vanish in norm. Every subsequential moment limit is rotation invariant, commutative and supported algebraically on $\mathbf n^2=1$ by the Casimir identity. Rotation averaging a polynomial on that sphere yields its constant sphere average, proving uniqueness. The spectral measures of each component are equally spaced and tend to the uniform law on $[-1,1]$. Thus for $m/L\to r=2f$, the projection $P_m$ can be approximated in normalized Hilbert–Schmidt norm by polynomials of $S_z/s'$ bounded by one, by smoothing the step at $1-2r$ and using uniform polynomial approximation. The moving threshold contributes vanishing mass. The same applies to $Q$ by rotation. Cauchy–Schwarz and telescoping give convergence for any fixed product of these projections.

In the limit let $A=\{n_z\ge 1-2r\}$, with normalized sphere measure $\mu$, and let $R_\theta$ rotate around $x$. Every positive integer moment of $P_m Q P_m$ divided by $L$ tends to $\mu(A\cap R_\theta A)$, while the zeroth moment on the prefix tends to $r$. Continuity of $G$ gives

$$
\lim S_m(L\theta/2)/L=\log(2)\,[r-\mu(A\cap R_\theta A)].
$$

Bounded convergence allows angular averaging. Conditional on $n_x=x$, the azimuth is uniform and the cap fraction is $p_r(x)$. A uniform additional rotation makes the two azimuths independent, so the averaged intersection is the mean of $p_r(x)^2$. This proves the coefficient since $L/N\to1/8$. The integrand is strictly positive on an interval about zero for every $0<r<1$.

## Exclusion of a bounded-range hierarchy

We give the details because the logical paths alone are integrable. Work in the full operator algebra, allow arbitrary position dependence, and take $M>2k+2$ for maximum density length $k$. Assign tensor strings to their shortest interval using traceless endpoints. A bond with its scalar removed is an invertible tensor on the traceless matrices under trace pairing. Indeed for $B_i/g_i$ this map is the identity outside three orthogonal planes $(u,D_u)$, and on those planes has matrix

$$
\begin{pmatrix}c&1\\1&1\end{pmatrix},\qquad
c=J_i/g_i\ \text{for }X,Y,\qquad c=0\ \text{for }Z .
$$

Here $|c|\le1/2$. Both endpoint splits $L_i X=[B_i,I\otimes X]$, $R_i X=[X\otimes I,B_i]$ are therefore injective on traceless letters. Commutation with all traceless matrices forces a scalar.

For a conserved sum the top strings $q_i$ on $[i,i+k-1]$, $k\ge2$, obey

$$
L_i q_{i+1}=R_{i+k-1}q_i
$$

by comparing length $k+1$. For $k\ge3$ injectivity on the right forces the first two letters of $q_i$ into the image of $L_i$. Write $q_i=L_i q'_{i+1}$. Splitting opposite ends of $q'_{i+1}$ commutes, and cancelling $L_i$ yields the same recurrence one length shorter. At length two contract with arbitrary traceless exterior letters. Invertibility of the two bond maps gives

$$
[u,Bv]=[Au,v]\quad\text{for all traceless }u,v,
$$

where $A,B$ are the contracted density maps composed with inverse bond maps on the corresponding ends. Then $[u,(A+B)u]=0$. Such a commuting map is scalar on $\mathfrak{sl}_{256}$. For regular diagonal $u$ its image is diagonal, and polarization with a matrix unit $E_{ab}$ forces its image to be $c_{ab} E_{ab}$ plus diagonal, with $c_{ab}$ the multiplier on the corresponding diagonal difference. Adding differences forces all multipliers equal. After subtracting this scalar map, polarization of distinct off-diagonal matrix units forces every diagonal remainder to be scalar, hence zero. For $T=A-B$, swapping $u,v$ in the original relation yields $[Tu,v]=[Tv,u]$. The tensor $\operatorname{tr}(Tu[v,w])$ is symmetric in the first two slots and alternating in the last two, hence vanishes by the braid relation. Thus $T=0$. The two neighboring densities are the same scalar times their respective bonds, modulo scalar bond terms. Lifting back, the only possible top terms are a common multiple of nested commutators of the $k-1$ consecutive bonds.

Compress the whole conserved sum to the tensor power of the auxiliary pair 9,10. This is a reducing subspace for each bond and field. There the bonds are precisely $g_i P_i$ and the fields act onsite. Nested commutators compress to the corresponding exchange commutators, with nonzero fully traceless length-$k$ part by endpoint injectivity. Shorter strings cannot cancel those parts.

For clarity the exchange obstruction used from [#7145, local-integrals proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7ae45f60a673d5ff7a1d2056ddeac4744fad7765/problems/PC-002261-result/proof.md) works also for the present varying fields. At $k\ge3$ its test projects the length-$k$ commutator onto strings missing precisely one interior letter. Onsite fields on the top term leave all letters traceless or give zero. Fields on shorter terms never reach length $k$. Hence the projected equations are unchanged. Explicitly, after division by the bond product, with top coefficient $b$ and hole at $m=i+j$, these equations read

$$
b(a_jg_m-a_{j-1}g_{m-1})+X_{i+1,j-1}-X_{i,j}=0,\quad 1\le j\le k-2,
$$

where $a_0=a_{k-2}=2$ and interior $a$'s are one. The $X$ are the shorter single-hole density coefficients along the shorter nested commutator, zero at hole positions 0 and $k-2$. The coefficients follow by partial trace on the hole. The two end double commutators give the factor two by $[P,[P,Q]]=2(Q-PQP)$, while tracing either middle leg of $[P_{23},[[P_{12},P_{23}],P_{34}]]$ gives the shorter commutator with opposite signs. Exterior brackets avoid those legs. Endpoint splits read off the shorter coefficients since the adjoint times the split is scalar on traceless qubit operators. Summing at fixed $m$ telescopes to $b(g_m-g_{m-1})\sum_{j=1}^{k-2}a_j=0$. Thus $b=0$, ruling out every $k\ge3$.

At length two subtract the multiple of $H$. At length one, the bond equation determines the next traceless generator uniquely from the previous one by injectivity, bounding the dimension independently of size. In the commuting model each generator must also commute with $h$, since bond commutators here have two traceless legs. Hence it is diagonal off the logical doublet and block diagonal with respect to it. Matrix elements interchanging a logical and a complementary state in the bond equation come only from the swap. They force the two adjacent generators to differ by a scalar (the logical block difference must equal every complementary diagonal difference times the identity). After removing scalars the generator is uniform. The terms with a single $D_u$ then require its logical block to commute with every Pauli matrix. Thus the remaining one-cell generators all commute with one another.

## Context and checks

[Shiraishi and Mori](https://arxiv.org/abs/1702.08227) give the general embedding precedent. [Rigorous Test for Quantum Integrability and Nonintegrability](https://arxiv.org/abs/2501.18400) concerns local conservation laws. The [charge review](https://arxiv.org/abs/2306.00054), [state randomization study](https://arxiv.org/abs/2604.05043) and [typical entropy study](https://arxiv.org/abs/2604.26141) concern the broader comparison. The coefficient here uses a designed, inhomogeneous hopping path. It does not estimate a typical quench.

Run `python -B -I -X utf8 check.py`. The standard-library checks compare exact small many-body amplitudes against the rotation calculation and test the limiting angular integral by a separate method. This expert problem supplies no official checker.
