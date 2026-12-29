# Four independent external legs in the normal phase

Here B denotes the fixed [Xinyi Bai manuscript for #8618](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md).
This is an extension using cited estimates from B **Part I**.
An independent proof of all the RG inputs of B is outside this
note. The multi-leg argument and the extra scale summability in
[SIX.md](SIX.md) are needed in addition to the stated two-point
theorem. No conclusion of Part II of B is assumed.

Use the notation of [IRREDUCIBLE.md](IRREDUCIBLE.md).
Take $T\downarrow0$, $0<U$, $U L\le a_0$, $L=\log(1/T)$,
where $a_0>0$ may be decreased finitely many times. Work at
the thermodynamic chemical potential of B Theorem 1.1(5),
so $\mu=\mu_*+o(1)$ and the mean density is exactly $7/8$.
Let $h_*=h_\beta$, $N=2+|h_*|=O(L)$ and $d\lambda=T\sum_\omega dk$.
Only in references to B does its $L$ mean the side of the box.

## 1. Inputs and external legs

The following specifies the dependency on B in detail.

* B Proposition 4.6 and §§5,8 give the UV effective interaction,
  the absorbed quadratic kernels $n_j$, the propagators
  $g_j=f_j/D_j$ for $1\ge j\ge h_*$ and the convex sectors used
  in SIX. Use B's sign for $g_j$, opposite to that of the free
  propagator in AMPUTATION. This leaves a product of two or four
  propagators unchanged. Spatial Fourier sign can be reversed by
  inversion. For $j\le0$, with $t_j=\gamma^j$,
  $|g_j|\le C/t_j$, the support has $|\omega|\le Ct_j$ and
  spatial width $Ct_j$ about the running oval $\Sigma_{j+1}$.
  The number of allowed frequencies times $T$ is $O(t_j)$ by
  B (5.1). Also $|g_1|\le C/(1+|\omega|)$ and $g_1$ vanishes
  in a fixed neighborhood of the eventual free surface at zero
  frequency. A given nonzero frequency-momentum label appears
  in at most two adjacent shells. The scale tadpole satisfies
  $|\int g_j\,d\lambda|\le C t_j^2$ for $j\le0$ by the
  $c^{\rm tad}_{j-1}$ estimate in B (5.3), §8. The UV tadpole
  uses the one-sided prescription in B §4 and is bounded.
* Use B Lemmas 6.1–6.5, 7.1–7.4 and Theorem 7.5 for the geometry,
  BBF tree estimates and convergent shell integration, with the
  modifications in SIX. B Proposition 9.3(1) is used for the
  **unmarked** finite-volume residual two-point endpoints with
  the infinite-volume dispersion frozen. B §§10.1–10.3 give the
  exact two-point comparisons used below.

Write $s(Q)=\min\{j:f_j(Q)>0\}$. We describe how to compute the
coefficient of the four linear Grassmann sources for the legs
$K,-K,K',-K'$ with signs and spins ordered as in AMPUTATION (1).
In particular the two members of a pair have **different spins**.
Use independent generators also when momenta coincide. In the
logarithm of the generating function the coefficient is the
connected function. Indeed expanding to degree four subtracts
the products of quadratic coefficients, with fermionic ordering,
and spin balance permits only the up-up and down-down contraction.
Divide by $\beta V$ after extracting the four integrated legs.
For example order the linear factors as
$(\eta_1\psi^-_{\uparrow,K})(\eta_2\psi^-_{\downarrow,-K})
(\psi^+_{\downarrow,-K'}\eta_3)(\psi^+_{\uparrow,K'}\eta_4)$.
Moving the sources to the front uses $1+3+4=8$ swaps. The
density-density monomial shifts into the order $1,4,2,3$,
also even. The connected source term thus has the sign of $C_U$
and the interaction appears with a minus in the exponential.
The source identity used here follows by the same Wick expansion
as B §4.4, now retaining four labels. At each Dyson order pairing
a source with an interaction gives a propagator times a plane wave,
and pairing two sources gives the free quadratic exponential.
Completing the Gaussian shift is exactly this partition of pairings.
The UV convergence bound of Proposition 4.6 continues to apply
because selecting up to four prescribed outgoing fields on a graph
costs at most a fourth-degree polynomial in its degree. Equivalently
one substitutes a sum of at most four Grassmann plane waves in its
convergent position kernels, with no new internal contractions.

At a scale $j$ use the interaction of degree at least four, with the
pure quadratic part absorbed before integrating the shell. Keep
four-leg and higher coefficients with any of the external labels
held at specified momenta, never contracting a reserved slot.
There is a useful all-momenta version of these coefficients.
Allow up to four arbitrary reserved slots from the start, and in
this auxiliary recursion remove **all** new quadratic terms, also
those with reserved slots. Use the same $g_j$ as in the pure flow.
Contractions defining degree at least four are just those in B §7,
with external singleton labels. When an external momentum is in
the active domain of an ordinary slot, reserving that slot or
evaluating the ordinary kernel there gives the same coefficient
with that external leg specified. This is an identity of polarized
kernels, with the usual sum over placements of identical fields.
It follows by induction on higher shells from the contraction
formula B (7.2). Inherited terms are simply restricted, and a
reserved slot selects a surviving external field of a contraction.
Replacing an active slot by its value commutes with each internal
momentum integral. The same statement applies to pinning additional
slots of a partly reserved kernel. The active domains nest by B
Lemma 5.1. For off-domain momenta no matching to ordinary slots
is required. Keep the coordinates of reserved slots when bounding
the kernels, using only the singleton filter in the sector count.
Momentum conservation holds at each contraction. This prescription
allows the endpoint kernels before their final evaluation to retain
the required position-space norms.

One can see the slot rule explicitly at finite volume. Enlarge
the active variables by the finitely many prescribed external
labels, taking the covariance to be zero off its support.
For formal surviving fields $X$ use the higher degree coefficients
of $-\log\mathbb E_{g_j}\exp[-F_j(X+Y)]$ at the next step, with
$Y$ the shell field and $F_j$ the degree-four and higher interaction
plus any unabsorbed quadratic residual. In a coefficient, replace
selected components of $X$ by independent Grassmann variables and
take their multilinear part. This selects precisely the reserved
external slots. The algebra with four independent sources terminates
at degree $2|\mathcal I_{\le j}|+4$ in the active variables and
sources, so the finite cutoff in B Theorem 7.5(3) is now
$l\le|\mathcal I_{\le j}|+2$. This degree count concerns the
surviving variables, not an order truncation of the cumulant series.

For clarity, here is why this auxiliary recursion computes the
physical source coefficient with the leg factors given below.
The argument is diagonal in **each** external label. Until its
first nonzero shell in descending order the corresponding linear
source passes unchanged. If $s=s(Q)\le0$, the preceding shell has
fraction $b=1-f_s(Q)$, possibly zero. Its shift is $b/d_1$ where
$d_1=D_{s+1}(Q)$. At the absorption of $n_s$ the remaining
linear source has multiplier $1-b n_s(Q)/d_1$. With
$d_0=D_s(Q)=d_1+(1-b)n_s(Q)$ the total substitution into all
higher degree terms at scale $s$ is
$$
        b/d_1 + (1-b)(1-b n_s(Q)/d_1)/d_0=1/d_0 .
$$
For $s=1$ it is $1/D_1(Q)$. When the preceding shell is the UV
shell the same substitution follows from the UV shift. These are
B §10.1's two adjacent shifts. Diagonal absorption gives no
interactions among source labels except pure quadratic terms, which
factor out of the logarithmic coefficient of degree four. Below
$s$ there is no ordinary field left at $Q$. A generated two-point
term with one already frozen source and one ordinary field vanishes
by momentum and spin conservation. A mixed quadratic term at the
intermediate shift, before freezing, is precisely the term retained
in $1-b n_s/d_1$ above. This proves the prescription by descending
induction, even if several legs freeze at the same scale. In
particular no shift of a lower-shell propagator by a P-dependent
or source-dependent dispersion has been made.

Denote the terminal quartic coefficient evaluated for the indicated
opposite spins by $V_{\rm end}(K,K')$, using the ordering in which
the bare coefficient is $+U$ (action in the negative exponential).
Thus $-C_U$ in AMPUTATION is this coefficient times the four
substitutions. Writing $S=-G_U$ in B's convention gives
$$
 \Gamma(K,K')=V_{\rm end}(K,K')
           \prod_{Q=K,-K,K',-K'}[D_{s(Q)}(Q)S(Q)]^{-1}.      \tag{1}
$$
The ordered product includes multiplicities. The sign follows
also by inserting just the bare quartic monomial with its four
source shifts. By B (10.1)–(10.3) each inverse ratio is
$1+O(U w(Q))$, where
$$
 w(Q)=1\quad(s=1),\qquad
 w(Q)=(1+|s|)\gamma^s\quad(s\le0).
$$
In fact $|D_s|\ge c\gamma^s$ on the latter shell and
$|n_s|+|n_{\rm tail}|\le C U(1+|s|)\gamma^{2s}$ there.
The ratio is uniformly bounded, and $w(Q)\to0$ whenever
the label approaches the free surface with frequency tending
to zero as $U,T\to0$. For each fixed shell the cutoffs converge
to the corresponding free ones, so $s\to-\infty$ in this case.

## 2. Convergence and order three and above

Write $V_j$ for the running quartic coefficient before shell $j$
in this recursion. Use ordered coefficients, or equivalently sum
over the finitely many antisymmetrized placements when evaluating
the spin amplitude. In the latter convention denote its restriction
to total incoming and outgoing pair momentum-frequency zero by
$V_j(K,K')$. Inherited kernels with a prescribed subset of reserved
slots are copied with norm at most one times their former norm.
No new multiplicity factor occurs on that step.

For a fixed large $A$ the UV bounds in B Proposition 4.6 give
quartic norm $\le AU/2$ and higher norms as in SIX. Assuming
quartic norm $\le AU$ through scale $j$, (1) of SIX gives an
increment bounded by $C_A U^2$ and a sum of orders $m\ge3$
bounded by $C_A U^3$, since $CAUN\le1/2$. Summing the increments
closes the bootstrap when $UN$ is sufficiently small. In particular,
for **all** configurations the deviation from the bare spin tensor
is bounded by $C N U^2$. The sum over shells of the terms of
orders at least three is bounded by $C N U^3$. In order two the
degree-six UV endpoint can be replaced by its two-bare-vertex term
at cost $C U^3$ per shell by B Proposition 4.6(1) and the linear
bound on that endpoint in SIX. The same replacement of the UV
quartic correction costs $C U^3$ once. The two running quartic
endpoints occurring in the order-two contraction are kept as
running endpoints.

Here are details of the passage from finite tori. At fixed $T,U$
use B Proposition 9.3(1) with no quadratic source. Only the
infinite-volume quadratic kernel is absorbed. The remaining pure
quadratic endpoints obey (9.4), so for this fixed finite set of
shells their bound divided by $\gamma^j$ tends to zero. Treat them
as ordinary unabsorbed quadratic endpoints in the expansion,
including the substitution of the external leg factors above at
the freezing step. Pure source quadratics are again removed from
the quartic logarithmic coefficient. Before freezing the shift
acts on the residual interaction just as on a quartic, so no
finite-volume defect is absorbed in $d_0$.

More explicitly, in finite volume one can use just B Theorem
7.5(1),(3) with the elementary extension of SIX §1. Include those
residuals as order-one two-leg endpoints of norm at most $U\gamma^j$
for all sufficiently large boxes. In the finite-volume recursion
remove the new quadratic and reinsert the prescribed residual
$\nu_j^{(L_{\rm box})}$ once at each step, never both this
residual and a second calculation of the quadratic increment.
In particular a residual with a newly pinned leg at $j=s$ can
still contract its other leg at that shell. It is retained.
It is only at lower shells that the mixed term vanishes.
The quartic increment with
an actual contraction has total order at least two, and the
unimproved bound $(CAU)^m N^{m-2}$ suffices for this bootstrap.
It applies also to the auxiliary pinned coefficients with the pure
quadratic residual allowed in internal contractions. When a
residual slot is marked its full two-leg multiplier is needed
only at a freeze or on its active support. It may be extended
by zero off the active domain as a singleton coefficient, with
one remaining ordinary momentum then fixed by conservation.
For scalar Fourier evaluation one may instead use the sector
representative at that constrained momentum, a constant times
the point mass at zero in relative position. For ordinary slots
the residual representatives are the ones in B (9.4).
The cumulant identity follows as in B (7.11) by exponentiating
the convergent connected expansion with the four nilpotent
sources, or by its absolutely convergent coefficient identities.
No estimate on a partition function with nonzero ordinary
pairing source is needed.

For each fixed $T,U$ this also proves convergence to the continuum
recursion. The terms with at least one residual vanish by the
geometric majorant and the vanishing endpoint bound. At bounded
order the UV kernels converge by B §9.3 (the UV difference bounds
in the proof of Proposition 9.3(1), also after reserving slots,
or by periodization of
the absolutely integrable UV tree bounds at fixed $\beta$).
At every later contraction use B (7.2) at finite order, with
internal loop momenta integrated by Riemann sums and tree momenta
fixed by conservation. For this passage the finite-order sums can
be written without sector filters: summing the sector partitions
of unity recovers the full lines and the filters are identically
one where required by conservation. The unfiltered finite sums
have continuous momentum dependence since the UV kernels do and
the shell multipliers are continuous. Iterate this at the finitely
many shells, truncating each convergent expansion successively.
Uniform tails follow from the unrefined tree estimate with the
same endpoint majorant, including at intermediate higher degrees
for each fixed degree. This proves convergence for external grid
labels tending to the given labels. If the freezing scale changes
at a boundary, the two substitutions agree there by the shift
identity with vanishing fraction (or take the limit of (1) using
the adjacent cutoffs). In detail, a vanishing **last** fraction has
$D_s=D_{s+1}$ at the boundary. The all-momenta recursion apart from
vanishing residuals has no dependence on this scale choice.
This establishes the thermodynamic meaning of (1).
