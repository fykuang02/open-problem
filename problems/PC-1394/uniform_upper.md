# A polynomial upper scale uniform in the filling

This is an extension of (U1)–(U22). Fix the number of colors and use exchange-one time units, $|g|=1$. For every $\mathfrak a>4$ there are $C,\gamma>0$, depending only on $\mathfrak a$ and the number of colors, such that
$$
     \frac{\sqrt{M_2(t)}}{t}
     =\frac1{t\sqrt\chi}\left\|\int_0^t\alpha_u\mathcal J^s\,du\right\|
     \le C\min\{1,(p^{\mathfrak a}t)^{-\gamma}\},\qquad t>0.       \tag{V1}
$$
The same estimate applies to the running maximum of $\sqrt{M_2}$ divided by $t$. This quantifies an upper time scale for departure from the initial ballistic order of the width. It does not identify its optimal density dependence or a KPZ time scale.

We retain the notation of the upper bound, except for three changes. Normalize **currents as well as spectators** by the norm of the one-site label. Take
$$
       1<a,\quad 0<b<1,\quad
       \mathfrak a=(2+2a)/b,\qquad H_1=R^b,\quad H_0=R^{b/2}.
$$
Finally narrow the kernel only on a pair of odd factors. Throughout the proof $R\ge C_* p^{-\mathfrak a}$ with a sufficiently large fixed $C_*$. Therefore at every active spin replacement and every averaging scale $\ell\in[\lambda d,\varepsilon_0 d]$,
$$
    \ell\ge\lambda R^b,\qquad
    h=p^a\ell\gg H_0,\qquad p^{-1}\sqrt\ell\ll h .                   \tag{V2}
$$
Here $\lambda,\varepsilon_0$ and the number of scales will be fixed independently of the probabilities, before choosing $C_*$. The symbols $\gg,\ll$ in (V2) can require any fixed large separation factor by increasing $C_*$.

## 1. Uniform local bounds

Write $q_c=p_c$ for $c\ne+,-$. For all colors $u,v$, $\|X^{uv}\|_{2,\omega}\le\sqrt{p_v}$ and $\|j^{uv}\|_{2,\omega}\le 2\sqrt{p_v}$ by (U2) or directly by stationarity under the bond swap. Thus (U8) is uniform with the new normalization. The normalized odd replacement (U17) on any scale $D_0\gg1$ with actual gaps at least $D_0$ has bounds
$$
      C\sqrt{D_0}M/|z_v-z_u|,\qquad
      C M/(|z_v-z_u|\sqrt{D_0})                                     \tag{V3}
$$
for the primitive and the error, respectively, with $M=N_{\rho D_0}(f)$. Indeed each factor pair $X^{uc}X^{cv}$ or $j^{uc}X^{cv}$ or $X^{uc}j^{cv}$ on separate supports has norm at most $2\sqrt{p_c p_v}$. This compensates the division by $\sqrt{p_v}$. The same-bond terms have the same uniform bound after normalization, and the derivative of a normalized spectator gives a normalized current. The proof of (U18) only needs gaps at least $D_0$, even when $D_0<H_1$. For a usual active odd node use $D_0=d$ and $|z_v-z_u|\ge p$.

Split (U3) into its doublet term and the sum over extra colors. In (U10) retain $G$ for the doublet term and use
$$
             G_o(i,j,k)=G(i,j,k)\theta((j-i)/h)                    \tag{V4}
$$
for the extra colors. The entire primitive, including its original subtraction, is divided by $\sqrt\chi$. The subtraction is unchanged before this division since only the doublet terms have a one-site projection. On an adjacent pair $i,j$ the kernels agree, so $T_1$ of (U12) and the exact principal coefficient (U13) persist. In $T_2$ use $\Delta G$ for the doublet part of (U4) and $\Delta G_o$ for the extra-color part. In $T_3$ write $G_o$ with the narrowed pair $i,j$, so its extra cutoff is unchanged by the difference in the third coordinate. The same convention holds in (U16). No permutation symmetry of the kernel involving the third slot is needed here. One applies symmetry only to the original $G$ and keeps the indicated pair in the extra cutoff throughout.

With separated sites the coefficients after normalization have an absolute bound $C$ for the doublet terms and $C\sqrt{q_c/p}$ for each extra-color term. Indeed the original prefactor with normalization is of order $p^{-3/2}$. Three doublet factors give $O(p^{3/2})$, while two odd factors and one doublet factor give $O(p\sqrt{q_c})$. This applies also when a fresh factor is a current. Rotations in the doublet preserve these bounds since all doublet norms differ only by fixed ratios. In particular (U11) is bounded by
$$
       C\left(\ell+p^{-1/2}\sqrt{h\ell}
                           +p^{-3/2}\sqrt\ell\right)M\le C'\ell M .
$$
The last term is a crude bound on repeated sites using bounded local operator norms before division, after the one-site subtraction.

For clarity, all collision and old-spectator errors of Sections 2.1–2.2 of the upper bound, excluding the separated products, cost at most
$$
            C p^{-3/2} h^{-1/2} M
                   \le C' p^{-(1+a)/2} R^{-b/4} M .               \tag{V5}
$$
For $T_1$ and doublet contacts use $O(\ell)$ offsets with differences bounded by $CM/\ell$. For extra-color contacts in $T_2$ there are $O(h)$ offsets with differences bounded by $CM/h$, since $|x-y|\le2h+1$. In $T_3$ the differences are bounded by $CM/\ell$ even with the narrowed pair. Old-spectator derivatives on two-site projections cost $Cp^{-3/2}\sqrt\ell M/d$ as before. Each of these bounds uses only fixed local operator norms before the prefactor and (U7). In the last inequality of (V5) one uses $\ell^{1/4}\ge c p^{-(1+a)/2}\ge c p^{-1}$. The error in replacing the midpoint shifts in (U13) by the original position costs $CM/d$ after normalization.

## 2. The extra-color term of $T_2$ always ends in an odd current

This is the only separated product in which a derivative can fall on the narrow cutoff. For a fixed $c$ use
$$
       L_c=\sqrt\ell/(p+q_c),\qquad 1\ll L_c\ll h .
$$
Insert the smooth separation $\zeta_{L_c}$ in (U19) directly into the exact forward difference term of $T_2$. No Taylor expansion is needed for this term. On the discarded part there are two estimates.

* A difference on $G$ costs $CM/\ell$ and there are $O(L_c\ell)$ offset pairs.
* A difference on the extra cutoff costs $CM/h$, with $|x-y|$ between $h-1$ and $2h+1$. Thus if the minimum gap is at most $2L_c$, the third site must be close to $x$ or $y$. There are only $O(L_c h)$ offset pairs.

The total discarded norm is therefore bounded by
$$
    C\sqrt{q_c/p}\sqrt{L_c/h}\,M
       = C p^{-(1+a)/2}\sqrt{\frac{q_c}{p+q_c}}\,\ell^{-1/4} M.    \tag{V6}
$$
On the retained part the new weight in $N_{\rho L_c}$ costs at most
$$
                   C\sqrt{q_c/p}\sqrt{\ell/h}\,M .                \tag{V7}
$$
To see this, express the forward difference as an integral of a first derivative along a unit interval. For each shift the three-variable factors have $O(h\ell)$ offset pairs on any shifted lattice. Derivatives of order $r$ of these factors cost at most $C^{r+1}(r!)^2L_c^{-r}$ times $1/h$ if a cutoff was differentiated in the forward difference. If the difference differentiated $f$ through its mean, use the same bound without $1/h$ and (U7) at cost $C/d$. The fixed shift of the mean does not affect (U7). The sign and spatial order restrictions are smooth after the separation cutoff. Summing the factorial series at sufficiently small fixed $\rho$ proves (V7).

The new current changes between the doublet and $c$. Apply (V3) immediately with $D_0=L_c$, since all gaps including the old ones are at least $L_c$. The error is bounded by exactly the right side of (V6) up to constants. The primitive costs at most $C L_c$ times the same bound, hence at most $C\ell M$ by (V2). Include this primitive with the appropriate minus sign in the local replacement. This branch never enters the iteration, irrespective of whether $L_c\ge H_1$.

## 3. The remaining children

The doublet terms are treated exactly as in (U14)–(U21) with uniform coefficients. For the remaining extra-color terms of $T_3$ and (U16) the fresh odd pair has distance at most $2h$. Use the same smooth split with $u_n=2^{-n}h$ in (U19), still stopping at $H_0$. The telescoping argument uses that the *minimum* gap is at most $2h$, even though the diameter can be $2\ell$. The discarded part costs at most $Cp^{-1/2}\sqrt{H_0/\ell}\,M$, since no derivative falls on the narrow cutoff. The Taylor errors in these separated terms are at most $Cp^{-1/2}M/\ell$ by (U7) and (U15)–(U16).

Combine the scales at common $n$ as in (U21), now declaring the child scale $d_n'=2^{-n}p^a\lambda d$. For each shifted lattice there are $O(2^{-n}h\ell)$ offset pairs, and the three-coordinate derivative bounds of order $r$ use $(2^{-n}h)^{-r}$ in place of $(2^{-n}\ell)^{-r}$. The annular supports of the $\Psi$ terms remain disjoint across the averaging scales, since $\Psi$ still comes from the original $G$. Thus the right side of (U21) gains the factor
$$
                  C p^{-1/2}\sqrt{h/\ell}=C p^{(a-1)/2}.
$$
After weighting by $(d/d_n')^\beta$ the additional factor is bounded uniformly whenever $\beta<(a-1)/(2a)$. Retain the original $d_n$ for the doublet terms. Choose $K,\varepsilon_0$ as in Section 5 of the upper bound with the uniform constants, then take $\beta>0$ sufficiently small, also satisfying this last inequality. This proves the contraction of (U22) independent of the filling. An ordinary active odd node has no children and satisfies (V3) with error at most $Cp^{-1}R^{-b/2} M$ and primitive norm at most $Cp^{-1}\sqrt d M\le C dM$.

The sum over the tree gives a primitive for $\mathcal J^s/\sqrt\chi$ with norm at most $CR$ and error bounded by
$$
 C\left(R^{-(1-b)\beta}+p^{-(1+a)/2}R^{-b/4}\right)
       \le C'(Rp^{\mathfrak a})^{-\eta},
       \qquad \eta=\min\{(1-b)\beta,b/4\}>0 .
$$
Indeed $p^{-(1+a)/2}R^{-b/4}=(Rp^{\mathfrak a})^{-b/4}$. Integrate as in Section 6 of the upper bound and take $R=p^{-\mathfrak a}(tp^{\mathfrak a})^{1/(1+\eta)}$ when $tp^{\mathfrak a}$ exceeds a sufficiently large fixed constant. Otherwise use the uniform bound from the norm of $\mathcal J^s/\sqrt\chi$. This proves (V1) with $\gamma=\eta/(1+\eta)$. The proof also covers absent extra colors by simply omitting them.
