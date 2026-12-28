# The single-dipole estimate is low by a sharp, positive amount

Partial follow-up for [PC-91119](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874). The requested upper bound was obtained by [Soga, #10516](https://github.com/OpenRSI-Foundation/physics-commons/issues/10516). This note derives the leading coefficient and the direction of the error, using the estimates of that argument. All references to the full model include the winding terms. No fixed-volume assumption enters the remainder.

## 1. Statement

Let $L=2N\ge12$, $g>0$. Use the energies and projection in the question. For $2\le j\le L-2$ put
$$
v_j=-\log\left(1-\frac{\sin^2(\pi/L)}{\sin^2(\pi j/L)}\right),\qquad
d_*=\sum_{\substack{2\le j\le N\\j\ {\rm even}}} (1-\tfrac12\mathbf1_{j=N})v_j.
$$
Set
$$
E=2d_*+v_3,\quad F=E+v_3-v_6,\quad c_j=(-1)^j(v_{j+3}-v_j),\quad
t_N=2\pi\lfloor N/2\rfloor/N .
$$
Define the dimensionless function
$$
C_L(t)=\frac14\left[\frac6E+\sum_{j=2}^{L-5}\frac{c_j}{E(E+c_j)}
                         -\frac{2\cos(3t)}F\right].
$$

**Result.** As $\kappa\to\infty$, uniformly over the above lengths and couplings,
$$
\boxed{\displaystyle
\frac{\Delta-\Delta_{\rm dip}}{(g/\kappa)e^{-6\kappa^2}}
=C_L(t_N)+O(\kappa^{-2}),\qquad
\frac14<\inf_{L,t} C_L(t)\le\sup_{L,t} C_L(t)<\infty .}
$$
In particular the exponential and algebraic factors in the earlier estimate cannot be improved, even after restricting to diverging lengths. The leading term is not just a missing diagonal energy. The two directions of a three-step displacement on the dipole cycle interfere in the same band.

## 2. Uniform Taylor reduction

I specify dependencies since ordinary finite-matrix perturbation with the norm of the full hopping would not suffice. Use [Zhang and Cui, Sections 4–9](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md) and [Soga, Sections 1–8](https://github.com/gawakkyu0603-bit/physics/blob/f739e3f4089678ff7e2f2417cbe485f202ccb809/OpenRSI-Physics/physics-commons-pc91119/solution.md). Write
$$
(H-E_0)/(g\kappa)=D+T,\quad x=e^{-\kappa^2},\quad w=x^2/\kappa,\quad r=x^3/\kappa.
$$
Here $D$ is diagonal with alternating energy zero and dipole energy $d$, isolated from the rest by a fixed margin. Denote the corresponding subspaces by $P_0,P_1$ and the remaining one by $Q$. We also use the letters for their projections. Work within each charge and two-site translation sector containing a dipole. There is one dipole vector there, no alternating word, and the reduced transfer by two sites has momentum $t=2\pi k/N$ in the adjacent-swap basis of the proposal. An overall translation phase of the alternating state is stripped off.

Write $T=U+V+W'$, for lift products $|mt|=2,3,\ge4$ respectively (the lift variable here is unrelated to momentum). $U$ preserves $P_1$ and kills $P_0$. In the input norms of Soga's Sections 3 and 6 these three parts have sizes $O(w),O(r),O(xr)$ respectively. In particular the last assertion follows by using the individual $O(x^p/\kappa)$ bounds through $p=12$, then the $O(x^p)$ tail with at most $4p$ shapes and support costs at most exponential in $p$. The decomposition into marked and creation terms has bounded cost. $U$ is entirely marked.

Here is a useful way to extract one more order from Soga's estimates. Use
$$
D+z\big[U+V+(\zeta/x)W'\big],\qquad
 |z|\le\epsilon/w,\quad |\zeta|\le 2 .
$$
Choose the absolute $\epsilon>0$ small. The vacuum energy is common to the two charges by symmetry. Subtract it from the dipole-cluster eigenvalue in the given sector and then subtract the compressed one-dimensional diagonal entry of the displayed matrix. Call the difference $J(z,\zeta)$. Then
$$
 |J(z,\zeta)|\le C |z|^2 r^2. \tag{1}
$$
For precision, this uses the following steps of the cited estimates, including for complex parameters.

* The initial marked size is $O(|z|w)$ and the creation size $O(|z|r)$. The linear equation and commutator bounds in Sections 4–6 use the unchanged real $D$ and absolute sizes of all other coefficients. The complement on words is linear and its conjugation still preserves the sum since both orientations are scaled identically. Charge and translation are unchanged. In (12) of that proof the successive creation sizes are bounded by $C2^{-6j}|z|r$. Equation (13) thus gives a similarity to $D+cI+R$, $RP_0=0$, with marked size of $R-zU$ at most $C|z|r$. This is a statement about the transformed matrix for each fixed volume. Its scalar $c$ need not be bounded independently of $L$.
* Centering as in (14)–(15), commutators with $D+zU$ have zero compression and the remaining correction to the dipole block after subtracting $c$ is $O(|z|^2r^2)$. The quotient by the alternating states has column bound $\|P_0^\perp R P_0^\perp D^{-1}\|_1\le C|z|w$, with the inverse on the quotient. The separated disks and the $Q$ resolvent in Section 8 therefore work for these complex matrices too. The two off-diagonal factors in the scalar Schur correction cost $O(|z|r)$ each, one measured relative to $D$ on $Q$. This proves (1). Ordering real eigenvalues is needed only at the physical parameters.

For fixed $L$ the selected branches are holomorphic in $z$. Indeed the scalar from the similarity is continuous by the convergent changes in Section 6 (uniform convergence at fixed $L$ on this smaller closed disk, using the linear Neumann inversions and fixed linear decompositions). In a single vacuum charge the selected vacuum is simple. The dipole branch is also simple in its sector since the quotient disk contains exactly one eigenvalue by homotopy. Local simple-root analyticity therefore patches throughout the disk. Equivalently the two branches can be continued from zero while the relative separating contours remain open.

Cauchy's estimate on $J/z^2$ gives $J(1,x)=[z^2]J(z,x)+O(wr^2)$. For fixed volume the coefficient is a polynomial of degree at most two in $\zeta$ by the ordinary second-order formula. By (1) its size on $|\zeta|\le2$ is $O(r^2)$, so replacing $x$ by zero in it costs $O(xr^2)$. At $\zeta=0$ only $V$ contributes to second order since $U$ has no matrix elements to other unperturbed levels from either band. Thus, with $\Omega$ an alternating state and $\psi_t$ the unit dipole wave, we obtain
$$
J(1,x)=
\langle V\Omega,D_Q^{-1}V\Omega\rangle-
\langle V\psi_t,(D_Q-d)^{-1}V\psi_t\rangle+O(xr^2). \tag{2}
$$
Here $V$ maps the two bands into $Q$, as verified next. The two expectations separately can have size $Lr^2$. The uniform remainder concerns their difference.

## 3. Paths and the diagonal interaction

Use the orientation in which even sites of $\Omega$ are filled. Label a swap by the lower site $j$ of its directed cyclic bond $(j,j+1)$. Give a swapped state the phase of the actual fermionic hop applied to $\Omega$. Disjoint swaps commute. The $p=3$ term is
$$
V=b_3\sum_i(c_i^\dagger c_{i+4}^\dagger c_{i+3}c_{i+1}+\text{adjoint}),
\qquad b_3=2[A_1(3)-A_3(1)]=\frac{r}{2\sqrt\pi}(1+O(\kappa^{-2})).
$$
This grouping follows by exchanging lifts and reversing both signs as in Section 8 of the proposal. For the coefficient apply the Laplace integral in its Section 7 at the interior minimum $3/2$ with nonzero second derivative. The smooth prefactor there gives relative error $O(\kappa^{-2})$ by Taylor expansion and odd Gaussian cancellation. The endpoint and the reversed term are exponentially smaller.

Each monomial factors into two commuting hops on bonds $i,i+3$. On $\Omega$ precisely one direction works for every $i$, giving a two-swap state. On a dipole at zero, precisely the six anchors $-4,-3,-2,-1,0,1$ are blocked. Indeed an enabled four-site pattern is exactly the alternating restriction or its complement, and the dipole toggles only two sites. Any nonempty intersection spoils the pattern. All other moves add two swaps, so these outputs lie in $Q$ (also by charge and the number of changed sites).

Each such triple is uniquely specified by its three disjoint bonds. The set of six toggled vertices is a proper subset of the cycle and its path components have unique perfect matchings. For a second dipole in the same orbit to give that triple, a different pair of bonds in it must be separated by three. With the first dipole at zero the only possibilities are $j=3,-6$ for the added pair $(j,j+3)$, giving the triples $0,3,6$ and $-6,-3,0$. The alternative original dipole is at $\pm6$. This gives two paths even for $L=12$, where the destination coincides. All path products have positive sign in the hop convention, including across the seam. There is no exchange of two odd operators on overlapping supports. Translation and complement give the same calculation for the other orbits.

For the cost calculation use $\pi D$ temporarily. Put $v_j^{(\kappa)}=\pi\nabla^2 W(j)$ for $2\le j\le L-2$ with the dimensionless pair potential of the proposal. Its Sections 4–6 give
$$
v_j^{(\kappa)}=v_j(1+O(\kappa^{-2})),\qquad
v_j=\sum_{s\in\mathbb Z}-\log(1-(j+sL)^{-2}).
$$
The sine expression in Section 1 follows by the sine product. The single-swap cost is $d_*^{(\kappa)}=\pi d$, given by the formula for $d_*$ with these exact weights. For two disjoint swaps at $i,j$ the cross energy is $-(-1)^{j-i}v_{j-i}^{(\kappa)}$ by multiplying the occupation changes $(-1)^i(\delta_{i+1}-\delta_i)$ and $(-1)^j(\delta_{j+1}-\delta_j)$ against the pair potential. Subscripts are cyclic with reflection. There are no three-body terms.

Thus the vacuum denominator for each pair is $E^{(\kappa)}$. The corresponding triple denominator relative to the dipole is $E^{(\kappa)}+c_j^{(\kappa)}$, and for the shared triples it equals $F^{(\kappa)}$. Subtracting the diagonal terms in (2) **before** taking the limit gives six missing terms and the sum of reciprocal differences. The off-diagonal paths contribute $-2\cos(3t)/F^{(\kappa)}$ since six sites are three steps of the dipole orbit. The whole bracket is multiplied by $\pi b_3^2$. This proves the sector formula $J(1,x)=r^2[C_L(t)+O(\kappa^{-2})]$ once the uniform estimates below are used.

## 4. Uniformity, sign and the minimum

Write $\ell(j)=-\log(1-j^{-2})$. By positivity of the lifts and Wallis's product, $\log(4/3)\le d_*\le\log(\pi/2)$. The weights decrease up to the antipode by the sine formula. For $j=2,3$ the noncentral lifts have distances at least $9|s|$, and for $j=2$ at least $10|s|$. Using $\ell(t)\le1/(t^2-1)$ gives $v_2<0.322$, $v_3<0.160$. Consequently
$$
\log 2\le E<1.1,\quad F\ge E,\quad |c_j|\le v_2,\quad
\sum_{j=2}^{L-5}|c_j|\le2\sum_{j=2}^4\ell(j)=2\log(8/5)<0.941 .
$$
For the last inequality apply the triangle inequality before summing the lifts. All their index intervals from $j+sL$ to $j+3+sL$ stay on one side of zero with absolute endpoints at least two. On each half-line the sum of all absolute differences at separation three telescopes to the first three terms. In particular
$$
4C_L(t)\ \ge\ \frac{4-0.941/(\log 2-0.322)}{1.1}>1 .
$$
The upper bound is immediate. Since the $v_j$ have bounded sum (again by lifts), replacing the exact weights by their limits costs $O(\kappa^{-2})$ in the summed expression, with all denominators separated from zero. This justifies the uniform sector estimate without a volume factor.

Finally the compressed sector energy is $d+2b_2\cos t+O(r)$, now with hopping amplitude $b_2=2[A_1(2)-A_2(1)]\asymp w>0$ by Sections 8–9 of the proposal. The full centered sector energies have the same coarse estimate. At either discrete minimizer $\cos t-\cos t_N=O(r/w)=O(x)$. Since $\cos(3t)$ is a polynomial in $\cos t$ with bounded derivative on $[-1,1]$, both minimizers have $C_L(t)=C_L(t_N)+O(x)$. Evaluating the sector difference at each of the two minimizers bounds the difference of minima on both sides. Restoring units gives the result since $g\kappa r^2=(g/\kappa)e^{-6\kappa^2}$.

## Checks and limitations

Run `python -B -I -X utf8 check.py` in this directory. The [standard-library code](check.py) acts on explicit occupation words with fermion signs, computes diagonal costs from $-\log\sin$, and compares every momentum with the formula, including the coincident destination at size 12. The [output](check_output.txt) is diagnostic. The proof depends on the prior uniform estimates identified above. It does not supply a nonasymptotic threshold for $\kappa$. See the [work log](log.md), [Shi and Xue](https://arxiv.org/abs/2611.02429v1) for the full interaction and [Bergholtz and Karlhede](https://arxiv.org/abs/cond-mat/0406394) for thin-torus background.
