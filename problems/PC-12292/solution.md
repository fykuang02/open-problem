# Bulk energy fields in a weakly perturbed Ising rectangle

[Physics Commons PC-12292](https://openrsi.foundation/openrsi-physics/commons/p/PC-012292/)

## Theorem

Let $\Omega$ be a fixed axis-aligned rectangle and $\Lambda_a$ its lattice rectangle at mesh $a$. Integer indices $z$ correspond to sites $az$. Use exponent
$$
 \beta_c(\lambda) J\sum_{\langle z,w\rangle}\sigma_z\sigma_w+
 \beta_c(\lambda)\lambda\sum_A V(A)\prod_{z\in A}\sigma_z .
$$
Here $J>0$ and $V$ is a fixed real potential on nonempty finite sets, of bounded range, invariant under translations, quarter turns and reflections, and supported on even sets. Bonds and sets are counted once. Use free boundaries or a common fixed exterior sign as in [corners.md](corners.md). We allow the same finite switches of boundary type described there when the unperturbed lattice approximation has the matching boundary arcs of [pure.md](pure.md).

Let $X_i$ be incident bond products near distinct bulk points $x_i$, and let $\mu_{\lambda,a}$ denote the finite-domain Gibbs expectation, including its actual boundary prescription $B$. For sufficiently small $|\lambda|$, on the critical branch specified below,
$$
 \boxed{\displaystyle
 \lim_{a\downarrow0}\ \mu_{\lambda,a}
 \prod_{i=1}^{m}\frac{X_i-\mu_{\lambda,a}X_i}{a}
   =Z_\epsilon(\lambda)^m\mathcal E_{\Omega,B}(x_1,\ldots,x_m).}
                                                               \tag{6}
$$
Here $\mathcal E_{\Omega,B}$ is the nearest-neighbor centered energy correlation, given explicitly in the normalization of Chelkak, Hongler and Izyurov by [(P2)](pure.md). The real analytic $Z_\epsilon$ satisfies $Z_\epsilon(0)=1$ and is nonzero on a small interval independent of the positions, their number, the two bond directions, the domain and the boundary condition. Thus for a conformal bijection $f$ transporting the boundary data, the result is the correlation at the image points times $\prod_i |f'(x_i)|$. No regularity of the map at a vertex is required.

There is a quantitative comparison **to the finite reference model**. In (6) the difference of the rescaled left-hand expression from $Z_\epsilon^m$ times the same expression at $\lambda=0$ is $O(a^\kappa)$ for some $\kappa>0$. We also prove this for products including any fixed number of additional uncentered spins at distinct interior points, each divided by $a^{1/8}$ and contributing its own $Z_\sigma(\lambda)$. A second version uses subtraction of the infinite-plane mean. In particular it retains the boundary-dependent energy one-point function that actual-domain centering removes.

**Dependency.** We use the analytic temperature selection, plane decay and linearized spin and energy limits of [OpenAI, *Conformal universality of bulk Ising correlations under weak interactions*, September 2026](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf), abbreviated BU. The inputs are BU Propositions 4.6 (flat case), 6.2, 7.1, Lemma 5.3 and the estimates in the proof of 7.1. Proposition 6.4 is used only to identify the periodic mean. Its Theorem 1.1 identifies the massless branch via the plane and smooth-domain fields. These are preprint inputs, with the [research status described by the authors](https://github.com/openai/math/blob/main/README.md). We have not independently proved their upstream radial estimates. The rectangle is outside the smooth-domain hypothesis of BU Theorem 1.1. In particular we do not apply its smooth-boundary bound across a corner. We also make no claim of global uniqueness of the critical temperature for signed multispin models.

Two further consequences are proved in [extensions.md](extensions.md). These concern boundary component signs in multiply connected domains and robustness under finitely many local defects.

## 1. Background and marked coefficients

Use the interaction map in [local.md](local.md), the straight-edge estimate and the separate vertex bound of [corners.md](corners.md). Let $r_j=r_0 b^j$ be the radii there. Write $H_j^\Lambda$ for the nonscalar background of the finite model relative to the pure critical nearest-neighbor law. By (B5), its rooted norm is at most $C|\lambda|\gamma^j$ with $0<\gamma<1$ through scales $a r_j\le\eta$. At scale $j$ let $\nu_j^\Lambda$ denote the pure reference measure weighted by the exponential of the sum of this list and normalized.

For bookkeeping let $I$ index all insertions, now writing $X_i$ for a spin or a bond product, with dimension $d_i=1/8$ or $1$. Denote the energy indices by $E$. Put $d(S)=\sum_{i\in S}d_i$. Mark a spin at its site and a bond at one endpoint $z_i$. Use commuting variables $t_i$ satisfying $t_i^2=0$ and write $t_S=\prod_{i\in S}t_i$. This finite algebra implements the mixed moments, as in BU Section 7. We initially keep **unscaled** labels. At the microscopic level add $\sum_i t_i X_i$ to the exponent, each on its own one- or two-site carrier. For every coefficient with marks, keep all marks inside its carrier and choose the anchor at the first of its marks in a fixed order. In particular the one-mark derivative keeps its unique anchor at every step. The background without marks keeps the averaging rule of [local.md](local.md).

At scale $j$ let $U_j^S$ be the nonscalar list with label set $S\ne\varnothing$ and $c_j^S$ the accumulated scalar for that set. Scalars never enter the next transformation. Writing $[U]$ for the sum of entries, exact integration (2) gives
$$
 G(t)=\mu_{\lambda,a}\exp\left(\sum_i t_i X_i\right)
   =\exp\left(\sum_{\varnothing\ne S\subset I} c_j^S t_S\right)
      \nu_j^\Lambda\exp\left(\sum_{\varnothing\ne S\subset I}
                                                   [U_j^S]t_S\right).
                                                               \tag{7}
$$
In sums over subsets we include the entire set. The background scalar cancels by normalization. For example actual energy centering amounts to multiplying $G$ by $\exp(-\sum_{i\in E}t_i[t_i]\log G)$. It removes the whole first moment including scalar and remaining expectation. No higher term in $\log G$ is removed.

Use the total norm for marked lists
$$
 \|U\|_{r,\bullet}=\sum_{A,z}e^{n_r(A)}\|U_{A,z}\|_\infty.
$$
For a step $r_j\to R=r_{j+1}$, the sum of this output norm and the sum of absolute values of the new scalar contributions for $S$ is bounded by
$$
 C_I\sum_{\mathcal P\ \mathrm{partition\ of}\ S}
                      \prod_{T\in\mathcal P}\|U_j^T\|_{r_j,\bullet}.
                                                               \tag{8}
$$
For tuples with test carrier of diameter at least $D$ the same estimate gains $e^{-cD/R}$. To see this, designate one marked occurrence as tree root in (4) of [local.md](local.md), summing it in the total norm. Any other marked occurrence costs at most its total norm in a block. Distinct occurrences use disjoint label sets. At order $l$ the choices of the marked positions cost at most $C_I(1+l)^{|I|}$ beyond the background geometric majorant with the corresponding powers removed. This sum converges on the same smaller background ball for every fixed $I$. Use the doubled test weight for the tail as in (5). The preliminary step has the same estimates with fixed finite supports.

It follows that for every fixed set of insertions, all marked norms and sums of absolute scalar increments at scale $j$ are bounded by $C_I e^{C_I j}$ after changing constants. Induct on $|S|$. The one-block partition in (8) gives a linear recurrence and every other partition involves smaller sets whose product already has such a bound. The constants need not be uniform in $|I|$. No number of marks enters the smallness threshold for the background.

## 2. Stopping before the marks interact

For small $a$ choose $k$ maximal with
$$
 r_k\le a^{-1}\big(\log(1/a)\big)^{-2}.
                                                               \tag{9}
$$
In particular $k\to\infty$, $ar_k$ is between $1/(b\log^2(1/a))$ and $1/\log^2(1/a)$, and (B5) applies. We call an error rapidly decreasing here if it is $O_P(a^P)$ for every fixed $P>0$. Fix a positive $c_*$ small enough that the lattice distances between marks and from marks to the boundary exceed $4c_*/a$. Uniform choices are possible on compact separated configurations.

Every marked output with at least two labels has diameter at least $c_*/a$. Its test carrier contains the actual output. Hence by (8), at the last scale all such nonscalar norms and, over **all** the steps, their accumulated scalar magnitudes are rapidly decreasing. Indeed the upper bound has a polynomial cost in $1/a$ and a factor $\exp(-c'\log^2(1/a))$. This remains true after any fixed powers of $r_k$ or $a^{-1}$ are inserted.

For a singleton compare each output with the corresponding plane list at the same locations. All actual carriers of diameter less than $c_*/a$ containing that mark are in the interior. Their coefficients agree exactly by the matching argument of [corners.md](corners.md), also for the scalar entries generated there. All input carriers of such a coefficient are contained in that output. The large parts of both lists are rapidly decreasing by (8), applied also in the plane where (B1) suffices. In particular the singleton nonscalar lists at scale $k$ can be compared in total norm by identifying their small carriers and bounding the remaining parts separately. The accumulated singleton scalars through $k$ have the same comparison by summation. The plane spin scalars are zero by spin reversal. This does not require spin reversal symmetry at the physical boundary.

Finally,
$$
 \|[H_k^\Lambda]\|_\infty
       \le C|\lambda|(ar_k)^{-2}\gamma^k                         \tag{10}
$$
by covering the variable sites by root squares. Each carrier meets those sites. Therefore $\nu_k^\Lambda$ differs from the pure measure in total variation by at most a constant times (10), by comparing normalized densities. For each fixed $0<q<1$, $q^k$ times **any fixed power** of $\log(1/a)$ is $O(a^\kappa)$ with any $0<\kappa<-\log q/\log b$, by (9).

## 3. Linear response on the plane and its scalar tail

Let $U_{j,\mathrm{pl}}^i(\lambda)$ be the plane singleton for the **unscaled** source. The following is the precise BU singleton input. Put
$$
 \mathcal O_1(z)=\tfrac14\sum_{w:|w-z|_1=1}\sigma_z\sigma_w,
 \qquad \mathcal O_{1/8}(z)=\sigma_z,\qquad
 v_j^{(d)}(z)=r_j^d\,\pi P_{r_j,z}\mathcal O_d(z).
$$
Here $\pi$ subtracts the independent-spin mean, and the entry has carrier $B_{r_j}(z)$. In the total norm,
$$
 \|v_j^{(d)}\|_{r_j,\bullet}\le C,\qquad
 \|r_j^{d_i} U_{j,\mathrm{pl}}^i(\lambda)
       -Z_i(\lambda)v_j^{(d_i)}(z_i)\|_{r_j,\bullet}\le C\theta^j,
 \quad 0<\theta<1.                                               \tag{11}
$$
Indeed BU (7.4) uses the singleton normalized initially by $r_0^{d_i}$ and at each step by $b^{d_i}$. Its proof bounds the complementary component by $C\theta^j$ and successive differences of the line coordinate by that bound plus a geometric term. Summing the latter gives (11), enlarging $\theta$ within $(0,1)$ if needed. The ideal energy is the **four-bond average**, for every directed input bond. Rotation symmetry and the linearity of the derivative give the common analytic $Z_\epsilon$ with $Z_\epsilon(0)=1$. The corresponding spin factor has $Z_\sigma(0)=1$. We use (11) also at zero coupling, thereby comparing directly with the original directed reference bond.

For an energy let $s_j(\lambda)$ be the new plane scalar from its singleton in the step out of $j$. Use $s_{-1}$ for the preliminary increment. By (8) and (11), $|s_j(\lambda)|\le C r_j^{-1}$ for $j\ge0$. Define
$$
 e_\lambda=\sum_{j=-1}^{\infty}s_j(\lambda).
$$
These numbers are independent of the location and orientation. By (7), (9) and the plane matching, the finite energy mean is $e_\lambda+O(r_k^{-1})$ at any fixed bulk position. Thus this is the bulk bond mean, for example from increasing centered squares. It also agrees with the periodic plane mean of BU. To see the last assertion directly, on increasing periodic squares make the same choice (9) with $a$ the reciprocal side. The torus background bound of BU Proposition 6.4 permits (8). Small marked carriers lift uniquely about the mark, so the same singleton calculation applies. In the pure case $e_0=1/\sqrt2$.

There is a sharper comparison of the unaccounted scalar tails. At scale $j$ the scalar functional applied to a single marked list is linear and bounded by (8). Its difference from the functional at zero background is bounded in operator norm by $C_b\|h_j\|_{r_j}$, since every term in the difference has at least one background occurrence. Combining (B1) with (11) at $\lambda$ and at zero gives, for some $\theta_1<1$,
$$
 |s_j(\lambda)-Z_\epsilon s_j(0)|\le C r_j^{-1}\theta_1^j,\qquad
 r_k\left|\sum_{j\ge k}\big(s_j(\lambda)-Z_\epsilon s_j(0)\big)\right|
                  \le C'\theta_1^k .                            \tag{12}
$$
This step is unnecessary if one is interested only in actual-state centered products. It identifies the one-point boundary correction after bulk subtraction.

## 4. Coefficient comparison

Use (7) with $t_i$ replaced by $r_k^{d_i}t_i$ and multiply by $\exp(-r_k e_\lambda\sum_{i\in E}t_i)$. Compare to the pure expression with each label additionally multiplied by $Z_i$ and the corresponding pure subtraction $e_0$. Every coefficient of both exponents on the right, after incorporating the indicated subtractions, is bounded independently of the mesh. For single energy scalars this uses the absolute tail bound $\sum_{j\ge k}|s_j|\le C/r_k$ and the matching through $k$. For the remaining coefficients it follows from (11) and Section 2.

The two scalar exponents agree up to $O(\theta_1^k)$ and rapidly decreasing errors by (12). The nonscalar exponents, as bounded spin functions, agree to $O(\theta^k)$ and rapidly decreasing errors by (11) and small-carrier matching. We are comparing functions of the **same reference spins** on the rectangle. All coefficients of the exponential in the finite label algebra are fixed polynomials of the exponent coefficients. They are Lipschitz on bounded sets. Taking expectations and using (10), every coefficient of the two bulk-subtracted generating functions agrees to within
$$
 C_I\left(\theta_1^k+\theta^k+(ar_k)^{-2}\gamma^k\right)
                    + O_P(a^P).
$$
The same is true after centering the energies in each of their own states. In fact this operation multiplies a generating function by the exponential of minus its linear energy coefficients, so it is again polynomial on bounded sets. The pure singleton scale factors commute with that operation. One could instead remove the linear scalar energy terms at the outset as explained after (7).

For the product indexed by $I$ multiply this bound by $(ar_k)^{-d(I)}$ to change from running normalization to physical normalization. This costs only powers of $\log(1/a)$, proving the stated $O(a^\kappa)$ comparison. No quantitative rate of convergence to a continuum object was needed. Applying (P1)–(P2) of [pure.md](pure.md) proves (6), its bulk-subtracted version and the assertions with additional spins. In particular the conformal factor follows after actual-state centering, including for nonzero one-point energies in bounded domains.
