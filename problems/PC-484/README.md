# PC-484 · How much SQUID noise can conserving spin clusters carry?

**Conditional exclusion and an inverse test.** For exchange dynamics we give a sharp bound using two matrix moment constraints, a spatial bound independent of rates, and a quantitative example. At the orientation-averaged variance scale, the common-axis strip model excludes unit amplitude over one decade for **every** cluster diameter at the three tested smoothing lengths. Geometry and the conservation law matter even when the total spin variance appears ample. No chemical identification follows.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000484/) · [LaForest and de Sousa, flux vectors and integrated power](https://arxiv.org/abs/1501.03776) · [Braumüller et al., Fig. 3 and Table I](https://arxiv.org/abs/2002.09372) · [Agarwal et al., random Heisenberg dynamics](https://arxiv.org/abs/1506.00643) · [Nava Aquino and de Sousa, disordered spin models](https://arxiv.org/abs/2207.10033). The distinction here is between total variance and the fraction observable in a nonzero band under a conservation law. No diffusion exponent is assumed.

## A bound from resolved second moments

Use angular-frequency units for a finite Hamiltonian

$$
 H=H_{\rm diag}(Z)+\sum_{i<j}(J_{ij}\sigma_i^+\sigma_j^-+\overline{J_{ij}}\sigma_i^-\sigma_j^+),
 \qquad \Phi=\sum_i g_i Z_i ,
$$

where $Z$ has eigenvalues $\pm1$ and $g_i$ is the signed flux of a fully aligned spin along the conserved axis. Use normalized trace and the Hilbert–Schmidt scalar product. The map $Rh=\sum_i h_i Z_i$ is an isometry. The commutator $\mathcal L=[H,\cdot]$ is self-adjoint. Fold both signs of its frequency into a one-sided spectral measure in Hz, so the variance of a nonzero band $E\subset[f_0,f_1]$, $f_0>0$, is $g^*Xg$ with

$$
 X=R^*{\bf1}_{E}(|\mathcal L|/(2\pi))R,\qquad
 D=R^*\mathcal L^2R=2\sum_{i<j}|J_{ij}|^2(e_i-e_j)(e_i-e_j)^T.
$$

Indeed commutation with each oriented hopping term multiplies it by twice a signed difference. Its normalized squared trace norm is $1/4$, and different oriented edges are orthogonal. Diagonal disorder and Ising interactions drop out. This proves

$$
 0\preceq X\preceq I,\qquad X\preceq K=D/(2\pi f_0)^2 .
$$

Write $r_j>0$ for the positive eigenvalues of $K$, $g_j$ for the components in those eigendirections. Then

$$
 \boxed{\quad g^*Xg\le\min_{0\le t\le1}
       \sum_j |g_j|^2 \frac{r_j}{1-t+t r_j}.\quad}
$$

**Optimality under just these inequalities.** Work on the support of $K$, since $X$ kills its kernel. If $g^*Xg>0$, $v=Xg/\sqrt{g^*Xg}$ has $vv^*\preceq X$ and reproduces the same objective. Thus maximize $|g^*v|^2$ subject to $\|v\|^2\le1$ and $v^*K^{-1}v\le1$. Put $M_t=tI+(1-t)K^{-1}$. Weighted Cauchy–Schwarz gives the displayed function $F(t)=g^*M_t^{-1}g$ as an upper bound. At a minimizer take $v=M_t^{-1}g/\sqrt{F(t)}$, omitting the trivial zero case. Then $v^*M_t v=1$ and $F'(t)/F(t)=v^*(K^{-1}-I)v$. Interior stationarity gives both constraints at equality. At zero the right derivative is nonnegative, at one the left derivative is nonpositive, giving feasibility in both cases. This proves sharpness for the matrix relaxation. A Hamiltonian need not realize the optimizing rank-one measure.

A single resonant dimer at frequency $2|J|/(2\pi)$ in the band already attains the support bound $(g_1-g_2)^2/2$. For the four-site example in the code, the endpoint bounds are 128.08 and 4, whereas the optimized bound is 2.7782. This improvement allows rotation of modes. Replacing the two matrix bounds by an entrywise spectral minimum without proving commutation is unsafe.

The same test applies at any field that changes only $H_{\rm diag}$. In the stationary product state proportional to $\exp(\eta\sum_i Z_i)$ use centered spins divided by $\operatorname{sech}\eta$. The normalized oriented-edge norm squared before this division is $\operatorname{sech}^2\eta/4$. Hence $D$ is unchanged in the normalized basis, and the physical bounds acquire the common factor $\operatorname{sech}^2\eta$. This is a polarized product ensemble, not a general interacting Gibbs state.

## Spatial scale and finite times

For disconnected exchange components $C$ the endpoint $t=1$ gives

$$
 W_E\le\sum_C\sum_{i\in C}(g_i-\bar g_C)^2
 =\sum_C \frac1{2|C|}\sum_{i,j\in C}(g_i-g_j)^2
 \le\frac14\sum_i \operatorname{osc}_d(g;i)^2 ,
$$

where every cluster has diameter at most $d$ and the oscillation is the maximum absolute difference from site $i$ to a site within $d$. For the last inequality use real $g$ and compare each least-squares constant with $c_C=(\max_C g+\min_C g)/2$. Twice $|g_i-c_C|$ is the absolute difference of the two nonnegative distances to the extremes, at most the larger distance, hence at most the oscillation. The coefficient $1/4$ is attained by a two-site contrast. Independently, the first sum is bounded by $\sum_i(g_i-c)^2$ for any common $c$. This removes the unknown partition.

Weak links between clusters need not be dropped by fiat. Let $h_i=\bar g_C$ on each proposed cluster. The triangle inequality on the spectral projection gives

$$
 \sqrt{W_E}\le \|g-h\|+
 \frac{(2\sum_{\rm cross}|J_{ij}|^2|h_i-h_j|^2)^{1/2}}{2\pi f_0}.
$$

Thus a measured excess implies a **lower** bound on the weighted intercluster couplings, conditional on pure exchange. At finite time the same decomposition gives
$\|\Phi(t)-\Phi\|_2\le2\|g-h\|+|t|\sqrt{h^*Dh}$ by unitary evolution and a single integration. This is directly applicable to magnetization in a disordered gas. At very low frequencies the weak-link estimate can be loose.

A $1/f$ one-sided density with numerical amplitude $A$ at 1 Hz in micro flux quanta per square root Hz consumes $A^2\log(f_1/f_0)$ in squared micro flux quanta. More generally integrate $(f/{\rm Hz})^{-\alpha}$ over the band. A broad distribution of rates can shape this power but cannot increase the available weight. For example a disorder average of isolated resonant dimers with splitting frequency density $1/[f\log(f_1/f_0)]$ and independent contrasts gives exactly this shape with amplitude squared fixed by the sum of the dimer contrasts squared divided by $2\log(f_1/f_0)$. Uniform pickup would give zero. This construction illustrates non-identifiability, without deriving the splitting law from chemistry.

## Explicit conditional estimate

Use an unfolded straight-strip top face, width $W=2$ micrometers and total length $P=32$ micrometers, with uniform expected density $\sigma=2.6\times10^{17}$ per square meter. The dimensions are from Table I of Braumüller et al., and the density is their model-dependent top-only estimate for a Bohr magneton. The latter is an input for scale, not an independent density measurement. Ignore turns, side and bottom faces, and take the same projected spin axis and sign along the strips. Braumüller et al. use $\langle\Phi^2\rangle=(\sigma\mu_B^2/3)\int (B/I_{\rm SQ})^2\,dA$ in [Supplementary Eqs. S13–S14](https://arxiv.org/pdf/2002.09372). The factor $1/3$ is the isotropic mean squared projection. They fit the density using a different, numerically computed field. Here the density and the single-spin variance convention are borrowed, with no refit. Use a **common** longitudinal rms projection $\mu_B/\sqrt{3}$, or equivalently average a common isotropic axis against a fixed field direction. In SI length units set

$$
 g(x)=\frac{10^6\mu_0\mu_B}{2\sqrt{3}\Phi_0 I}
 \frac1{\sqrt{(x+\ell)(W+\ell-x)}},\quad
 I=2\arcsin\frac{W}{W+2\ell},\quad 0\le x\le W .
$$

This convention reproduces the single-spin second moment. It does not describe independent random local pickup directions. For example, with independent centered direction cosines $u_i$ and full couplings $f_i$, the expected support cap per fixed cluster is $(1-1/|C|)\sum_{i\in C} f_i^2/3$ by expanding the squared mean of $g_i=f_i u_i$. Even a constant spatial profile can then have nonzero contrast. The exclusions below require the stated common projection.

The profile corresponds to a sheet-current profile of unit integral times the field factor $\mu_0/2$. Here $\ell$ is a smoothing length chosen for a sensitivity check. It is not inferred from a film thickness. For a real device use a computed flux vector, including electromagnetic boundary conditions such as those studied by [Kruti and Riwar](https://arxiv.org/abs/2609.03059). Full vector coupling or a change of sign around a turn can change the budget substantially.

Use the uniform intensity to replace sums in expectation by $\sigma P\int_0^W dx$ and take $c$ to be the spatial mean. For $x\le W/2$ the continuous oscillation bound is the larger of the differences to $\max(0,x-d)$ and $\min(W/2,x+d)$ by symmetry and monotonicity. This is an upper bound for every arrangement before spatial averaging. The estimates below refer to ensemble-mean power.

| $\ell$ (nm) | Total variance | Global conserved cap | Cap for 10 nm clusters | Minimum $d$ for $A=1$ over one decade (nm) |
|---:|---:|---:|---:|---:|
| 20 | 13.225 | 2.214 | 0.02289 | excluded for all $d$ |
| 40 | 12.459 | 1.447 | 0.00640 | excluded for all $d$ |
| 80 | 11.858 | 0.847 | 0.00173 | excluded for all $d$ |

The variance columns use squared micro flux quanta. All three global caps are smaller than $\log 10=2.302585\ldots$. At $\ell=40$ nm the 10 nm cap gives $A\le0.02152$ over six decades. The previous 153 nm threshold used full alignment, tripling the calibrated per-spin variance. It does not apply here. These exclusions apply only to this longitudinal single-face model and convention. They do not convert the echo-derived amplitudes in the experiment into broadband observations. Additional surfaces, spin nonconservation, occupation changes or a different electromagnetic kernel can evade the limit. Distinguishing oxygen adsorbates from other defects still requires information such as surface-selective interventions and independent density measurements.

[Trace and quadrature code](check.py) · [Output](check_output.txt) · [Research record](log.md). The finite spin checks use exact diagonalization, including diagonal disorder and complex hopping, and test the optimizing witness separately from the physical spectrum.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
