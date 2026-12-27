# PC-11345 · Bounds on LE and HE spectral weight from finite-width response data

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011345/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

**Partial result.** [Jiang et al., Supplement VII and Fig. S7(c)](https://arxiv.org/pdf/2602.14892#page=17) already extrapolate the width-6 and width-9 moments linearly in $1/W$, conclude that order is absent or very weak, and leave weak order versus a gapped $\mathbb Z_2$ state undecided. My new branch result uses their **dynamical** Fig. 3. Under the spectral and reading assumptions in Section 5B, the LE K probe must see weight below 0.50 at width 6 and below 0.30 at width 9. The HE M average must see positive-frequency weight below 0.90 at width 6 and 0.45 at width 8, even allowing downward transitions. These are finite-window exclusions, with no common even/odd size law imposed.

The DMRG studies [at the coupling in this question](https://arxiv.org/pdf/2602.14892) and [at a nearby coupling](https://arxiv.org/pdf/2603.08650) report local differences on the measured cylinders, including nearest-neighbor bonds and equal-time structure factors. I have no evidence that $D_p$ vanishes, so the comparison theorem does not currently constrain the actual LE and HE branches. Section 5A adds a width-dependent test of the actual published LE pinning data, including the transverse response required by rotation and the sensitivity of extrapolated 120-degree order to curvature. **If the branches become locally indistinguishable after translation averaging, and both have nonnegative excitation energies in the probed channel, their limiting spin spectra must agree on every fixed positive-frequency window** in the sense of measures. This holds separately at K and at each M. Conversely, a persistent difference at fixed resolution requires a difference in some finite-region density matrix. Equality of the energy densities is far weaker.

I give a convergent hierarchy of local equal-time tests for the lower edge of each energy-weighted spectrum, a first-moment identity tying the entire M star to the energy even for a nematic state, and small-torus checks at $J_2/J_1=0.12$. These restrict the extrapolations. They do not determine which limits the LE and HE states actually reach.

## 1. Precisely which spectra

Use triangular primitives at $60^\circ$ and reciprocal coordinates in units of $2\pi$. Put $K=(2/3,1/3)$ and $M=(1/2,0),(0,1/2),(1/2,1/2)$. Take

$$
H=\sum_{b=ij}J_b\mathbf S_i\cdot\mathbf S_j,\qquad
X_q^\alpha=\sum_j e^{iq\cdot r_j}S_j^\alpha
$$

where $q\cdot r$ includes the $2\pi$ factor in these coordinates. For a stationary branch use the spin-summed spectral measure per site, symmetrized between $q$ and $-q$. For an eigenstate $|0\rangle$ of energy $E_0$ on $N$ sites it is

$$
d\mu_q(\omega)=\frac1{2N}\sum_{\sigma=\pm1,\alpha,n}
|\langle n|X_{\sigma q}^\alpha|0\rangle|^2\,
\delta(\omega-E_n+E_0)\,d\omega .
$$

Write $m_j=\int\omega^j\,d\mu_q$. On singlets this probes spin triplets. The lower edge is that seen by the spin operator, and can miss a dark triplet. Assume positive-frequency support including possibly zero for each branch, for example a lowest state in an invariant sector preserved by the probes. For a metastable eigenstate with downward transitions the odd-moment identities still hold, but they probe the difference between upward and reflected downward spectra. A finite-bond-dimension variational state is not automatically stationary. These qualifications matter especially for HE.

## 2. A local hierarchy and a branch comparison theorem

For odd $p$, direct spectral insertion gives

$$
m_p=\frac1{2N}\sum_\alpha
\left\langle[X_{-q}^\alpha,\operatorname{ad}_H^p X_q^\alpha]\right\rangle,
\qquad \operatorname{ad}_H O=[H,O].
\tag{1}
$$

In each nested commutator only bonds touching the existing support contribute. Starting at $i$, at step $j$ there are at most $j$ sites in a single term, and the total coupling strength touching them is at most $jg$ with $g=6(J_1+J_2)$. For spin one-half, $\mathbf S_i\cdot\mathbf S_j$ is half a swap minus a constant, so one commutator costs at most $J_b$ times the preceding norm. The initial norm is $1/2$. At the final commutator at most $p+1$ sites can contribute per term, each costing a factor at most one. Thus (1) is an average of operators supported on balls of radius $p$ in the interaction graph, each bounded by

$$
C_p=\frac34(p+1)!\,g^p .
$$

If $D_p$ is the trace norm of the difference of the two translation-averaged density matrices on that ball, then

$$
|m_p^{\rm HE}-m_p^{\rm LE}|\le C_p D_p .
\tag{2}
$$

The test works for compatible tori once the ball embeds, or up to a vanishing boundary fraction in the bulk limit. For momenta converging to $q$, continuity of the finitely many local phases gives an additional $o(1)$ for fixed $p$.

Set $d\rho=\omega\,d\mu_q$ on nonnegative frequencies. Even moments of $\rho$ are exactly the local $m_{2j+1}$. From the factorial estimate, $\int\cosh(s\omega)\,d\rho$ is uniformly bounded for $0<s<1/g$ by the convergent Taylor series. Thus the measures are tight, moments pass to weak limits, and the even moments determine any limiting $\rho$. Indeed its symmetric extension to the line has an analytic Fourier transform on a strip and all derivatives at zero are fixed. If $D_p\to0$ for each fixed $p$, the two measures therefore have identical subsequential limits along any common convergent subsequence. Dividing by $\omega$ on supports bounded away from zero proves the stated comparison, for instance for continuous test functions supported in $(0,\infty)$ or intervals with no endpoint atoms.

In particular a fixed gapped LE spectrum and HE continuum reaching arbitrarily low **positive** frequencies cannot coexist as merely locally indistinguishable sectors. The theorem allows different finite-size peaks with disappearing weight. It says nothing about an elastic line. Collapsing finite-size levels can even leave a limiting atom in $\rho$ at zero if their unweighted intensity diverges.

### A convergent lower-edge diagnostic

In a given limiting branch with nonzero $\rho$, put

$$
O_{ij}=m_{2i+2j+1},\qquad T_{ij}=m_{2i+2j+3},\qquad
b_d^2=\inf_{v^\top O v>0}\frac{v^\top T v}{v^\top O v},\qquad 0\le i,j<d.
$$

These use local commutators only through order $4d-1$. Then

$$
b_d\downarrow\inf\operatorname{supp}\rho .
\tag{3}
$$

Each quotient averages $\omega^2$ with weight $|P(\omega^2)|^2\,d\rho$ for a degree below $d$ polynomial. To prove convergence, polynomials in $\omega^2$ are dense in $L^2((1+\omega^2)d\rho)$ on the half line. If a function is orthogonal to them, multiply the measure in that space by this function and extend symmetrically. The resulting finite signed measure has an exponential moment by Cauchy-Schwarz, and every moment vanishes, forcing it to vanish by the same analytic Fourier argument. Density follows. Approximate an indicator on a small neighborhood of the support edge in that norm to prove (3).

At a trial gap $\Delta$, any negative direction of $T-\Delta^2 O$ excludes a gap at least $\Delta$ in this weighted spectrum. At finite $d$ a positive matrix is inconclusive. This supplies a test from finite patches that can be extrapolated at fixed order before increasing the order. It avoids assigning a gap to the maximum of a broadened peak.

## 3. Exact first moments and the meaning of M suppression

Let $e_1,e_2$ be the bond energies per site of the two shells, including couplings, and $e=e_1+e_2$. Expanding (1) for $p=1$ with the spin commutation relations gives per bond

$$
m_1(q)=-\frac2N\sum_{b=ij} J_b
(1-\cos(q\cdot(r_i-r_j)))\langle\mathbf S_i\cdot\mathbf S_j\rangle .
$$

Indeed the inner commutator for one spin component is proportional to the difference of the two phases times the corresponding spin cross product. The outer commutator selects the other two spin components, and summing counts each component twice. At K the nearest cosines are $-1/2$ and next-nearest cosines are one. For each bond of either shell, averaging over the three M points gives $-1/3$. Thus

$$
m_1(K)=-3e_1,\qquad
\overline{m_1(M)}=-\frac83 e .
\tag{4}
$$

If the two branches approach the same negative energy density, their M-star first moments agree at a strictly positive value, regardless of the redistribution of intensity. One M point on a cylinder need not obey the star average. With nonnegative spectra, the third-moment bound prevents escape of all of this first moment to infinite energy. More precisely, for $0<a<b$,

$$
\mu_q([a,b])\ge
\max\left(0,\frac{m_1-a m_0-m_3/b^2}{b}\right).
\tag{5}
$$

Split the first moment into three intervals to get (5). It also holds with star-averaged data. Thus if the LE star intensity $m_0$ remains bounded, some fixed finite positive-frequency window must retain weight. This permits a weak continuum and suppressed **low**-energy peaks. It excludes suppression of the entire M star at all fixed positive energies under that boundedness hypothesis.

For finite singlet tori without elastic weight, the visible triplet gap satisfies $\Delta(q)\le m_1(q)/m_0(q)$. Hence a positive limiting $m_0(K)/N$ forces at least an $O(1/N)$ upper bound on the K gap by (4). The converse fails as a deduction from these moments. Gap closure alone does not establish $120^\circ$ order.

## 4. Commensurate checks at the specified coupling

A translation $(u,v)$ admits K if $2u+v=0\bmod 3$. Even $u,v$ admit all three M points. For example, multiples of the torus spanned by $(2,2),(-2,4)$ give an aspect-preserving family containing the entire star. The code also uses two shape controls of equal area, each containing K and one M exactly.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy, in units $J_1=1$. The calculation builds periodic bonds with image multiplicity, works in total $S^z=0$, checks singlet character by total raising, and compares direct spectral products with the first-moment identity. It evaluates (3) in an orthogonalized squared-energy Krylov basis, and (5) without frequency broadening. Listed bounds are floating-point evaluations.

| Torus translations | Probe | $m_0$ | $m_1$ | $b_6$ | Weight lower bound on $[0.1,2.5]$ |
|---|---|---:|---:|---:|---:|
| $(2,2),(-2,4)$ | K | 1.582 | 1.773 | 1.055 | 0.374 |
| same | each M | 1.170 | 1.478 | 1.172 | 0.284 |
| $(4,1),(-2,4)$ | K | 1.580 | 1.727 | 1.055 | 0.345 |
| same | first M | 0.699 | 1.035 | 1.348 | 0.121 |
| $(3,3),(-3,3)$ | K | 1.259 | 1.578 | 1.119 | 0.213 |
| same | third M | 3.576 | 2.600 | 0.768 | 0.465 |

The two 18-site shapes change the available M intensity by a factor above five. Some short tori also identify periodic images. These are controls for the test and geometry sensitivity. Their exact-ground-state spectra cannot be labeled LE and HE from these data.

## 5. Relation to the open question

[Jiang et al.](https://arxiv.org/pdf/2602.14892) compare the two branch spectra, including cylinders missing some momenta. [The later sector comparison](https://arxiv.org/pdf/2603.08650) questions a purely topological distinction. [Touma, Zhou and Kim](https://arxiv.org/abs/2612.23143) investigate easy-plane anisotropy. [Earlier spectral work](https://arxiv.org/abs/2209.00739) reports gapless signatures but does not supply the two required sequences of branch-local limits. In particular, the two studies report finite-width differences in bond correlations and equal-time structure factors. See Jiang et al., Figs. 1, 5 and S6, and the later comparison at $J_2/J_1=0.125$, Figs. 2–3 and Table I. Without evidence of $D_p\to0$, the comparison theorem does not currently constrain the actual LE and HE branches. No identification of labels across geometries or couplings is assumed. To decide the two gap questions requires branch data or additional estimates controlling those limits and the possible downward transitions of HE.

## 5A. A width test using the measured LE pinning response

Jiang et al. already fit these two moments linearly in $1/W$ in Supplement VII, Fig. S7(c), conclude order is absent or very weak and leave weak order versus a gapped $\mathbb Z_2$ state undecided. The additions here are the rotation constraint and a curvature sensitivity calculation. I have no independent curvature estimate. In particular widths 6 and 9 have different parity and could have different corrections. The branch bounds in Section 5B do not use this interpolation.

I use [Jiang et al., Supplement VII and Fig. S7(a–c)](https://arxiv.org/pdf/2602.14892#page=17), specifically the **LE** branch at $J_2/J_1=0.12$. For width $W=6,9$ and length $2W$ the two ends have in-phase three-sublattice pinning with fields $(0.5,-0.25,-0.25)$ in units $J_1=1$. Let $m_W$ be the reported central magnitude of the local longitudinal moment after extrapolation in truncation error, averaged over XC and YC as in panel (c). I interpret the magnitude as that of the expectation value, since the operator absolute value of $S^z$ is identically $1/2$. These are graphical readings, not raw DMRG data. I use representative values 0.0215 and 0.0149, and vary them over illustrative reading windows $[0.0213,0.0217]$ and $[0.0144,0.0154]$. These are sensitivity ranges. They are not estimates of systematic DMRG errors.

### An exact rotation constraint

For each geometry use the corresponding pinning convention $H_{\rm pin}=H-\sum h_i S_i^z$, absorbing the overall sign in $h_i$. Take $A_z$ to be the weighted central spin average with coefficients chosen to extract the measured pattern, e.g. multiply each spin by the sign of its local expectation before averaging. Freeze those signs for all rotations. Write $A_x$ for the same combination of transverse spins, and $B_x=\sum h_i S_i^x$ on the edges. Rotating the pinning field through angle $\theta$ about $y$ rotates the entire LE state, by exact covariance of the exchange Hamiltonian. Hence the derivative of $\langle A_x\rangle$ along this rotated branch at zero is its initial $\langle A_z\rangle$. The derivative of $\langle B_x\rangle$ is $\sum h_i\langle S_i^z\rangle\le W/3$ because there are two edges of $W$ spins with the stated pattern.

For a nondegenerate pinned ground state denote the static susceptibility to $-sD$ by
$$
 \chi_{CD}=2\operatorname{Re}\sum_{n\ne0}
 \frac{\langle0|C|n\rangle\langle n|D|0\rangle}{E_n-E_0}.
$$
First-order perturbation theory makes the two derivatives $\chi_{A_xB_x}$ and $\chi_{B_xB_x}$. The positive quadratic form and Cauchy–Schwarz, also valid after averaging over the two geometries, require
$$
 \overline{\chi_{A_xA_x}}\ \ge\ \frac{3m_W^2}{W},\qquad
 \overline{\chi_{A_xB_x}}=m_W .                                           \tag{6}
$$
Here the bar averages the two response measurements, each with its own central operator. For width six this gives a central transverse susceptibility floor about $2.31\times10^{-4}$, or at least $2.26\times10^{-4}$ across the illustrative range. At width nine the analogous numbers are $7.40\times10^{-5}$ and $6.91\times10^{-5}$, in units $1/J_1$. These are requirements on a ground-state interpretation of the reported pinning data. They are not direct measurements of a susceptibility. The rotation identity applies to the rotated variational state as well. The positive spectral sum does require the additional stationarity and gap-sign assumptions. No such assumptions on HE were made.

The following cancellation uses the full signed cross spectrum. It need not hold after an energy cutoff. Since the center and both edges are disjoint, for each geometry the purely local odd commutator with one $H_{\rm pin}$ vanishes if no direct interaction links their supports. More generally, with interaction-graph distance $d$ every odd $p<d$ gives zero in (1) with $X_q,X_{-q}$ replaced by $B_x,A_x$ and the symmetrized normalization for a cross measure. This follows by disjoint support. Thus the nonzero inverse moment in (6) coexists with exact cancellations in the low positive odd moments of this signed spectrum. The response cannot in general be inferred by treating cross intensities as positive.

### How much curvature can erase the extrapolated order?

Suppose the same protocol has a smooth size envelope $m_W=f(1/W)$ with $\sup_{[0,1/6]}|f''|\le B$. This assumption must be checked by additional sizes. A two-point extrapolation and its exact remainder give
$$
 |f(0)-(3m_9-2m_6)|\le B/108.
$$
This follows from the product of the distances $1/6$ and $1/9$ divided by two. For the representative readings the intercept is $0.0017$. Vanishing limiting response requires $B\ge0.1836$ at those readings. The quadratic $f(x)=a x-0.0918 x^2$ through both points with $f(0)=0$ attains this threshold, so the constraint is sharp. The selected reading windows alone allow the linear intercept to range from $-0.0002$ to $0.0036$. Thus even before estimating curvature the sign of a small extrapolation is not robust to these variations.

There is a further test on a commensurate width. The same interpolation remainder at $1/12$ gives
$$
 |m_{12}-(1.5m_9-0.5m_6)|\le B/864 .
$$
At the representative readings the linear continuation predicts $0.01160$, and the zero-intercept quadratic predicts $0.0113875$. Distinguishing those two continuations from width 12 alone requires controlling uncertainties well below their separation $0.0002125$, including the errors in both input moments. Even that separation only tests those two envelopes. These are constraints on the published LE order diagnostic under the stated assumptions. They do not prove spontaneous order or a momentum-resolved triplet gap.

[Arithmetic](pinning.py) · [Output](pinning_output.txt). The script uses the graph readings above. It performs no new DMRG runs.

## 5B. Spectral windows on the measured branches

Use [Fig. 3(d,f,g,h), Eq. (2), note 74 and Supplement I](https://arxiv.org/pdf/2602.14892#page=5). The finite probe is the spin sum on the central $W\times W$ patch of an XC$W$-24 cylinder with the specified plane-wave phases. Use the paper's per-site normalization and its M average. For a stationary branch the patch has a **nonnegative measure on the entire real line**, even when some transitions go down in energy. Symmetry averages preserve positivity. The plotted response for broadening $\eta=0.1$ should approximate

$
S(x)=\int K_\eta(x-u)\,d\mu(u),\qquad
K_\eta(v)=\frac{\eta}{\pi(v^2+\eta^2)}.
$

This adapts the window test (5) to resolvent data. For $0<c<b$ there is a direct certificate

$
\mu\big((c/2,(b+c)/2)\big)\ \ge\
\pi\eta\, [S(c)-S(0)-S(b)]_+ . \tag{7}
$

To the left of the interval, the zero-frequency kernel dominates the central one. To the right, the kernel at $b$ dominates it. Inside the interval the difference of the three kernels is at most $1/(\pi\eta)$. Integration proves (7). Thus even a downward line broadened into the positive-frequency range cannot by itself generate a positive certificate. With a singlet reference, any certified weight is triplet weight.

I read the marker centers against the ticks in Fig. 3, in units $J_1=1$. The triples are in the order $0,c,b$. The column $r$ gives a sensitivity allowance per ordinate. The floors below use worst-case shifts within those boxes, decreasing the contrast by $3r$. They are **conditional on the exact broadened values being in the boxes**. The boxes are deliberately wider than a typical marker-center reading uncertainty and do not certify DMRG convergence.

| panel and branch | probe | $c,b$ | $S(0),S(c),S(b)$ | $r$ | open window | weight floor rounded down |
|---|---|---|---|---:|---|---:|
| d, LE XC6 | K | 0.4, 0.6 | 0.20, 2.95, 1.75 | 0.12 | (0.20, 0.50) | 0.2010 |
| f, LE XC9 | K | 0.2, 0.4 | 0.35, 3.05, 1.62 | 0.12 | (0.10, 0.30) | 0.2261 |
| g, HE XC6 | M | 0.4, 1.4 | 0.14, 0.67, 0.22 | 0.07 | (0.20, 0.90) | 0.0314 |
| h, HE XC8 | M | 0.3, 0.6 | 0.04, 0.86, 0.31 | 0.07 | (0.15, 0.45) | 0.0942 |

For any additional uniform DMRG or normalization error $s$ subtract $3\pi\eta s$ from each floor before rounding and clip at zero. The HE XC6 floor is the most fragile, disappearing with an additional 0.0334 error per ordinate. A common positive rescaling simply rescales the masses and leaves the positive-window conclusions unchanged. These constraints can be checked with the [authors' data archive](https://doi.org/10.5281/zenodo.18535976). I used the published curves. [Arithmetic](branch.py) · [Output](branch_output.txt). Run `python -B -I branch.py`.

This tests parts (a) and (b) without identifying a peak with an eigenvalue. I excluded the shifted K point of XC8, the shifted HE probe on XC9 and the inaccessible M on XC9. A positive averaged M certificate applies to at least one contributing momentum. Even with a commensurate phase the spatial window mixes momenta, particularly along the finite axis. Thus the upper endpoints bound the **visible positive edge of the patch spectrum**. They give no lower bound on that edge, no ordering of the true gaps across widths and no extrapolation to a fixed momentum of the infinite plane. The LE pinning extrapolation is independent of these statements.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.

