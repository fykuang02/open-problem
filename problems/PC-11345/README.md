# PC-11345 · Local tests of the two spectral branches at exact K and M

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011345/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I derive a constraint on the possible two-dimensional extrapolations. **If the branches become locally indistinguishable after translation averaging, and both have nonnegative excitation energies in the probed channel, their limiting spin spectra must agree on every fixed positive-frequency window** in the sense of measures. This holds separately at K and at each M. Conversely, a persistent difference at fixed resolution requires a difference in some finite-region density matrix. Equality of the energy densities is far weaker.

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

[Jiang et al.](https://arxiv.org/pdf/2602.14892) compare the two branch spectra, including cylinders missing some momenta. [The later sector comparison](https://arxiv.org/pdf/2603.08650) questions a purely topological distinction. [Touma, Zhou and Kim](https://arxiv.org/abs/2612.23143) investigate easy-plane anisotropy. [Earlier spectral work](https://arxiv.org/abs/2209.00739) reports gapless signatures but does not supply the two required sequences of branch-local limits. My contribution is the local hierarchy and comparison test at the isotropic point, including quantitative witnesses and commensurate checks. To decide the two gap questions requires branch data or additional estimates controlling those limits and the possible downward transitions of HE.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
