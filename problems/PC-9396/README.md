# PC-9396 · A finite-temperature spectral-weight bound for clean triangular layers

**Partial result.** A variational chirality rotation bounds the clean thermodynamic transverse current sum rule from below. At 1.5 K for the parameters below this gives $W_x/W_y<7220$, excluding a conductivity ratio of $10^4$ from spectral masses alone with identical normalized line shapes. The finite-resolution bound is much looser. [Oshima et al.](https://arxiv.org/pdf/2410.20076) already report failure of the two-dimensional diffusion fit and $D_\parallel/D_\perp>10^4$. This already excludes the illustrative rate ratio 0.49, which gives $D_x/D_y\simeq1.69$. I withdraw my independent field-shape rejection. The clusters cannot be extrapolated. Added noise serves only as a mathematical illustration.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009396/) · [Oshima et al., Fig. 3 and discussion](https://arxiv.org/pdf/2410.20076) · [Kenny, Jacko and Powell, scalene model](https://arxiv.org/abs/2104.02277). The experiment associates the easy axis with the diagonal dimer direction and infers a lower limit from a muon-relaxation fit. Exchange estimates and even the assignment of the strongest bond vary between electronic models. We designate the reported easy direction as the row direction. The real lattice metrics and fitted hopping rates need not equal the Cartesian conductivity convention used below.

## What the bare exchanges can do immediately

Set the row exchange, bond length and $\hbar$ to one. On a periodic equilateral triangular layer with $N$ sites take bonds once in the directions
$$
 b_0=(1,0),\qquad b_\pm=(\pm 1/2,\sqrt3/2),\qquad J_0=1,\quad J_\pm=r=0.7 .
$$
Use spin one half, $H=\sum_{ij}J_{ij}\mathbf S_i\cdot\mathbf S_j$. Let $I_x,I_y$ be the currents obtained by weighting $J_{ij}(S_i^x S_j^y-S_i^y S_j^x)$ by the two displacement components. $I_0$ includes row bonds alone. A common sign of the currents has no effect. Define $(A,B)=2^{-N}\operatorname{Tr} A^\dagger B/N$, $L=[H,\cdot]$, $A_i=(I_i,I_i)$, $\Omega_i^2=(LI_i,LI_i)/A_i$.

Pauli orthogonality gives
$$
 (A_x,A_y,A_0)=\tfrac18(1+r^2/2,\,3r^2/2,\,1).
$$
Off-bond cross terms vanish, regardless of the signs of the three exchanges. In particular if a common static susceptibility relates diffusion and conductivity and both zero-frequency integrals exist and are positive, a conductivity ratio $10^4$ requires a ratio of normalized current integral times of at least $10^4 A_y/A_x=5903.61$.

The Abel integral of the isolated-layer current autocorrelation is
$$
 K_i(\eta)=\operatorname{Re}(I_i,(\eta+iL)^{-1}I_i),\qquad \eta>0 .
$$
By spectral averaging and convexity of $z\mapsto(\eta^2+z)^{-1}$,
$$
 \frac{\eta A_i}{\eta^2+\Omega_i^2}\le K_i(\eta)\le A_i/\eta,\qquad
 \frac{K_x}{K_y}\le\frac{A_x}{A_y}(1+\Omega_y^2/\eta^2).
$$
The exact local enumeration below gives $\Omega_y^2=2.225$, $\Omega_0^2=1.970$. The target thus requires $\eta\le0.01942$, i.e. a Laplace time of at least 51.5 inverse row exchanges. This does not exclude anisotropy in the dc limit. An Abel frequency is not a probe's real Larmor frequency.

**Enumeration rule.** Represent a tensor Pauli by $X^p Z^q$ on bit masks, $Y=iXZ$. For each ordered overlapping pair of Hamiltonian and current words multiply their coefficients by $(-1)^{q\cdot p'}-(-1)^{q'\cdot p}$ and collect at $(p+p',q+q')$ modulo two. Sum squared moduli *after* collection. Each contribution lives on a bond or a pair of adjacent bonds. Same-bond commutators sum to a telescoping site difference. Distinct adjacent bonds give a three-site word with the outer two sites occupied. For a given output triple the two bonds are determined up to the choices within that triple. These local incidences and multiplicities per site agree on periodic tori of side at least five, since no closed walk of length at most four winds. This makes the computation a finite coefficient calculation, without dynamical extrapolation.

There is also a direct expression at general exchange ratio $r>0$. For each center $j$ and unordered neighbor pair $a,b$, take the signed current weights $d_a,d_b$ pointing out of $j$. In $i[H,I]$ the three coefficients of $S_l^z(\mathbf S_m\cdot\mathbf S_n)$ indexed by $l=j,a,b$ on this triple are
$$
 J_{ja}J_{jb}(d_a+d_b,-d_b,-d_a).
$$
This follows from the spin commutators at $j$. Add the vectors from all possible centers after aligning their site labels. The all-$z$ term cancels. Each component of the resulting vector multiplies two orthogonal words with normalized squared trace $1/64$ each. Thus the frequency moment is the sum of squared vector lengths divided by $32NA_i$. Collecting the six neighbor directions gives
$$
 \Omega_0^2=(6r^2+1)/2,\quad \Omega_y^2=(5r^2+2)/2,\quad
 \Omega_x^2=\frac{5r^4-8r^3+22r^2+2}{2(r^2+2)} .
$$
The code checks these polynomials by exact interpolation of the unnormalized degree-four moments, independently of the Pauli computation.

## A thermodynamic bound for the clean exchange layer at finite temperature

Use open parallelograms and the zero-field Gibbs state at inverse temperature $\beta$ in row units. For axis $i$ take $X_i=\sum_j x_{j,i} S_j^z$ and $I_i=i[H,X_i]$ up to sign. Give the gap $E_b-E_a$ the positive mass $(p_a-p_b)|(I_i)_{ab}|^2/[N(E_b-E_a)]$ for each ordered pair with Gibbs probabilities $p_a,p_b$, using continuity at equality. This even Kubo measure includes a factor $\beta$ relative to the normalized imaginary-time average. Its mass $W_i$ and second moment $M_i$ satisfy
$$
 W_i=N^{-1}\langle[X_i,[H,X_i]]\rangle_\beta,\qquad
 M_i=N^{-1}\langle[I_i,[H,I_i]]\rangle_\beta
$$
by inserting energy eigenstates. Rotation symmetry yields $W_i=-(2/3N)\sum_b J_b d_{b,i}^2\langle\mathbf S_{b_1}\cdot\mathbf S_{b_2}\rangle_\beta$ with bond displacement $d_b$. Thus writing $H=H_0+rV$ for row exchange plus both obliques,
$$
 W_y=-r\langle V\rangle_\beta/(2N),\qquad
 W_x=W_y/3-2\langle H_0\rangle_\beta/(3N)\le W_y/3+1/3+o(1).
$$
For the inequality sum the three-spin bound $\mathbf S_1\cdot\mathbf S_2+\mathbf S_2\cdot\mathbf S_3\ge-1$ along rows, obtained by coupling the outer spins first.

**Transverse lower bound.** Set $g_*=3/8-\log(2)/\beta>0$, $B=(3/8)(5+10r)$ and $Y=(rg_*/3)^2/(36B)$. Then $\liminf W_y\ge Y$. Indeed concavity of free energy per site gives $-r\langle V\rangle_\beta/N\ge f(0)-f(r)$. Estimate the difference with periodic boundaries, since changing boundary bonds costs $o(1)$ in free energy density. Take even row length or remove one boundary column at the same cost.

In the decoupled Gibbs state let $g,g_2$ be the dot correlations at distances one and two within a row. Singlet dimers give $f(0)\le-3/8$, so the entropy bound implies $g\le-g_*$. Also $g_2\le1/4$. Label sites so that each $j$ couples to $j-1,j$ above. Rotate sites $A=0,D=1$ of one row and $C=1$ above with generator
$$
 G=(\mathbf S_A\times\mathbf S_D)\cdot\mathbf S_C .
$$
The first derivative from $H_0$ vanishes by stationarity. For oblique bonds,
$$
 r|\langle i[G,V]\rangle_0|=(2r/3)|g|(3/4-g_2)\ge rg_*/3 .
$$
In detail, commuting at $A$ sums upper-row correlations of $C$ with the neighbors of $A$, giving $g_2+g$. At $D$ the opposite sign multiplies $g+3/4$. Contracting the two alternating tensors with $\langle S_A^a S_D^b\rangle_0=g\delta_{ab}/3$ and the analogous upper pair gives the factor $2/3$ times the two dot correlations. Commuting at $C$ leaves one upper spin with zero mean, and bonds to third rows give zero. For $DC$ split the product commutator placing the $C$ commutator in its own term, which still has zero upper-row mean.

Use a grid of these rotations with stride three in both lattice indices, omitting a boundary strip. No bond touches two copies. The energy second derivative per copy is bounded by $B$ at all angles. Indeed $\|G\|=\sqrt3/4$ by the three-spin matrix, each incident exchange has shifted norm $1/2$ before weighting, and there are five row and ten oblique incident bonds counted once. Apply $\|[G,[G,h]]\|\le4\|G\|^2\|h\|$. The initial oblique mean is zero. Choosing the favorable sign and angle $rg_*/(3B)$ on $N/9+o(N)$ copies preserves entropy and lowers the variational free energy per site by at least $(rg_*/3)^2/(18B)+o(1)$. This proves the bound.

**Anisotropy.** For $r=0.7$ and $J/k_B=240$ K the limiting mass ratio is bounded by $1/3+1/(3Y)$, below 7220 at 1.5 K and 7594 at 4.7 K. A dc ratio of $10^4$ at 1.5 K thus requires the ratio of the two conductivities normalized by their respective spectral masses to be at least 1.385. This assumes finite positive dc conductivities and a common susceptibility for the diffusion interpretation. It excludes identical normalized line shapes under that target.

Let $K_i(w,\eta)$ denote integration against $\eta/((\lambda-w)^2+\eta^2)$ with the clean measure above, applying resolution after the closed evolution. A local count gives $M_y\le C_2=2\cdot11\cdot16\cdot2(\sqrt3r/4)^2$. There are at most $2N$ inner current bonds of norm $\sqrt3r/4$, eleven touching exchange bonds of shifted norm at most $1/2$, and sixteen outer current bonds touching the connected union of at most three sites. Each commutator costs a factor two. For $0<r\le1$ Jensen's inequality and evenness give
$$
 \limsup_{N\to\infty}\frac{K_x(w,\eta)}{K_y(w,\eta)}
 \le (1/3+1/(3Y))\left[1+(w^2+C_2/Y)/\eta^2\right].
$$
Indeed the denominator is at least $\eta W_y/(\eta^2+w^2+M_y/W_y)$ and the numerator at most $W_x/\eta$. For $\eta=w/4$ the caps at 1.5 K are about $5.16\times10^{23}$ and $5.16\times10^{17}$ at 0.1 and 100 mT. They do not exclude the experimental ratio or bound the pointwise limit. [Local algebra and constants](clean.py) · [Output](clean_output.txt). Run python -B -I clean.py with NumPy and SciPy.

## A comparison at the measured field scales

As the [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/8886#issuecomment-8100691120) notes, the previous Abel restriction extends to about $6\times10^{11}\ {\rm s}^{-1}$ if $J/k_B=240$ K, above the probes. I use this exchange scale as an illustration, see [the susceptibility fit discussed here](https://arxiv.org/abs/1007.5381). [Oshima et al., Eq. (1) and Fig. 3](https://arxiv.org/pdf/2410.20076) report approximately $B^{-1/2}$ spin relaxation over the range 0.1 to 100 mT below 2 K and a longitudinal rate of order $10^{12}\ {\rm s}^{-1}$. I test that field dependence, which has a normalization-independent endpoint ratio $\sqrt{1000}\simeq31.62$. The endpoints below are reference scales, not a claim of specific measured values at the endpoints.

**Local return test.** Suppose the low-frequency spin dynamics entering the local muon signal is a continuous-time nearest-neighbor diffusion process on the triangular layer, with symmetric rates $k$ per directed row hop and $rk$ per oblique hop in each direction. Here $r$ in this paragraph is a *rate* ratio, distinct from the exchange ratio. Let the scalar-contact relaxation be proportional to the cosine transform of its onsite return probability at $\omega=\gamma_e B$. Assume no field-independent background. Setting $x=\omega/k$, the return transform times $k$ is
$$
 F_r(x)=\frac1\pi\int_0^\pi
 \operatorname{Re}\frac{dq}{
 \sqrt{(a+8r\sin^2(q/4))(a+8r\cos^2(q/4))}},\qquad
 a=4\sin^2(q/2)+ix .
$$
Indeed in reciprocal coordinates the generator has positive decay rate divided by $k$ equal to $2(1-\cos q)+4r(1-\cos(q/2)\cos y)$ after shifting the other reciprocal coordinate by $q/2$. The cosine transform takes the real part of its resolvent. Integrating $1/(c-d\cos y)$ around the circle gives $1/\sqrt{c^2-d^2}$ by the tangent half-angle substitution with the branch continued from positive real $c>d$. This yields the formula. Its row-only limit agrees with the lattice one-dimensional return function.

For $k=10^{12}\ {\rm s}^{-1}$ and $\gamma_e=1.76086\times10^{11}\ {\rm rad\,s}^{-1}{\rm T}^{-1}$, numerical quadrature gives the following ratios relative to 100 mT.

| Oblique/row rate | 0.1 mT | 1 mT | 10 mT |
|---|---:|---:|---:|
| 0 | 31.69 | 10.02 | 3.17 |
| 0.00001 | 28.00 | 10.80 | 3.20 |
| $1/14999.5$ | 15.88 | 9.61 | 3.34 |
| 0.49 | 1.88 | 1.59 | 1.30 |
| 0.70 | 1.86 | 1.57 | 1.29 |

The third line has a Cartesian dc anisotropy of exactly $10^4$, since $(D_x,D_y)=k(1+r/2,3r/2)$ in unit length. Even it suppresses the predicted endpoint ratio by about half for this choice of $k$. The longitudinal scale came from a quasi-one-dimensional fit. With rate ratio 0.49, fitting just the endpoint ratio to $\sqrt{1000}$ gives $k=1.2690552\times10^9\ {\rm s}^{-1}$. An amplitude can then set one endpoint. I have not fitted the whole experimental curve and withdraw the field-shape rejection. The rate ratio is not deduced from the quantum Hamiltonian. The fitted convention for rates, nonlocal coupling form factors, backgrounds and temperature dependence can all change the inference. I do not infer a new experimental lower confidence limit from this test.

**Clean quantum check.** I separately compute a current anisotropy of the isolated Heisenberg model at exchange ratio 0.7 on periodic parallelograms spanned by $n_x b_0,n_y b_+$. There is no added noise. Diagonalize all total-spin-$z$ blocks, using spin inversion for equal partner contributions. In row-exchange units the finite-resolution dissipative current coefficients are proportional to
$$
 \sum_{a,b}
 \frac{e^{-\beta E_a}-e^{-\beta E_b}}{\beta(E_b-E_a)}
 |(I_i)_{ab}|^2\,
 \frac{\eta}{(E_a-E_b-\omega)^2+\eta^2},
$$
with the continuous value $e^{-\beta E_a}$ at equality. This is the Kubo transform (integrate the thermal weight along the imaginary-time interval and Fourier transform with a Lorentzian resolution). The common partition function cancels in the ratio. Use $J/k_B=240$ K, $J/\hbar=240\cdot1.3092034\times10^{11}\ {\rm s}^{-1}$ and $\eta=\omega/4$. Fields set probe frequencies only, with zero-field exchange dynamics. The table gives the **nonelastic** $x/y$ ratios.

| Torus | 1.5 K, 0.1 mT | 1.5 K, 100 mT | 4.7 K, $2\pi$ times 9.1 GHz |
|---|---:|---:|---:|
| $3\times3$ | 6.825 | 6.825 | 6.825 |
| $3\times4$ | 3.416 | 3.416 | 3.416 |
| $4\times3$ | 53.769 | 53.769 | 53.769 |

[Program](probe.py) · [Output](probe_output.txt). I also use $\eta=\omega/2$ and separate the zero-gap contribution, with a check that no numerical gaps lie between $10^{-11}$ and $10^{-9}$. The current norms recover the exact equal-time weights. The near-constant entries reflect probing below the cluster lines. Including the broadened elastic response on $3\times3$ changes the first ratio to about $1.8\times10^{15}$ because the longitudinal zero-frequency term dominates. The two even clusters instead retain the indicated ratios at this precision, but exchanging the short and long directions changes the result by over an order of magnitude. These are diagonal current components, not principal values on a finite sheared torus. They are neither muon relaxation rates nor ESR linewidths. They show specifically why the clean small clusters cannot extrapolate a dc anisotropy, even using frequencies in the correct range.

## A purely mathematical noise illustration

Add independent white longitudinal fields per site of strength $u>0$ and independent common fields per row of strength $v\ge0$. Equivalently specify the dissipative quadratic form by
$$
 D=\tfrac u2\sum_j [S_j^z,[S_j^z,\cdot]]
   +\tfrac v2\sum_c [M_c,[M_c,\cdot]],\qquad M_c=\sum_{j\in c}S_j^z .
$$
All exchanges, including the transverse ones, are retained. A row flip-flop has decay $u$ and an interrow one $u+v$. The uniform identity is stationary. In each fixed magnetization sector the stationary state is unique: a zero mode must commute with every site $S_j^z$ by the real part of the form, then be constant on configurations related by an exchange. These are connected at fixed particle number. The same argument excludes nonzero imaginary eigenvalues. Thus this model has no ordered correlations in its zero-polarization stationary ensemble. Its unital bath does not describe a low-temperature canonical solid.

Put $R=\eta+D$, $z=\eta+u$. Write $K_i$ now for the real resolvent with $R+iL$. Factoring out $R^{1/2}$ and taking the Hermitian part gives
$$
 \operatorname{Re}(R+iL)^{-1}=(R+LR^{-1}L)^{-1}.
$$
Hence $K_i\le (I_i,R^{-1} I_i)$. For any trial operator $B$, Cauchy–Schwarz also gives
$$
 K_i\ge\frac{|(I_i,B)|^2}{(B,RB)+(LB,R^{-1}LB)}.
$$
For $B=I_y$ or $I_0$ the operator $LB$ has zero diagonal in the occupation basis: the only possible diagonal processes reverse a hop on the same bond, giving a weighted sum of site differences that cancels by periodicity for each bond direction. It preserves total magnetization. Every remaining matrix element changes at least two spins and therefore has $R\ge z$ on that matrix unit. The dangerous diagonal kernel never enters this trial cost. With a row trial for $x$ and the full transverse trial for $y$, one obtains
$$
 \boxed{\displaystyle
 \frac{A_0}{A_y}\frac{z+v}{z+\Omega_0^2/z}
 \ \le\ \frac{K_x}{K_y}\ \le\
 \frac{A_0/z+(A_x-A_0)/(z+v)}{A_y}\,(z+v+\Omega_y^2/z).}
$$
These bounds are size independent and pass to any limiting ratio, with volume first and $\eta\downarrow0$ last if desired. Reflection reversing the row coordinate interchanges the two oblique bonds and removes the off-diagonal response. The noise correlations select the row axis.

For $u=10$ in row-exchange units, the upper test makes $v\gtrsim73487$ necessary for a ratio at least ten thousand in the dc limit. The lower test makes $v=75000$ sufficient. Thus the mechanism works mathematically but requires a severe hierarchy. The spatially uncorrelated dephasing case $v=0$ at that $u$ is excluded by the upper bound. In fact the lower bound could certify this ratio only with $v\ge7349u+7350\Omega_0^2/u$, minimized at about $2.1\times10^4$ in exchange units. At the assumed exchange scale this means $\hbar v$ around 0.4 keV or more, compared with the order-eV electronic repulsion used by Oshima et al. This lies far outside a spin-only description. The estimate concerns the cost of this sufficient certificate. I exclude this mechanism from the physical interpretation.

## Scope and checks

No ordering temperature is calculated, no evidence is asserted for such noise in the material, and equality of the current coefficient to the fitted diffusion rate is conditional on a hydrodynamic interpretation. The noise calculation serves only as a bound on an artificial dynamics. A low-temperature equilibrium mechanism for the reported rates, axis and absence of order remains open.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) separately computes the Pauli moments and checks the two variational bounds using an occupation-basis sparse resolvent on a nine-site torus in a fixed sector. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
