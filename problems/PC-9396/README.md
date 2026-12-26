# PC-9396 · An exchange sum rule and a finite-rate test for directional spin diffusion

**Conditional result.** For an ideal triangular layer with exchange ratio 0.7 the initial current-weight ratio is only 1.694 at infinite temperature. I bound the frequency scale on which an anisotropy of ten thousand could emerge in that model. I then exhibit a chain-correlated noise mechanism producing that anisotropy in the full interacting current resolvent, with rigorous lower and upper bounds at finite rates. The rates needed for this example are very large. This does not establish the microscopic mechanism of the measured solid.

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

## A microscopic noise model with finite-rate bounds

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

For $u=10$ in row-exchange units, the upper test makes $v\gtrsim73487$ necessary for a ratio at least ten thousand in the dc limit. The lower test makes $v=75000$ sufficient. Thus the mechanism works mathematically but requires a severe hierarchy. The spatially uncorrelated dephasing case $v=0$ at that $u$ is excluded by the upper bound. A useful test for this explanation would measure relative dephasing within and between diagonal rows. The assumptions of white fields and strong common-mode correlations are independent inputs.

## Scope and checks

No ordering temperature is calculated, no evidence is asserted for such noise in the material, and equality of the current coefficient to the fitted diffusion rate is conditional on a hydrodynamic interpretation. This example quantifies a possible filter and its cost. A low-temperature equilibrium mechanism for the reported rates, axis and absence of order remains open.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) separately computes the Pauli moments and checks the two variational bounds using an occupation-basis sparse resolvent on a nine-site torus in a fixed sector. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
