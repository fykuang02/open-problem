# PC-3635 · Separating state preparation from transverse hopping

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003635/) · [Osborne et al., Eq. (1) and Fig. S3](https://arxiv.org/pdf/2403.08858)

**Finite-cylinder result.** On $2\times4$ and $3\times4$ open cylinders, the prepared state develops transverse density anticorrelations and loses axial ones. Its axial entropy increases overall, with a much larger change at length three. The two changes of Hamiltonian in the experiment have strongly interacting effects. In a crossed calculation, replacing the preparation at fixed isotropic evolution actually **increases** the best late return, although replacing it at fixed decoupled evolution reduces that return. A symmetric division of the total loss in condensate range assigns approximately 32% and 39% to preparation at lengths two and three respectively. The fractions refer to a specified time window, boundary flux and allocation rule. They are not estimates for infinite length.

### Sector and preparation

Set $\kappa=1$, $m_i=0.19$, $m_f=-0.4$. Use $x=0,\ldots,L-1$, $y$ modulo $W=4$, $N=LW$ and fixed incoming and outgoing axial fluxes $E_x(x,y)=(-1)^{x+y}/2$ on the external links with origins $x=-1,L-1$. Write

$$
 H(m,a)=X+aY+mD,\qquad D=\sum_{x,y}(-1)^{x+y} n_{x,y}.
$$

Here $X,Y$ are the two hopping operators of the question including $-1/2$ and the vertical sign $(-1)^y$. There is no plaquette term. Every configuration is specified by link bits $E+1/2$ because the occupation equals the staggered background plus the divergence. Enumerate columns, rejecting occupations outside $\{0,1\}$. A single internal bit flip between two allowed configurations is exactly the corresponding assisted hop. The dimensions are 450 and 20438. The code tests connectivity of the full hopping graph. The sign on each vertical edge can be absorbed in a diagonal product of $(-1)^{y(E_y+1/2)}$ over vertical links. Hence for every $a>0$ the finite-sector ground state is unique by Perron-Frobenius.

For $a=0$ one must specify the vector in the ground space. Vertical bits are frozen. For one row let $v_x$ be the outgoing minus incoming vertical bit, $u_x$ the axial bit and $p_x=(x+y)\bmod 2$. Enumerate the $2^{L-1}$ words in internal axial bits keeping

$$
 n_x=p_x+u_x-u_{x-1}+v_x\in\{0,1\}.
$$

In each $v$ the row matrix has diagonal $0.19\sum_x(-1)^{x+y}n_x$ and entries $-1/2$ at Hamming distance one. The row minima are simultaneously attainable.

* At $L=2$ each row requires $v=(0,0)$. The two-state minimum is $-\sqrt{0.19^2+1/4}$.
* At $L=3$ each row requires $v=(0,2(y\bmod2)-1,0)$. The three-state path has two equal endpoints of energy $0.19$ for even rows and 0 for odd rows. The center is lower by $0.38$. Its minimum is $-\sqrt{0.19^2+1/2}-0.19(y\bmod2)$.

For completeness the code checks all competing row divergences in $\{-1,0,1\}^L$ by exact leading principal minors. For each nonempty competitor it checks positivity of the row matrix shifted up by $0.50$ at length two, or $0.70,0.90$ for even and odd rows at length three. All entries scaled by 100 are integers. These thresholds are strictly below the magnitudes of the indicated minima.

The minimizing vertical masks, with bit $y$ at weight $2^y$, are therefore $(u,v)$ at length two and $(u,10,v)$ at length three, with $u,v\in\{0,15\}$. Each supports a unique row product. The zero-coupling ground space has dimension four. We use the equal positive superposition of all four, and separately the pinned choice $u=v=15$. Both have the same matter correlations, axial entropy and decoupled quench diagnostics since the free outer masks are independent factors and the axial dynamics is identical in all four copies. They need not have the same dynamics under $a>0$. No adiabatic selection at $0^+$ is assumed.

### What changes in the ground state

Use $C=1/2+\langle D\rangle/N$, $\chi_D=\mathrm{Var}(D)/N$ and mean connected nearest-neighbor density correlations $G_x,G_y$ in the indicated direction. The entropy $S$ is the von Neumann entropy in nats across the cut after column zero, with the crossing links on the left. Both sides determine these fluxes independently by Gauss's law. On the right, work backwards from the fixed right edge. In each crossing sector the wavefunction is a matrix in the left vertical mask and all remaining internal bits. Squaring its singular values and pooling sectors gives the reduced spectrum including the classical sector contribution.

| $L$ | $a$ | $C$ | $\chi_D$ | $G_x$ | $G_y$ | $S/W$ |
|---|---|---|---|---|---|---|
| 2 | 0 | .32239 | .43691 | −.21846 | .00000 | .62866 |
| 2 | .5 | .32295 | .42733 | −.17837 | −.01681 | .62954 |
| 2 | 1 | .37901 | .43270 | −.06860 | −.06860 | .65684 |
| 3 | 0 | .24683 | .31089 | −.11658 | .00000 | .47908 |
| 3 | .5 | .29794 | .37687 | −.10403 | −.01993 | .53223 |
| 3 | 1 | .40131 | .42400 | −.05314 | −.06161 | .64636 |

The [full grid](check_output.txt) includes the gauge-assisted hopping $\langle Y\rangle/N$. The entropy is not monotone on the sampled grid. For example at length three it reaches .65489 per cut link at .75 before dropping slightly at 1.

### Identifiable short-time terms

Prepare the ground vector $g_a$ of $H(m_i,a)$ and evolve with $H(m_f,b)$. The return $F_{ab}$ and condensate obey exact finite-volume identities. Put $\delta m=m_f-m_i$. Since the initial Hamiltonian has zero variance on the preparation,

$$
 -\frac{1}{2N}F_{ab}''(0)
 =\frac1N\mathrm{Var}_{g_a}(\delta mD+(b-a)Y).
$$

On the matched diagonal this reduces to $(\delta m)^2\chi_D$. Also

$$
 C_{aa}''(0)=4\delta m\langle X+aY\rangle_{g_a}/N.
$$

Indeed the initial Hamiltonian drops out of the outer commutator in expectation, and $[D,[X+aY,D]]=-4(X+aY)$ because every hop changes $D$ by two in magnitude. Even the leading decay of the matched fidelity can therefore be checked from a static susceptibility-like fluctuation. It barely changes at length two (.15209 to .15062 for the return coefficient per site) but increases at length three (.10822 to .14759).

### Crossed finite-time experiment

Measure $R=\max C-\min C$ and $B=\max F$ over $t=3,3.1,\ldots,12$, skipping the initial departure. The maximum fidelity is relative to the preparation used for that row.

| $L$ | $a$ | $b$ | $R$ | $B$ | $S(12)/W$ |
|---|---|---|---|---|---|
| 2 | 0 | 0 | .67213 | .999951 | .11442 |
| 2 | 1 | 0 | .31967 | .373694 | .69739 |
| 2 | 0 | 1 | .13349 | .357493 | .84623 |
| 2 | 1 | 1 | .14107 | .421346 | .77279 |
| 3 | 0 | 0 | .40697 | .999998 | .52189 |
| 3 | 1 | 0 | .15065 | .083748 | .97363 |
| 3 | 0 | 1 | .08055 | .038966 | 1.00193 |
| 3 | 1 | 1 | .08297 | .267094 | .79989 |

For any diagnostic $Q$, the two preparation contrasts are $Q_{10}-Q_{00}$ and $Q_{11}-Q_{01}$. Average them for a symmetric preparation contribution, and average $Q_{01}-Q_{00}$ and $Q_{11}-Q_{10}$ for evolution. They sum to $Q_{11}-Q_{00}$. The interaction $Q_{11}+Q_{00}-Q_{10}-Q_{01}$ measures the difference between orders of replacement.

| $L$ | diagnostic | preparation | evolution | interaction |
|---|---|---|---|---|
| 2 | range | −.17244 | −.35862 | +.36003 |
| 3 | range | −.12695 | −.19705 | +.25874 |
| 2 | return | −.28120 | −.29740 | +.69011 |
| 3 | return | −.34406 | −.38884 | +1.14438 |

For example at length three the preparation change alone reduces the return by .91625 under decoupled evolution but increases it by .22813 under isotropic evolution. At length two the pinned preparation gives $B_{01}=.179645$ and changes the symmetric preparation contribution to the return from $-.28120$ to $-.19228$. The pinned preparation shares of the range loss are about 34% and 39%. The sizable interaction makes a unique mechanism fraction untenable. The matched range and return both increase from .75 to 1 on these short cylinders, so the net trend is not a monotonicity result either.

### Reproduction and limits

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The calculation uses sparse lowest eigenpairs with checked residuals and exponential action on the whole sector, without MPS truncation. The time-grid statistics are numerical. The cylinders are shorter than the 16-column return calculation and infinite-cylinder local probes in Fig. S3. A controlled length extrapolation and an identification of the preparation mechanism at those lengths remain open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
