# Hearing two unknown curvature-radius frequencies of a convex planar drum

**Result.** Partial answer to [PC-8245](https://openrsi.foundation/openrsi-physics/commons/p/PC-008245/). For each finite $M\ge3$ there is an $\epsilon_M>0$ with the following property. Consider smooth strictly convex drums of positive curvature whose radius of curvature in normal angle, divided by its mean, has at most two positive Fourier frequencies, both at most $M$. If the normalized radius of one drum differs from one by at most $\epsilon_M$ in sup norm, its Dirichlet spectrum determines it in this class up to rigid motion and reflection. The two frequencies are unknown. One may divide the other, and there is no lower bound on the weaker amplitude. In particular, one can distinguish a drum with frequencies 2 and 4 from one with frequencies 2 and 6, even when their small harmonics have different orders of magnitude.

For a fixed prescribed pair, area, perimeter and two curvature heat invariants suffice locally. Allowing unknown pairs requires separating possible resonances at a disappearing harmonic. We use one wave invariant for that separation.

## 1. Spectral inputs

Normalize the perimeter to $2\pi$ and put $r=1+p$ for the radius in normal angle $\theta$, so $ds=r\,d\theta$. Denote angular mean by brackets. Write
$$
 p=\sum_{j=2}^M(z_j e^{ij\theta}+\overline z_j e^{-ij\theta}),\qquad A_j=|z_j|^2 .
$$
The first harmonic vanishes by closure. The support function $h$ satisfies $h+h''=r$, so the area formula $\frac12\int h r\,d\theta$ gives the exact spectral datum
$$
 D=\frac{1-|\Omega|/\pi}{2}=\sum_{j=2}^M \frac{A_j}{j^2-1}.
$$
In particular if one drum approaches the disk, every isospectral drum in this class also approaches it in every fixed smooth norm. Here the frequency cutoff is essential.

Besides area and perimeter use these data.

* $H_2=\langle r^{-1}\rangle$ and $H_3=\langle r^{-2}\rangle$ come from the integrals of curvature squared and cubed against arclength. See [Vassilevich, (5.32) and (5.33)](https://arxiv.org/pdf/hep-th/0306138#page=51). In the flat planar Dirichlet case the relevant factors are $-7+10$ and $(40-264+320)/21$ respectively. The total derivative integrates to zero.
* Use the next two half-integer heat coefficients, denoted here by $B_1,B_2$ according to the highest curvature derivative. By [Melrose, §13, (13.2)–(13.3)](https://math.mit.edu/~rbm/papers/anulec/anulec.pdf#page=12), each is a nonzero constant times $\int|\partial_s^\ell \kappa|^2\,ds$ plus integrals of polynomials in derivatives of orders at most $\ell-1$, for $\ell=1,2$. We use only this leading-derivative property. Their quadratic parts at the disk are therefore $\sum P_\ell(j^2)A_j$ for polynomials $P_\ell$ of exact degree $\ell$. Indeed $\partial_s=r^{-1}\partial_\theta$, $\kappa=r^{-1}$, and the linearized highest derivative is $-\partial_\theta^\ell p$. In a lower term a quadratic contribution has at most $2(\ell-1)$ differentiations in total. Integration pairs opposite frequencies.
* $W=\langle r^{1/3}\rangle$ is the normalized integral of $\kappa^{2/3}$ against arclength. We use the Marvizi–Melrose theorem as stated in [Vig, introduction and §3.4](https://arxiv.org/pdf/2310.05426#page=21) and the first coefficient formula in [Sorrentino, Theorem 1](https://arxiv.org/pdf/1309.1008#page=9). Vig, Definition 3.19 and the discussion on p. 21, gives the spectral conclusion under noncoincidence and records a $C^1$-open neighborhood of disks satisfying this hypothesis. It applies here to both drums. Indeed the finite cutoff and the formula for $D$ give uniform convergence of the radii to one, hence $C^1$ convergence of the boundary parametrizations after translation by integrating $r(\theta)(-\sin\theta,\cos\theta)$. We may shrink the neighborhood once for the fixed cutoff.

## 2. Analytic coordinates, including the phase

For two allowed frequencies $m<n$ set $g=\gcd(m,n)$, $u=n/g$, $v=m/g$, $L=u+v\ge3$, and
$$
 C=z_m^u\overline z_n^v+\overline z_m^u z_n^v .
$$
The triple $(A_m,A_n,C)$ determines the coefficients modulo rotation and reflection. With both amplitudes positive, $C$ determines the cosine of the primitive relative phase $u\arg z_m-v\arg z_n$. Equal phases modulo $2\pi$ differ by a common rotation since $(u,v)$ is primitive. Reflection handles the opposite sign. If either amplitude is zero, a rotation suffices. The support function equation leaves only translation undetermined.

Each of the data in §1 is analytic near zero as a function of these three real variables, even on an ambient open neighborhood of the physical triples. To see this, expand the integrands, whose denominators are powers of $1+p$. A monomial surviving rotation averaging has exponent differences $(ku,-kv)$ for an integer $k$. Strip off powers of the squared amplitudes. Reflection pairs what remains into
$S_k=Z^k+\overline Z^k$, $Z=z_m^u\overline z_n^v$, with $k\ge0$. These obey
$$
 S_0=2,\qquad S_1=C,\qquad S_k=C S_{k-1}-A_m^u A_n^v S_{k-2}.
$$
The sum of absolute coefficients grows at most exponentially in $k$, while weighted degree is preserved with weights $(2,2,L)$. Convergence follows on a smaller polydisk from the absolutely convergent Taylor series in the original modes. At a single nonzero frequency the data depend analytically on its squared amplitude alone. Restrictions obtained by setting the other amplitudes and $C$ to zero coincide for all choices of the second frequency.

The coefficient of $C$ in the expansion of $\langle p^L\rangle$ is $\binom L u$. Define
$$
 T=H_3-1-3(H_2-1),\qquad U=W-1+(H_2-1)/9 .
$$
Both have zero first derivatives in all squared amplitudes at zero. Their derivatives in $C$ are
$$
 (T_C,U_C)=(-1)^L\binom L u\,(L-2,\ 1/9-d_L),\qquad
 d_j=(-1)^{j+1}\binom{1/3}{j},\quad j\ge2.
$$
Here the $H_2$ derivative in each squared amplitude is 2. Thus $D,H_2,T$ have an invertible derivative in $(A_m,A_n,C)$ for every fixed pair. This proves the fixed-pair assertion by the inverse function theorem, even at zero amplitudes in the extended variables.

For later use $d_2=1/9$ and $d_{j+1}/d_j=(j-1/3)/(j+1)$. The positive differences $d_j-d_{j+1}=4d_j/[3(j+1)]$ are strictly decreasing. It follows by averaging these differences that $(1/9-d_L)/(L-2)$ decreases strictly with $L$. Phase columns for distinct primitive degrees are therefore independent in the two rows $T,U$.

## 3. Unknown frequencies

Suppose there is a sequence of noncongruent isospectral pairs tending to the disk. Pass to fixed actual supports $S_1,S_2$ using the cutoff. If their union has at most two elements, the fixed-pair proof applies. Otherwise the union has size three or four, and they share at most one frequency. Write $\Delta_j=A_{j,1}-A_{j,2}$ for the differences and
$$
 t=\sum_j|\Delta_j|+|C_1|+|C_2|,
$$
taking $C_i=0$ for singleton supports. Then $t>0$. In each analytic expression subtract its restriction to the common support. For the two restrictions, the difference is its first derivative at zero times the common amplitude difference plus $o(t)$. Every exclusive squared amplitude is at most $t$, so the remaining terms equal their own linearizations up to $o(t)$. This argument avoids an error estimate in terms of the common amplitude alone, which could be much larger than $t$.

If the supports are disjoint then both phase coordinates are $o(t)$ since $L\ge3$. If there is a common frequency $j$, a phase coordinate is $o(t)$ whenever the exclusive amplitude $|z_k|$ occurs to exponent at least two, because another positive power tends to zero. The only possible exceptions are $k=qj$ with $q$ an integer at least two. Their degrees are $q+1$. If there are two exceptions they have distinct degrees since the exclusive frequencies differ. Equality of $T,U$ and the phase-column independence show that all exceptional coordinates are $o(t)$ as well.

Consequently the four amplitude rows $D,H_2,B_1,B_2$ give
$$
 \sum_j \Delta_j(1/(j^2-1),1,j^2,j^4)=o(t)
$$
after invertible row operations. Any at most four columns are independent. Multiply columns by $j^2-1$ and change the polynomial basis to obtain a Vandermonde matrix. This forces all $\Delta_j=o(t)$, a contradiction. The disk itself is already determined by $D=0$. This proves the result for some neighborhood depending on $M$.

## Context, checks and limitations

The comparison class is smooth and permits nontrivial relative phases. The argument uses different data from the polygon rigidity problem in [Enciso and Gómez-Serrano's spectral determination paper](https://arxiv.org/abs/1709.05960). The [nonconvex examples](https://arxiv.org/abs/1005.1839) lie outside the class. The restriction to a finite range of frequencies is genuine in the proof. We neither rule out isospectral drums outside the class nor give a uniform neighborhood for unbounded frequencies.

Run `python -B -I check.py` with the Python standard library for exact checks of the resonant coefficients, strict secant ordering and amplitude matrices. [Output](output.txt) and [work log](log.md). No official checker is supplied.
