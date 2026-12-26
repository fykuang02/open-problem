# PC-4420 · A momentum test of the gapped alternative for the real five-color Haagerup–Izumi chain

**Results.** In the standard description of a gapped phase by a finite vacuum module, the neutral low-energy band must contain **equal numbers of both noninvertible eigenvalues at each momentum**. For rings of length coprime to five there is a more restrictive joint momentum and charge counting rule. I derive these tests for the specified fusion ring, including disconnected modules and translation breaking.

On the real transparent chain with the negative sign, I computed the symmetry-resolved short-ring spectra. The two tests, applied to these spectra as finite-size diagnostics, would require at least **60 states at length six and 78 at length nine** to interpret a low-energy prefix as a complete vacuum band. In particular, simply taking the ground state and two modes at momenta $\pm2\pi/3$ cannot work. The entropy and gap slopes over these sizes agree approximately with the short-chain estimate near three and dynamical exponent near one. Strong finite-size effects are visible even in the entropy profile on one ring. I do not decide the infinite-size gap, conformal invariance or the limiting central charge.

## 1. Gapped-phase test

Let $P$ denote the line for $a$, $R$ the line for $\rho$, and $U$ right translation. The line algebra has
$$
 P^5=I,\quad PR=RP^{-1},\qquad
 R^2=I+\sum_{i=0}^4 P^i R,\qquad [U,P]=[U,R]=0 .
$$
On the $P=1$ subspace the two possibilities for $R$ are
$$
 d=(5+\sqrt{29})/2 \quad (+),\qquad
 -1/d=(5-\sqrt{29})/2 \quad (-).
$$
On the other charges $R^2=I$ and $R$ exchanges charges $Q$ and $-Q$, where $P$ has eigenvalue $e^{2\pi i Q/5}$. The exact line relations on periodic fusion paths follow by passing a line through the fusion tree and composing two such moves using the pentagon. The finite representation and an independent check appear below.

**Hypothesis for a vacuum band.** In a basis of simple vacua the line action is equivalent to a nonnegative integer matrix representation with $P$ a permutation, $R=R^T$ by self-duality, and $U$ a commuting permutation of the vacua with $U^L=I$. The hypothesis is on a complete low-energy band on commensurate rings. It does not demand that all its levels be exactly degenerate. This is the vacuum multiplicity description from semisimple module categories, with a definite convention for translation and possible overall phases removed. For related three-color gapped phases see [Bottini and Schäfer-Nameki](https://arxiv.org/pdf/2410.19040). I do not assume every integer matrix solution admits the required associativity maps. I also do not prove that any gapped limit of this Hamiltonian must already realize such a band at the measured sizes. An extra background character of translation or charge would have to be accounted for before this comparison.

Take a connected component under $P$ and the edges of $R$. On the normalized orbit sums for $P$, the matrix $B$ of $R$ is real symmetric, nonnegative, irreducible, and obeys $B^2=I+5B$. In the basis of unnormalized orbit sums its entries are integers. The Perron eigenvalue $d$ is simple, so its quadratic conjugate is simple too. There are exactly two orbits. Their sizes $u,v$ belong to $\{1,5\}$. Write
$$
 B=\begin{pmatrix}q&b\\b&5-q\end{pmatrix},\qquad
 b^2=1+q(5-q),\qquad q\in\{0,\ldots,5\}.
$$
The diagonal entries are row sums within each orbit. If the sizes agree, $b$ is a positive integer. If just one orbit moves, all entries of the rectangular block coincide, so $b$ is $\sqrt5$ times a positive integer. Up to exchanging orbits the list is

| Orbit sizes | $q$ for first orbit | $b$ | Component size |
|---|---|---|---|
| $1,1$ | $0$ | $1$ | $2$ |
| $1,5$ | $1$ or $4$ | $\sqrt5$ | $6$ |
| $5,5$ | $0$ | $1$ | $10$ |

For example a diagonal block on a moving orbit has entries $h_{i+j\bmod5}$ by $PR=RP^{-1}$. In the size-six case its row sum $w$ is $1$ or $4$, and squaring gives $I+(w-1)\mathbf 1\mathbf 1^T$. The squared row norm $w$ forces a single one or a single zero in an otherwise binary row. In the size-ten case the off-diagonal block is a permutation with one entry per row, while the nonzero diagonal block has row sum and squared row norm five, hence all entries are one. These are necessary ring constraints.

**Translation resolution.** Translation permutes connected components in cycles. It cannot swap the two orbit types inside a returning component, because the diagonal row sums differ. On each of the two normalized orbit sums the return map is the identity. Thus a cycle of $r$ components supplies exactly one $+$ and one $-$ in the neutral sector at every $r$th root of unity and nowhere else. This proves the claimed balance at each momentum for all $L$.

If $5\nmid L$, the return map on a moving orbit is also the identity on its individual elements. It commutes with the five-cycle, so is a power of it with order dividing $L/r$. This proves the following full test at those lengths. Let $n_{r,b}$ count cycles of length $r\mid L$ with $b=0,1,2$ moving orbits per component. For a momentum eigenvalue $\zeta=e^{2\pi i m/L}$ the multiplicities in the band satisfy
$$
 N_+(\zeta)=N_-(\zeta)=\sum_{r:\zeta^r=1}\sum_b n_{r,b},\qquad
 N_Q(\zeta)=\sum_{r:\zeta^r=1}\sum_b b\,n_{r,b}\quad(Q\ne0).
$$
Here $N_\pm$ refer only to $P=1$. The band size is $\sum_{r,b} r(2+4b)n_{r,b}$. These conditions are stronger than just excluding a unique symmetric gapped vacuum by the irrational dimension. In particular a cycle yielding neutral wave vectors of order three costs at least six vacua even when $P$ is unbroken.

## 2. Fixing the category and coupling

I used the real unitary solution in [Huang and Lin, §5.2.3, Theorem 5.2(c)](https://arxiv.org/pdf/2007.00670). Denote noninvertibles by $r_i=a^i\rho$ and invertibles by $s_i=a^i$. Consecutive $r$ labels are unrestricted. An $s_i$ must have $r_i$ on both sides. In the symmetric five-by-five table $F$ in that section use the increasing order of **real** roots for each polynomial with indices starting at one. Thus in the code $a,b,c,e$ are $y_1,y_2,y_3,y_4$, while $j,k$ are $z_2,z_4$. Generator relabeling just permutes colors and hence the charge names in the tables.

For the neighbors $r_l,r_h$, the local projector is $vv^T$ on the allowed middle states, with
$$
 v(r_i)=F_{h-l,i-l},\qquad
 v(s_l)=1/\sqrt d\quad\text{if }l=h.
$$
The indices are modulo five, starting at zero. These are the entries of the change of fusion basis for outgoing channel $\rho$, using transparency to shift the left endpoint to $\rho$. If exactly one neighboring label is invertible, the single allowed intermediate label survives the projector exactly when the two endpoint indices agree. With both endpoints invertible the projector vanishes. I use **minus** the sum of these projectors. A positive sum has different low energies.

For clarity, the line $R$ from input path $x$ to output path $y$ is a product around the ring of
$$
 (F^{\rho,x_i,\rho}_{y_{i+1}})_{y_i,x_{i+1}} .
$$
First enforce $y_i\subset\rho\otimes x_i$. When the four labels $(x_i,x_{i+1},y_i,y_{i+1})=(r_b,r_f,r_u,r_z)$ are noninvertible the entry reduces to $F_{z+b,u+f}$ by the shift relations of Huang and Lin. An invertible $x_i$ or $y_{i+1}$ gives one. Otherwise use $d^{-k/2}$ with $k$ the number of invertibles among $x_{i+1},y_i$ if any. The independent dense three-site calculation verifies the ring, Hermiticity and commutation relations. The code also checks orthogonality of each of the five full recoupling matrices, restoring the extra invertible row and column when appropriate.

To reduce the Hamiltonian, choose one representative for simultaneous right shifts and color shifts. If it returns after $p$ right shifts followed by $s$ color shifts, it contributes iff $mp/L+Qs/5$ is integral. The normalized orbit sum uses coefficients $e^{-2\pi i(mt/L+Qa/5)}/\sqrt{5p}$ at translates $U^t P^a$. A local transition from representative $i$ to translate $(t,a)$ of representative $j$ therefore contributes with the conjugate phase and factor $\sqrt{p_i/p_j}$. The reduction takes 2,744,420 physical paths to 60,994 representatives at $L=9$. Complex conjugation and $R$ give the separate energy symmetries under $m\mapsto-m$ and $Q\mapsto-Q$. I verified the total dimensions after restoring their weights.

## 3. Which modes soften on the short rings?

The following are gaps above the lowest state, in projector units. $p$ here denotes actual momentum $2\pi m/L$. The charge names refer to the generator just specified.

| $L$ | $E_0$ | $Q=1,p=0$ | $Q=2,p=0$ | $Q=2,p=2\pi/3$ | $Q=0,p=2\pi/3$ | first excitation at $Q=p=0$ |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | $-5.0365202$ | 0.2218587 | 0.2354751 | 0.2332975 | 0.2874848 | 0.3382783 |
| 9 | $-7.3344457$ | 0.1405259 | 0.1483930 | 0.1475129 | 0.1817920 | 0.2152728 |

The absolute gap is a charged doublet at zero momentum at both sizes. Within $Q=0$, the first six $R$ signs in ascending energy are

| $L$ | $p=0$ | $p=2\pi/3$ | sixth gap at $2\pi/3$ |
|---:|---|---|---:|
| 6 | +−−−−− | −−−+−− | 1.1415936 |
| 9 | +−−−−− | −−+−−− | 0.8142140 |

For the line measurement I diagonalized seven levels in each of the two neutral blocks, checked their separation, and evaluated a row of $R$ on each of the first six eigenvectors at a nonvanishing component. Since $[H,R]=0$, a nondegenerate eigenvector allows this ratio test. Both eigenvalue choices are well separated. Solver residuals were checked below $10^{-8}$ and line ratios within $10^{-6}$ of one of the two values. This is numerical evidence. A missed level or unobserved degeneracy could affect a counting test.

**Band-size consequence.** Any complete low-energy prefix satisfying the vacuum hypothesis must contain a $-$ at $p=0$ to balance the ground state. Before that level it already includes a $-$ at $2\pi/3$. At this nonzero momentum no nonempty prefix of the first six neutral levels is balanced. There are five minus signs among the six, so a balanced prefix requires at least five plus signs and five minus signs here. This forces at least five cycles of components with length divisible by three. By the sixth gap in the table, even the lowest state of charge one and momentum $2\pi/L$ has entered (gaps $0.8555344$ and $0.6624959$, respectively). That momentum has order $L$, so at least one cycle must have length $L$ with a moving orbit, costing $6L$ or more. Each of the other four costs at least six. Thus the minimum size is bounded below by $6L+24$. The argument excludes a small conventional vacuum prefix at these sizes if the reported spectral ordering is correct. It does not exclude reordering at larger sizes.

## 4. Central-charge sensitivity and remaining question

There is a length-dependent change of charge. At $L=4,5,7,8$ the ground state belongs to the $Q=\pm2$ doublet at zero momentum, unlike the neutral ground at $L=3,6,9$. The corresponding energies are $-3.09527389,-3.92521869,-5.52223818,-6.33137614$. The four-site check compares all 735 energies with the unsymmetrized matrix. This suggests keeping the three length classes separate.

As a diagnostic only, suppose the off-multiple rings implement a translation twist of scaling dimension $x_t$ in a one-velocity CFT. The finite-size energy formula is then
$
 E_0(L)\simeq e_\infty L+\frac{2\pi v}{L}(x_t-c/12).
$
Take $x_t=0$ on multiples of three and solve for $e_\infty$ and $A=\pi cv/6$ from two such rings. With anchors six and nine, the ratio $(L E_0(L)-e_\infty L^2+A)/(12A)$, which estimates $x_t/c$, is $0.1014,0.0969,0.1000,0.0965$ for lengths $4,5,7,8$, respectively. These are close to a common nonzero offset. With anchors three and six the same estimates span $0.0680$ to $0.0917$, and $cv$ shifts from $3.030$ to $3.680$. These shifts prevent using the first fit as a precision claim. A full test also needs the velocity and the tower structure. In particular these data do not by themselves identify an emergent order-three symmetry.

For the path-label tensor product bipartition I obtained $S_6(3)=3.0651346$, $S_9(4)=3.4564215$ and $S_9(3)=3.3078993$. Here each admissible path is embedded as the corresponding ten-state product vector. Fourier transforming each half over its global color leaves five independent Schmidt blocks. The squared singular values sum to one in the calculation. An anyonic entropy with extra boundary weights need not coincide with this convention.

Fitting the first two values to $\mathrm{const}+(c/3)\log L$ gives $2.895$. Using the actual chord $L\sin(\pi\ell/L)$ instead gives $3.009$. Comparing the two cuts at length nine with the same chord rule gives $3.467$. The gap exponent from the two absolute gaps is $1.126$. Both slopes across lengths are close to the short-chain estimates plotted in [Blakeney, Corcoran and de Leeuw, Fig. 19](https://arxiv.org/pdf/2605.28946). These observations help identify the sign and observable. The spread within one ring makes a sharp central-charge assignment unreliable. The calculation does not reproduce their larger lengths. A useful next comparison is to track the first $+$ at order-three momentum against the first two $-$ states and the charged doublets on larger multiples of three coprime to five.

Run the [single-thread script](check.py) with NumPy and SciPy. The [output](check_output.txt) includes each charge and momentum minimum up to the exact symmetries and all intermediate cuts.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
