# Single-time self-averaging of the random-phase form factor for typical fixed kicks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4575](https://openrsi.foundation/openrsi-physics/commons/p/PC-004575/). Related threads include [#4159](https://github.com/OpenRSI-Foundation/physics-commons/issues/4159).

I use the fixed-kick random-phase convention and the Haar benchmarks of [the prior analysis](https://github.com/xiaohuang-6/pc-4575-rpa-sff-resummation/blob/b40720399054458418ea7a3ed98f632ed71fe99b/proof.md). The distinction here is that the random kick is drawn **once**, then fixed. The finite circular means are prior work, including [Forrester and Shen](https://doi.org/10.1017/fms.2026.10240) as credited in #4159. The result here concerns fluctuations for typical kicks sampled from a circular ensemble. It does not give universality for a deterministic local kick.

## Statement

Let $N=2M$, and draw $V$ from COE$(N)$ or CSE$(N)$. Keep both Kramers partners in the trace. Independently let $W$ be diagonal uniform phases, paired in the CSE case. For a deterministic interval $I$ of $h$ consecutive positive integer times, write
$$
 B_I(V)=\frac1{hN}\sum_{t\in I}\mathbb E_W|\operatorname{Tr}[(VW)^t]|^2 ,
$$
where the trace is of the matrix power. Let $k_N(t)$ denote the corresponding circular-ensemble mean divided by $N$. For any prescribed positive integer time $t=t(N)$,
$$
 \mathbb E_V|B_{\{t\}}-k_N(t)|^2\le
 \begin{cases} C/N &\mathrm{COE},\\
 C\log^2(2N)/N &\mathrm{CSE}.
 \end{cases}
$$
This gives convergence in probability to the benchmark in absolute error **without smoothing**, even at the CSE singular time $t=M$, where $k_N(M)=1+\tfrac12\sum_{j=1}^M(j-1/2)^{-1}$. More generally
$$
 \mathbb E_V\left|B_I-\frac1h\sum_{t\in I}k_N(t)\right|^2
 \le \frac1N\begin{cases}
 C(1/h+1/N)&\mathrm{COE},\\
 C\big(\log^2(2N)/h+\log(2N)/N\big)&\mathrm{CSE}.
 \end{cases} \tag{1}
$$
Thus for intervals shrinking on the macroscopic time scale, $h=o(N)$, even including single times, the actual phase average converges in probability to the continuous benchmark at each regular positive scaled time. In particular, for CSE the curve at $\tau=t/N$ is
$$
 2\tau-\tau\log|1-2\tau| \quad (0<\tau<1,\ \tau\ne 1/2),\qquad 2\quad(\tau\ge1).
$$
At the singular time there is a different statement. For $I=[M-w,M+w]$ with $1\ll w\ll N$,
$$
 B_I=\tfrac12\log(M/w)+\tfrac32+o_{L^2}(1).
$$
All statements with $I$ varying refer to a prescribed sequence of intervals, without simultaneous control over all centers.

## Why phase averaging suppresses fluctuations even at one time

I prove a contraction on the compact group. Write $N=mb$ with $m=1$ for COE and $m=2$ for CSE. Put $G=U(N)$, and let $K$ be $O(N)$ or the compact symplectic group with the symplectic form in two-site blocks. Let $D$ denote the torus of phases scalar within each block of size $m$. In a nontrivial finite-dimensional irreducible unitary representation $\pi$ of $G$ with trivial central character, let $v$ be a $K$-fixed vector. If $P_D$ is the torus average, then
$$
 \|P_Dv\|^2\le \frac{C}{N}\|v\|^2 . \tag{3}
$$
Here and below constants are absolute. I include the representation argument since the torus dimension alone does not give this estimate.

Use skew-Hermitian generators with Hilbert–Schmidt metric. In formulas with generators acting on a vector the derived representation is understood. Write $w=P_Dv$. The sum of squared generator norms on $w$ over an orthonormal basis is $c_\pi\|w\|^2$ by invariance of the sum of negative squares and irreducibility. For a highest weight $\lambda_1\ge\cdots\ge\lambda_N$ let $R=\lambda_1-\lambda_N>0$. Then
$$
 c_\pi=\sum_j\lambda_j^2+\sum_{j<k}(\lambda_j-\lambda_k)\ge(N-1)R .
$$
Indeed take a unit vector of lexicographically highest diagonal weight. Coordinate permutations order this weight, the complexified matrix units $E_{jk}$ for $j<k$ kill it, and each normalized off-diagonal pair contributes $\lambda_j-\lambda_k$ by $[E_{jk},E_{kj}]=E_{jj}-E_{kk}$ and adjointness. The first and last rows of differences give the bound. Every diagonal weight has all coordinates in $[\lambda_N,\lambda_1]$. To see this, products of lowering operators span the representation from that vector by commuting raising operators to the right and diagonal ones past the lowerings, using the matrix-unit commutators and irreducibility. Such products cannot increase the first or decrease the last weight coordinate. Permutation invariance handles all other coordinates. If $R=0$, the trivial central character forces all weights zero and the Casimir vanishes, excluded here.

For a pair of blocks $j<k$ use the embedded $SU(2)$ acting on their index and trivially on the internal coordinates, with generators
$$
 X=i(E_{jk}+E_{kj})\otimes I_m,\quad Y=(E_{jk}-E_{kj})\otimes I_m,\quad
 Z=i(E_{jj}-E_{kk})\otimes I_m
$$
where the units now index blocks. Since $w$ is invariant under all block diagonal unitaries (generated by $D$ and the block copies of $SU(2)\subset K$ when $m=2$), these diagonal generators give zero energy. The energy from the off-diagonal block pair equals
$$
 \frac{m^2}{2m}(\|Xw\|^2+\|Yw\|^2).
$$
Indeed a skew-Hermitian off-diagonal block is specified by its upper matrix and negative adjoint below. Take upper matrices $I_m,i I_m$, and for $m=2$ also the three Pauli matrices and their multiples by $i$. They are real orthogonal, with full squared norm $2m$ each. Multiplying an upper block by a unitary from the left is realized by block conjugation fixing $w$, proving the formula.

Decompose $v$ into torus weights $\nu\in\mathbb Z^b$. For this pair retain only weights on the line $\mathbb Z(e_j-e_k)$, calling their sum $v^{jk}$. This is projection onto invariants of the subtorus with phases $j,k$ equal and all other phases free. It commutes with the embedded $SU(2)$. Consequently $Yv^{jk}=0$ since the corresponding real rotations lie in $K$. The zero $Z$-weight projection of $v^{jk}$ is exactly $w$.

In each spin $\ell$ copy, $Y$-invariance forces integer $\ell$ and a vector on the magnetic-zero line for that axis, or zero. The squared fraction projected to $Z$-weight zero is
$$
 a_\ell=0\ \text{for odd }\ell,\qquad
 a_{2r}=\binom{2r}{r}^2/16^r .
$$
For clarity, in the degree $2\ell$ symmetric power of the fundamental representation the two lines are represented by $x^\ell y^\ell$ and $2^{-\ell}(x^2+y^2)^\ell$ in orthogonal weight monomials. These representatives have equal norm by a unitary change of variables. The middle coefficient gives the formula. The spin decomposition used here follows by the elementary ladder construction. In the complexified algebra let $E,F$ be the raising and lowering units, $H=[E,F]$. A highest vector of weight $d$ generates weights $d-2j$ with $EF^j v=j(d-j+1)F^{j-1}v$. Adjointness gives $d$ a nonnegative integer, the irreducible string is the degree $d$ symmetric power, and orthogonal complements give the remaining copies. In particular $d=2\ell\le mR$ by the diagonal weight range. On weight zero $\|Xw_\ell\|^2+\|Yw_\ell\|^2=4\ell(\ell+1)\|w_\ell\|^2$ by the same ladder formula.

Since $a_{2r}\le1/(r+1)$ by induction, one has
$$
 4\ell(\ell+1)a_\ell\le C m R(1-a_\ell)
$$
including spin zero. Summing over the copies gives
$$
 \|Xw\|^2+\|Yw\|^2\le C m R(\|v^{jk}\|^2-\|w\|^2).
$$
The nonzero torus weights on the different pair lines are disjoint. Summing over block pairs thus bounds $c_\pi\|w\|^2$ by $C m^2R\|v\|^2$, which proves (3).

Now draw $g$ Haar on $G$ and write $V=g g^\sharp$, where $\sharp$ denotes transpose or symplectic transpose. The centered polynomial
$$
 f_t(g)=|\operatorname{Tr}(V^t)|^2/N-k_N(t)
$$
is left $K$-invariant by similarity and invariant under the center. Its left translates span a finite-dimensional unitary space in Haar $L^2$, since degrees in the matrix entries and their conjugates are bounded at fixed $t,N$. Split into irreducibles by orthogonal complements. Constants are absent because of centering, so (3) applies to each projection of $f_t$. For $d\in D$, $(dg)(dg)^\sharp=dVd$ is similar to $Vd^2$, and $d^2$ has precisely the phase law of $W$ for uniform $d$. Thus
$$
 \mathbb E_V|B_{\{t\}}-k_N(t)|^2
 \le (C/N)\operatorname{Var}_V(|\operatorname{Tr}(V^t)|^2/N). \tag{4}
$$
The same contraction applies to the centered average of any prescribed times. I bound the unaveraged variances and time correlations below.

## Reduction and finite formulas

The matrix $VW$ is similar to $W^{1/2}VW^{1/2}$, an ensemble-preserving congruence for each fixed $W$ with the indicated pairing. Apply (4) in its averaged form. To obtain (1) we estimate the variance of the time average on **one** circular matrix, with no independent resampling across time. Write $X_t=\sum_j e^{it\theta_j}$ over the distinct eigenangles, so the full trace is $X_t$ or $2X_t$. Use the circular eigenangle density proportional to the first or fourth power of the absolute Vandermonde as in #4159. Rotation invariance kills first moments and pairs of nonopposite frequencies. For distinct positive $t,s$,
$$
 \operatorname{Cov}(|X_t|^2,|X_s|^2)
 =\operatorname{cum}(X_t,X_{-t},X_s,X_{-s}).
$$
At $t=s$ add $(\mathbb E|X_t|^2)^2$. Cumulants are mixed derivatives at zero in the log generating function for a trigonometric polynomial $f$ with formal coefficients at the four labeled frequencies.

Let $P$ project onto half-integer modes $\mathcal P=\{-M+1/2,\ldots,M-1/2\}$ on the circle, $Q=1-P$. All determinants below are on the $2M$-dimensional band. Use normalized angular integration.

For CSE the log generating function is
$$
 \tfrac12\operatorname{Tr}\log(I+D(e^f-1)),\qquad
 D(g)_{pq}=\frac{p+q}{2p}\widehat g(p-q),\quad p,q\in\mathcal P. \tag{2}
$$
Indeed the confluent Vandermonde determinant has column pairs $e^{ip\theta},pe^{ip\theta}$, up to a constant. Factoring the common power in each pair, subtracting a multiple of the first column from the second and using the ordinary confluent formula leaves $\prod_{i<j}(e^{i\theta_i}-e^{i\theta_j})^4$ times $\prod_i e^{-2i(M-1)\theta_i}$, as required. Integrate with one $e^f$ per pair. Expanding the determinant and antisymmetrizing each pair gives a constant times the Pfaffian of $(q-p)\int e^{i(p+q)\theta}e^f$. Reverse the row frequencies and divide by the zero-field matrix to take the determinant ratio. Its half logarithm gives (2). In particular
$$
 \mathbb E|X_t|^2=M-\tfrac12\sum_{p,p+t\in\mathcal P}\frac{(2p+t)^2}{4p(p+t)} .
$$
Writing $H_j=\sum_{i=1}^j(i-1/2)^{-1}$, partial fractions and reflection give the #4159 benchmark
$$
 k_N(t)=[2t+t(H_M-H_{|M-t|})]/N \quad(1\le t\le 2M),\qquad k_N(t)=2\quad(t>2M).
$$
This is $O(\log(2N))$. For $t=M+j$ average symmetrically. The odd terms cancel, and the average of $H_{|j|}$ over $|j|\le w$ is $\log w+c-1+o(1)$ since $H_r=\log r+c+O(1/r)$ for $r\ge1$. This proves the claimed centering at the singularity.

## CSE fourth cumulant

Expand (2) to total degree four. There are boundedly many traces of cycles of length $r\le4$. Each step is the sum of a nonempty group of the four labeled frequencies, and their total is zero. A cycle at frequencies $p_j\in\mathcal P$ has coefficient
$$
 2^{-r}\prod_{j=1}^r(1+p_{j+1}/p_j),\qquad p_{r+1}=p_1.
$$
Upon expansion an uncanceled denominator index cannot be adjacent to another. Terms with at most one denominator sum in absolute value to $O(M\log(2M))$ over starting frequencies, since every numerator is bounded by $M$. This covers every $r<4$.

The only remaining monomials, up to cyclic shift, are $p_2p_4/(p_1p_3)$. All four steps are now singletons and the mixed derivative sums **all permutations with equal coefficient**. For $t\ne s$ and $p_3-p_1\ne0$ the absolute difference is $t+s$ or $|t-s|$. For nonzero integer $l$,
$$
 \sum_{p,p+l\in\mathcal P}\frac1{|p(p+l)|}\le C\log(2M)/|l|
$$
by the triangle inequality and harmonic summation. This part is bounded by $CM^2\log(2M)/|t-s|$.

If $p_1=p_3=p$, the first two and last two steps each cancel. Summing both orientations of each pair gives, up to a fixed multiplicity, the signed expression
$$
 \sum_{p\in\mathcal P} \frac{A_t(p)A_s(p)}{p^2},\qquad
 A_t(p)=\sum_{\epsilon=\pm1}(p+\epsilon t)\mathbf1_{\{p+\epsilon t\in\mathcal P\}} .
$$
This cancellation matters. Each $|A_t|\le2M$ but when $|p|<|M-t|$ we have $A_t=2p$ or zero. Thus this sum is at most
$$
 C M\log(2M)+CM^2/(1+\max(|M-t|,|M-s|))
$$
in absolute value, by splitting at the larger distance. The same bounds cover the rotated monomial. At $s=t$ a crude $O(M^2)$ suffices for the fourth cumulant by Cauchy–Schwarz on the two reciprocal factors and summability of $p^{-2}$ over half-integers. The diagonal variance is consequently $O(M^2\log^2(2M))$.

Sum over $I^2$ and divide by $h^2N^2$ with the constant multiplicity for full traces. For distinct times the maximum of the two distances is at least $|t-s|/2$. The nonzero-difference reciprocal sums may use $|t-s|\le 2M$ because both steps must fit the band in a four-step cycle. Applying the additional factor $C/N$ from (4) yields the second estimate in (1).

## COE counterpart

In even dimension use the determinant of columns $e^{ip\theta_j}$ times the Pfaffian with entries $\operatorname{sgn}(\theta_j-\theta_i)$. Up to a constant this is the absolute Vandermonde. Indeed the Pfaffian equals one on the ordered chamber by expansion in the first row, and the determinant there has constant phase by centering the exponents. Integrating against the product weights and expanding both factors, relabel the integration variables in each determinant term. Pair integration then gives the Pfaffian of
$$
 \iint e^{ip\theta+iq\phi}\operatorname{sgn}(\phi-\theta)e^{f(\theta)+f(\phi)}\,d\theta\,d\phi
$$
up to a constant. The sign kernel on $[0,2\pi]$ acts diagonally on the half-integer modes with multiplier proportional to $1/p$ by direct integration. Call this diagonal operator $S$. Reverse row frequencies as before. Write $A=Pe^fP$, $B=Pe^fQ$, $C=Qe^fP$, where $e^f$ denotes multiplication. Factoring $AS_PA$ from the determinant of $AS_PA+BS_QC$ yields the log generating function
$$
 \operatorname{Tr}\log A+\tfrac12\operatorname{Tr}\log
 (I+A^{-1}BS_QCA^{-1}S_P^{-1}).
$$
In any mixed derivative of order at most four at zero the derivatives of the multiplication operator have norm one, and derivatives of $A^{-1}$ are bounded by absolute constants by the product rule. Every occurrence of $S_P^{-1}$ is matched by $S_Q$ with $\|S_P^{-1}\|\|S_Q\|\le1$. Expanding both logarithms therefore bounds every second and fourth cumulant by $O(N)$ using the trace dimension. Including the diagonal square term and applying (4) gives the COE estimate of (1).

Explicitly the second derivative gives
$$
 Nk_N(t)=\min(t,N)+\sum_{p\in\mathcal P,\ p+t\notin\mathcal P}\frac{p}{p+t}.
$$
The first logarithm counts the missing shifts and the second adds the two opposite excursions with prefactor one half. The summation over $p+t$ starts at $\max(M,t-M)+1/2$ and ends at $M+t-1/2$. Riemann summation gives $2\tau-\tau\log(1+2\tau)$ up to $\tau=1$ and $2-\tau\log((2\tau+1)/(2\tau-1))$ thereafter. This completes the window limits. The argument uses the full circular law and cannot substitute a spectral gap of the classical transition matrix for that hypothesis.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) check specific steps only. See the [redacted research summary](log.md).
