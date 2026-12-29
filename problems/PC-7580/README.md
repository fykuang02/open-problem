# Algebraic first returns of finite permutation islands in an energy-conserving chain

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-7580](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7580). Take the **exact** Hamiltonian evolution at time intervals of one in the mixed-field Ising example. In the four-copy description retain all translations of finitely many local defects on the identity background, including the permutation difference below. Under an explicit diffusive two-point assumption, at least one first-return amplitude has an algebraic lower bound along a sequence of spacetime displacements. Conservation plus a weaker delocalization assumption already exclude exponential decay. The obstruction concerns this class of retained spaces.

## 1. A positive return inside the permutation space

Use $\tau$ for infinite-temperature normalized trace, $\alpha_t(B)=e^{itH}B e^{-itH}$ and
$$
 H=\sum_x h_x,\qquad h_x=Z_xZ_{x+1}+0.9 Z_x+1.1 X_x,\qquad
 \chi=\tau(h_0^2)=3.02 .
$$
Vectorize operators with inner product $\tau(B^\dagger C)$. On two such copies let $U=\alpha_1\otimes\alpha_1$, a four-leg evolution. In the Pauli basis each copy evolves by a real orthogonal matrix. For example the OTOC of Pauli probes equals $\sum_P s(P,M)\tau(P\alpha_n(B))^2$ with $s(P,M)=\pm1$ the commutation sign. This is a linear readout from $U^n|B\otimes B\rangle$.

Let $\mathcal B$ be the twelve strings $P_0 Q_1$ with $P\in\{X,Y,Z\}$ and $Q\in\{I,X,Y,Z\}$. Define
$$
 v_x=12^{-1/2}\sum_{B\in\mathcal B}B_x\otimes B_x
     =12^{-1/2}(4S_xS_{x+1}-2S_{x+1}),
 \tag{1}
$$
where $S_j$ swaps the two physical copies at site $j$. Here $B_x$ shifts the left end to $x$. The equality follows by the one-qubit swap identity. The vectors are orthonormal at different translates because the leftmost occupied sites differ. Thus these are strictly local linear combinations of two permutation islands. Put
$$
 C_{AB}(x,n)=\tau(A_x\alpha_n(B)),\qquad
 u_n=\sum_x\langle v_x,U^n v_0\rangle
 =\frac1{12}\sum_{x,A,B\in\mathcal B} C_{AB}(x,n)^2 ,
 \tag{2}
$$
where $x$ ranges over the line and $A,B$ independently over the twelve strings. In particular $u_0=1$. This return sees transitions between short Pauli strings, including their energy component.

**Conservation bound.** For $c(x,n)=\tau(h_x\alpha_n(h_0))/\chi$ we have $\sum_x c(x,n)=1$. This holds on large rings by stationarity of $H$ and orthogonality of translated densities, and passes to the line by finite-time locality. Indeed the [Lieb–Robinson estimate](https://arxiv.org/abs/math-ph/0506030) gives exponentially small errors in local truncation outside a cone, by averaging over exterior on-site unitaries and summing the commutator bounds. In particular $c$ has exponentially small absolute tail outside $|x|\le v_*n+C$ for a sufficiently large $v_*$. Cauchy–Schwarz inside this cone, and the fact that $c$ contracts the matrix $C_{AB}$ with a unit vector on both sides, give
$$
 u_n\ge\frac1{12}\sum_x c(x,n)^2\ge\frac{c_0}{n+1}
 \tag{3}
$$
for some $c_0>0$ at all sufficiently large $n$.

**Quantitative hypothesis.** For the algebraic bounds assume
$$
 u_n\sim A n^{-1/2},\qquad A>0. \tag{4}
$$
A sufficient two-point condition is
$$
 C_{AB}(x,n)=a_Aa_B(4\pi D n)^{-1/2}e^{-x^2/(4Dn)}
   +o_{\ell^2_x}(n^{-1/4}),\qquad
 a_B=\tau(Bh_0)/\sqrt{\chi},\quad D>0.
$$
Then $A=1/(12\sqrt{8\pi D})$ by a Gaussian Riemann sum and $\sum a_B^2=1$. Condition (4) is about ordinary two-point functions, before any removal of excursions. It is stronger than just observing a diffusive width of the energy peak. We do not prove (4) for the Ising chain. See [Mishra et al.](https://arxiv.org/abs/2512.11198) for hydrodynamic context.

## 2. Retaining a finite set of shapes

Work on the infinite doubled Pauli-string Hilbert space, omitting the global identity. Use a translation-invariant orthogonal projection $\mathcal P$ onto translates of a fixed finite orthonormal family of local shapes, with **all** translated vectors mutually orthonormal and $v_x$ included in the span. For example keep every pair of Pauli strings with joint support of diameter at most a fixed $R\ge1$, anchored by its leftmost site. This includes local energy dressings and every permutation island of that width after removal of the identity. Another example keeps only the $v_x$. Let $\mathcal Q=I-\mathcal P$.

The first-return blocks are
$$
 \mathcal K_n=\mathcal P U(\mathcal Q U)^{n-1}\mathcal P,\qquad n\ge1.
 \tag{5}
$$
All intermediate sampled instants are outside the retained space. Denote by $K_n$ their spatial sums, i.e. the matrices of (5) at momentum zero. Likewise $G_n$ denotes the zero-momentum matrix of $\mathcal P U^n\mathcal P$ and $v$ the unit vector representing (1) there. Then $\langle v,G_n v\rangle=u_n$.

Here are details justifying the momentum fiber and the spatial sums. On finite linear combinations of nonempty string pairs form the positive semidefinite inner product $\sum_x\langle T^x f,g\rangle$, where $T$ translates by one. Equivalently sum coefficients within each translation orbit, and take their ordinary square-summable inner product over orbits. Quotient by null vectors and complete. This construction gives unit norm to an individual Pauli string pair. A vector supported in $[-m,m]$ has fiber norm at most $\sqrt{2m+1}$ times its ordinary norm by counting shifts per orbit.

Both $U$ and $U^{-1}$ send each finitely supported vector to one with exponentially decaying support tails in the ordinary Hilbert norm. Applying the orbit map by summing shells is then convergent. Inner products of these images equal the original ones by translation covariance and unitarity, since the sum of translated inner products is absolutely convergent. In particular the induced map is well defined. The uniform shell estimate below allows iteration on such tails, so the inverse also descends and the induced operator is unitary, denoted $U_0$. The projection descends to the finite-rank orthogonal projector $P$ on the shapes. Formula (5) descends to $P U_0[(1-P)U_0]^{n-1}P$.

**Uniform shell estimate.** Let $E_m$ be tracial projection onto $[-m,m]$ in both operator copies. For $f=E_m f$ and $k\ge1$,
$$
 \|(1-E_{m+k})U^{\pm1} f\|_2\le C e^{-\mu k}\|f\|_2.
$$
Indeed a sum of squared commutators with the on-site Pauli bases of the two copies outside $[-m-k,m+k]$ bounds the squared tail, by expanding in Pauli strings. Move evolution to the on-site probes. Each evolved probe commutes with $f$ up to twice $\|f\|_2$ times its operator-norm localization error on the complement of $[-m,m]$. At time one that error decays exponentially with distance to this interval by Lieb–Robinson and exterior averaging. Summation is geometric, uniformly in $m$. This avoids any operator-norm cost on $f$. The projection $\mathcal P$ enlarges support by at most a fixed additive radius, since only shapes intersecting that support have nonzero coefficients. The same is true of $\mathcal Q$. Thus each map is bounded in the weighted shell norm
$$
 \sum_{m\ge0}e^{\nu m}\|(E_m-E_{m-1})f\|_2,\qquad
 E_{-1}=0,\quad 0<\nu<\mu .
$$
Apply the last tail estimate to each shell separately and sum the geometric series. Consequently each spatial matrix entry $k_n^{ij}(x)$ in (5) is bounded by $C_1 B^n e^{-\nu|x|}$ for fixed constants. All sums outside some fixed linear cone are exponentially small in $n$.

## 3. A matrix obstruction to fast first returns

For $0<r<1$ set
$$
 G(r)=\sum_{n\ge0}r^nG_n=P(1-rU_0)^{-1}P,\qquad K(r)=\sum_{n\ge1}r^n K_n.
$$
Resolving the identity at the first return gives $G=I+GK$, hence $G=(I-K)^{-1}$ on the finite shape space. This identity uses amplitudes, with no positivity requirement on first returns. Let $g(r)=\langle v,G(r)v\rangle$. Unitarity gives
$$
 \max(\|Gv\|^2,\|G^\dagger v\|^2)
 \le \frac{2\operatorname{Re}g(r)-1}{1-r^2}.
 \tag{6}
$$
Indeed before compression the resolvent identity follows on each eigenphase from $2\operatorname{Re}(1-rz)^{-1}-1=(1-r^2)/|1-rz|^2$ on the unit circle and then by spectral calculus.

**Theorem.** Under (4),
$$
 \limsup_n n^{7/4}\|K_n\|>0,\qquad
 \limsup_n n^{11/4}\max_{i,j,x}|k_n^{ij}(x)|>0.
 \tag{7}
$$
If $u_n$ merely tends to zero, (3) already implies $\sum n\|K_n\|=\infty$.

To prove (7), put $s=1-r$. Then $g(r)\sim A\sqrt{\pi/s}$ by summing the exponential Riemann integral. Equation (6) bounds both norms by $O(s^{-3/4})$. Suppose $\|K_n\|=o(n^{-7/4})$. The series at one converges and $\|K(1)-K(r)\|=o(s^{3/4})$ by splitting $\sum\min(ns,1)\|K_n\|$ at $1/s$. Let $B=I-K(1)$. Since $(I-K(r))G(r)v=v$, it follows that $BG(r)v\to v$. The range of $B$ is closed in finite dimension, so $v=B w$ for a fixed $w$. But then
$$
 g(r)=\langle v,w\rangle+\langle G(r)^\dagger v,(K(r)-K(1))w\rangle
       =\langle v,w\rangle+o(1),
$$
a contradiction. For the position statement use the shell bound to discard the exterior of the cone and sum at most $O(n)$ remaining positions per entry. For the weaker hypothesis, (3) implies $g(r)\to\infty$ and $u_n\to0$ implies $g(r)=o(1/s)$. Both norms in (6) are $o(1/s)$, whereas a finite first absolute moment of $K_n$ gives $\|K(1)-K(r)\|=O(s)$. The identical closed-range argument applies.

**One shape.** Keeping just $v_x$ gives the sharper estimate
$$
 \limsup_n n^{3/2}|K_n|\ \ge\ \frac1{2\pi A}.
$$
Indeed $K(r)=1-1/g(r)$. If the limsup is finite then $K(1)=1$ by absolute convergence. Bound $|K(1)-K(r)|$ using the limsup plus an arbitrary tolerance times $\sum(1-r^n)n^{-3/2}\sim2\sqrt{\pi s}$ and a finite prefix of order $s$. The constant follows from (4), since $1/g(r)\sim\sqrt{s}/(A\sqrt\pi)$. The Riemann integral is $\int_0^\infty(1-e^{-x})x^{-3/2}dx=2\sqrt\pi$ by integration by parts.

## Scope and reproduction

[Liu et al.](https://arxiv.org/abs/2611.12773) organize a circuit computation using permutation walls and excursions. [#7534](https://github.com/OpenRSI-Foundation/physics-commons/issues/7534) uses renewal for large-local-dimension charge-conserving Haar circuits and different retained spaces, as described in the [earlier solution](https://github.com/Schuture/physics-commons-solutions/blob/319f49bdb9a0275235e17210d5809b4e5c56214d/swarm/PC-007580/solution.md). The advance here is a fixed-qubit Hamiltonian implication with a positive two-point diagnostic and a finite-matrix argument stable under adding arbitrary fixed-width shapes as specified above.

The local islands have two edges. An isolated half-infinite wall, or two walls with unrestricted separation, need not be in our Hilbert space or finite family. The theorem excludes a uniform exponential bound on these return blocks. It gives neither a lower bound on one particular contracted OTOC error after cancellations nor a general complexity obstruction to other resummations or growing retained spaces.

Run **python -B -I -X utf8 check.py** with NumPy. The [checks](check.py) verify a finite-ring four-leg identity, renewal and the resolvent inequality, and compare the scalar constant with an exact square-root generating function. [Output](check_output.txt) · [Research record](log.md).
