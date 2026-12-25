# Interior transfer growth for the cosine skew shift at weak coupling

Partial result for PC-1126. Write $\|t\|_{\mathbb T}$ for distance to an integer. Suppose
$\|q\alpha\|_{\mathbb T}\ge c q^{-\tau}$ for $q\ge1$, $\tau\ge1$.
Put
$$
 E=2\cos k,\quad 0<k<\pi,\qquad g=\lambda/\sin k,\qquad
 h=\frac{\tau}{1+\tau},\qquad H=\frac{1+2h}{4}.
$$
The infinite-scale Lyapunov exponent satisfies
$$
 0\le L(E)\le C_{c,\tau}g^{1/H}\qquad (0<g\le1). \tag{1}
$$
In particular for every bounded-type frequency, including the golden mean, this is **quadratic with no logarithmic loss** throughout compact subsets of the free band. There is a matching finite-scale statement. Use the operator norm in the free plane-wave basis and denote the length-$n$ transfer matrix in this basis by $M_n$. At bounded type there are $a,c_1,C_1>0$, uniform in $k$, such that
$$
 c_1 g\sqrt n\le \int\log\|M_n\|\,dx\,dy\le C_1 g\sqrt n
                  \quad(0<g\sqrt n\le a).                    \tag{2}
$$
Thus the finite-scale rate at $n=\lfloor a^2/g^2\rfloor$ has order $g^2$ as $g\to0$. The lower estimate stops at this scale. Subadditivity only transfers the **upper** estimate to infinite scale. This leaves positivity in part (ii), the interval assertion (i), and localization (iii) open.

Two consequences address the other parts quantitatively. Inside the free band all gaps have length $O(\lambda^{1/H})$ on compact subintervals. With arbitrarily high phase probability, the time-averaged wave packet sends a nonzero fraction of its mass to ballistic distances through times of order $\lambda^{-1/H}$, see (7) and (8) below.

## Ordered quadratic sums

Use $e(t)=\exp(2\pi i t)$ and $\beta_j=y+jx+\alpha j(j-1)/2$. All phase integrals are normalized. On every integer interval $I$ of length $m\ge1$, with arbitrary linear twists $u,v$ and signs $\sigma,\sigma'\in\{-1,1\}$, define
$$
 A=\sum_{j\in I}e(\sigma\beta_j+uj),\qquad
 B=\sum_{j>l\in I}e(\sigma\beta_j+\sigma'\beta_l+uj+vl),
$$
where both summation indices in $B$ belong to $I$. We will need
$$
 \|A\|_{L^4(dx\,dy)}\le C m^H,\qquad
 \|B\|_{L^2(dx\,dy)}\le C m^{2H}.                            \tag{3}
$$
Constants below depend only on the arithmetic parameters unless otherwise indicated.

For consecutive convergent denominators $q\le m<Q$ one has
$Q\le c^{-1}q^\tau$. In any run of $q$ consecutive indices the points $\alpha j$ on the circle are separated by $1/(2q)$ by best approximation and the previous convergent error bound. The same fact holds with $Q$. The singleton case is immediate. Therefore uniformly in $\theta$,
$$
 \sum_{d=1}^m\min(m,\|\alpha d+\theta\|_{\mathbb T}^{-1})^2
 \le C\min(m^3/q,m Q)\le C m^{1+2h}.                         \tag{4}
$$
Indeed a run packed at spacing $1/(2D)$ costs at most $C(m^2+Dm)$ by summing in distance order. Use runs of size $q$ or one run bounded by $Q$. Split at $q=m^{2/(1+\tau)}$ for the last inequality. At zero distance the minimum means $m$.

The Fourier coefficients in $x$ of $|A|^2$ at signed differences $d$ are geometric sums of ratio $e(\pm\alpha d)$, with zeroth coefficient $m$. The same computation for $B$ at opposite signs groups terms by $d=j-l>0$ and has an additional fixed frequency shift. Parseval and (4) give (3) in these cases.

For equal signs group $B$ by $s=j+l$. Each of $O(m)$ coefficients is a sum over a consecutive interval in $j$, of $e(\pm\alpha j^2+\theta j+\theta')$. It suffices to show a bound $C m^h$ for any such sum of length at most $m$. Here are details to preserve the endpoint $\tau=1$.

First give the sum a smooth weight $f((j-j_0)/R)$, $R\ge1$, with uniformly bounded support and two bounded derivatives. Translate the center to an integer, absorbing any fractional offset into $f$. For a convergent $p/D$,
$|\alpha-p/D|R^2\le C$ allows the quadratic error to be absorbed in the weight, preserving these bounds. The periodic chirp $e(\pm p j^2/D)$ has discrete Fourier coefficients of modulus at most $\sqrt{2/D}$ by squaring its complete sum and counting the at most two differences $r\bmod D$ with $D\mid 2pr$. Twice summing the weighted linear exponential by parts bounds the sum at frequency $\xi$ by
$C R(1+R\|\xi\|_{\mathbb T})^{-2}$.
Summing this envelope over the $D$ Fourier grid points with arbitrary offset yields the bound
$C(R/\sqrt D+\sqrt D)$ after the chirp coefficient.

Choose consecutive denominators $q\le R<Q$ again. If $R^2\le qQ$, take $D=q$, so the error condition holds and $q\gtrsim R^{2/(1+\tau)}$. Otherwise take $D=Q$, giving $Q\lesssim R^{2h}$ by $q\gtrsim Q^{1/\tau}$. Both estimates are $O(R^h)$. Finally cut the sharp interval at half-integer endpoints and use a smooth dyadic partition in distance from the nearer endpoint. For example on the unit interval use a smooth left cutoff equal to one through $1/3$ and zero beyond $2/3$, with the complementary right cutoff. On the left multiply by the telescoping differences $\eta(2^j x)-\eta(2^{j+1}x)$ for $j\ge0$, with $\eta=1$ through 1 and zero beyond 2, and use the reflected construction on the right. After rescaling each piece the derivative bounds are uniform. At scales below one combine all remaining lattice terms into $O(1)$ endpoint terms. Summing the geometric bounds proves the sharp estimate and finishes (3).

## Controlling every order of the transfer product

Let $D=\operatorname{diag}(e^{ik},e^{-ik})$ and let $P$ have columns $(e^{ik},1)^t,(e^{-ik},1)^t$. Write $M_n=P^{-1}T_{n-1}\cdots T_0 P$ for the product of one-step matrices with first row $(E-2\lambda\cos(2\pi\beta_j),-1)$ and second row $(1,0)$. Direct multiplication gives
$$
 D^{-n}M_n=(1+X_{n-1})\cdots(1+X_0),\quad
 X_j=ig\cos(2\pi\beta_j)
 \begin{pmatrix}1&e^{-2ik(j+1)}\\-e^{2ik(j+1)}&-1\end{pmatrix}.
$$
On an interval $I$ use $U_I=\sum X_j$, $V_I=\sum_{j>l}X_j X_l$ and $F_I=1+U_I+V_I$. Equation (3) gives
$\|\,\|U_I\|\,\|_4\le Cg |I|^H$ and
$\|\,\|V_I\|\,\|_2\le Cg^2 |I|^{2H}$ entrywise and hence in operator norm. No independence of successive intervals is used.

Fix $p=5/2$ and embed the $n$ indices in a dyadic interval of size $N$, $n\le N<2n$. Give a dyadic subinterval $J$ at depth $d$ the cost
$$
 b_J=(1+d)^{2p}\big(\|U_J\|^p+\|V_J\|^{p/2}\big).
$$
For *any* interval $I$ of indices put $\omega(I)=\sum_{J\subseteq I} b_J$ over dyadic subintervals. This is superadditive, and for the full set $I_0$ of $n$ indices
$$
 \mathbb E\,\omega(I_0)
 \le C(gN^H)^p\sum_{d\ge0} (1+d)^{2p}2^{(1-Hp)d}
 \le C'(g n^H)^p.                                             \tag{5}
$$
The maximal dyadic pieces of $I$ number at most two per depth. Summing their first levels and their second levels with the ordered cross terms gives
$\|U_I\|\le C\omega(I)^{1/p}$, $\|V_I\|\le C\omega(I)^{2/p}$, by summability of $(1+d)^{-2}$. Consequently for consecutive intervals $A,B$ with union $I$, if $\omega(I)\le1$,
$$
 \|F_B F_A-F_I\|\le C\omega(I)^{3/p}.
$$
Only $U_BV_A,V_BU_A,V_BV_A$ survive.

For clarity, the resulting discrete sewing estimate is
$$
 \left\|\prod^{\leftarrow}_{j\in I}(1+X_j)-F_I\right\|
       \le C_2\omega(I)^{3/p}\quad\text{when }\omega(I)\le\delta,       \tag{6}
$$
for a sufficiently small fixed $\delta$. Indeed any product of $F$'s over a partition of such $I$ has norm at most two, by induction on the number $l$ of pieces simultaneously for all intervals. For $l=1$ use the two level bounds. For $l\ge2$ some adjacent pair has union of cost at most $2\omega(I)/(l-1)$ by summing odd and even pairs separately. Merge this pair. The flank products have norms at most two by induction so the error is at most $4C(2\omega(I)/(l-1))^{3/p}$. Repeating the merges gives a summable series since $3/p>1$. Choose $\delta$ small enough that the resulting error plus $\|F_I\|$ is at most two. The singleton partition proves (6).

On $\omega(I_0)\le\delta$ the logarithmic norm is therefore at most $C\omega(I_0)^{1/p}$. Otherwise partition greedily into maximal consecutive pieces of cost at most $\delta$, taking any oversized singleton separately. Each adjacent pair has cost above $\delta$, hence the piece count is at most $2\omega(I_0)/\delta+1$. Every piece costs a bounded logarithmic norm by (6) or $\|X_j\|\le2g\le2$. Integrating using (5),
$$
 \int\log\|M_n\|\le C\big(g n^H+(g n^H)^p\big).
$$
The normalized averaged logarithmic norms have infimum equal to the infinite-scale exponent by subadditivity and skew-shift invariance. The constant basis change has no effect on this limit. Taking $n=\lfloor g^{-1/H}\rfloor$ proves (1). The determinant is one, ensuring nonnegativity.

## Finite-scale lower bound

For $\tau=1$ the Hermitian part of $U_{I_0}$ has largest eigenvalue $g|S|$ with
$S=\sum_{j=0}^{n-1}\cos(2\pi\beta_j)e^{-2ik(j+1)}$.
Orthogonality in $(x,y)$ gives $\mathbb E|S|^2=n/2$, and (3) gives $\mathbb E|S|^4\le Cn^2$. With probability bounded below, $|S|\ge\sqrt n/2$ by Cauchy–Schwarz. Intersect with $\omega(I_0)\le K(g\sqrt n)^p$ for sufficiently large fixed $K$ using (5), retaining positive probability uniformly. For $g\sqrt n$ small enough, (6) and the second-level bound give an error $O_K(g^2 n)$ relative to $1+U_{I_0}$. Taking the real part of the quadratic form on the largest Hermitian-part eigenvector gives norm at least $1+g\sqrt n/4$ on that event. Nonnegativity elsewhere proves (2).

## Interior gap bound from the same control

Let $\mathcal N_\lambda$ denote the integrated density of states (IDS), the phase average of the spectral distribution function at the origin. For any fixed compact interval $J\subset(-2,2)$,
$$
 \sup_{E\in J}|\mathcal N_\lambda(E)-\mathcal N_0(E)|
       \le C_J\lambda^{1/H}                                    \tag{7}
$$
for sufficiently small $\lambda$. Since $\mathcal N_0'(E)=1/(\pi\sqrt{4-E^2})$ in this band, any spectral gap intersected with $J$ has length at most $2\pi C_J\lambda^{1/H}$. Here the spectrum is phase independent as in the question.

Take $n=\lfloor\lambda^{-1/H}\rfloor$ and vary the coupling as $s\lambda$, $0\le s\le1$. For the interaction product on any subinterval of these $n$ sites the control $\omega$ becomes $s^p\omega$. In particular on a piece of cost at most $\delta$ the product stays within $1/2$ of the identity throughout the variation by (6), decreasing $\delta$ as needed. This also holds for a singleton of larger cost since $\|X_j\|\le 2g$ and $g$ is uniformly small on $J$.

These products preserve the real plane consisting of vectors $(z,\bar z)$, which $P$ identifies with $\mathbb R^2$. In this plane each piece changes the direction of any input by a uniquely chosen continuous angle of magnitude below $\pi/2$, initially zero. This remains true when the input itself varies with $s$. Partition into the greedy pieces above **at $s=1$**. Adding the angles and then applying the fixed rotation $D^n$ shows that the net lifted change in output angle from $s=0$ to $s=1$, for the Dirichlet input $(1,0)^t$ in the original coordinates, has magnitude at most $C(1+\omega(I_0))$. Returning to original real coordinates via $P$ changes this bound by at most an additive constant and possibly a sign. Indeed an invertible real linear map induces a monotone angle lift with increment $\pm\pi$ per half-turn.

Here is the counting step explicitly. Write the output in original coordinates as $(u_n,u_{n-1})^t$ from $u_{-1}=0,u_0=1$. Its angle crosses the vertical direction modulo $\pi$ precisely when $E$ is a Dirichlet eigenvalue on the block. At such a crossing the energy derivative of the angle is
$$
 -\frac{\partial_E u_n}{u_{n-1}}
  =-\frac{\sum_{j=0}^{n-1}u_j^2}{u_{n-1}^2}<0,
$$
by differentiating the recurrence and telescoping the Wronskian. Thus an eigenvalue crossing upward through $E$ gives an increasing angle through the vertical, and a downward crossing the reverse. Tangencies without crossing change neither count. The eigenvalues are simple by the recurrence. For $E$ outside the finite free Dirichlet spectrum there are finitely many crossings since $u_n$ is polynomial in $s$. Consequently the absolute change of the eigenvalue count at $E$ is at most the absolute net lifted change divided by $\pi$ plus two for endpoints. Energies excluded in this argument follow by right continuity on slightly enlarging $J$.

The expected count change is $O_J(1)$ by (5). Splitting a large Dirichlet interval into blocks of length $n$ costs at most two eigenvalues per cut in the counting function by the rank inequality. Expected block counts are identical by phase invariance. The expected normalized large-box measures converge weakly to the IDS measure, since for each fixed power the local moments agree except within bounded distance of the boundary, and spectra are uniformly bounded. Passing first at continuity points, then by right continuity, gives (7) with an additional error of at most $4/n$ from cuts in the two operators.

## Dynamics up to the inverse-power time scale

For each $\epsilon>0$ and sufficiently small $\lambda$ there is a phase set of probability at least $1-\epsilon$ on which, simultaneously for $8\le T\le n=\lfloor\lambda^{-1/H}\rfloor$,
$$
 \frac2T\int_0^\infty e^{-2t/T}
 \sum_{|j|\ge T/3}|\langle\delta_j,e^{-itH_\lambda}\delta_0\rangle|^2\,dt
 \ \ge c_\epsilon>0 .                                         \tag{8}
$$
Here $H_\lambda$ is the lattice Hamiltonian, distinct from the scalar exponent $H$. Thus the similarly averaged moments of order $p'>0$ have a lower bound $c_\epsilon(T/3)^{p'}$. There is also a time $t\le C_\epsilon T$ with at least $c_\epsilon/2$ probability that far out, by bounding the exponential tail of the time integral.

To prove this use the [transfer-to-dynamics method of Damanik and Tcheremchantsev](https://arxiv.org/abs/math-ph/0206025). At each $E\in[-1,1]$, (5) and the greedy partition bound the expected maximum log norm over **all prefixes** of length up to $n$ of the forward products from site 1 by a constant. The proof applies verbatim to each prefix since its cost is bounded by the whole cost. The fixed conjugation is uniformly conditioned here. This also works going outward from site $-1$ after reflection, since $\beta_{-j}=y+(\alpha-x)j+\alpha j(j-1)/2$ has the same phase law. Integrating over $E$ and using Markov's inequality gives a set of phases of probability at least $1-\epsilon$ where both families of products have norms at most $K_\epsilon$ on a common energy set of length at least one. For example the integrated sum of the two nonnegative maximal log norms is at most $C/\epsilon$ there, so discard energies where this sum exceeds $2C/\epsilon$.

For $z=E+i/T$ the products in either direction through length $\lfloor T\rfloor$ then have norms and inverse norms at most $K'=K_\epsilon\exp(K_\epsilon^2)$. Indeed factor the real product $P_j(E)$ out on the left of the complex prefix of length $j$. The residual product has factors
$1+(i/T)P_{j+1}(E)^{-1}e_{11}P_j(E)$
with $e_{11}$ the first coordinate projector and $P_0=1$. Determinants are one, so operator norm equals inverse norm for these two by two matrices.

Set $G_j=\langle\delta_j,(H_\lambda-z)^{-1}\delta_0\rangle$. At least one of the pairs $(G_{\pm1},G_0)$ has norm bounded below by a constant, by the source equation
$G_1+G_{-1}+(2\lambda\cos(2\pi y)-z)G_0=1$.
Outward propagation on that side with the inverse bound gives a lower bound $c/K'$ on the pair norm at every step up to $\lfloor T\rfloor$. Summing the squared norms on the last half of those steps gives $\sum_{|j|\ge T/3}|G_j|^2\ge c T/(K')^2$, since each site is counted at most twice. Finally the left side of (8) equals
$$
 \frac1{\pi T}\int_{\mathbb R}\sum_{|j|\ge T/3}|G_j(E+i/T)|^2\,dE
$$
by the one-sided Fourier transform and Plancherel. Integrating over the good energy set proves (8). The phase set can depend on $\lambda$. This is finite-time spreading and is compatible with eventual dynamical localization at each fixed coupling.

## Context and checks

[Damanik](https://arxiv.org/abs/1410.2445) surveys the problem. [Han, Lemm and Schlag](https://arxiv.org/abs/1807.00233) study the small-coupling zero-energy expansion via Weyl sums. [arXiv:2606.23316](https://arxiv.org/abs/2606.23316) treats a large-coupling regime. The argument here controls the full product at inverse-power weak-coupling scales by applying the [sewing principle](https://numdam.org/item/10.1051/ps/2011108.pdf) to the two ordered levels, with the phase moments proved above. No positive infinite-scale lower bound is inferred from growth before those scales.

Run `python -I -B check.py` with NumPy. [Output](output.txt) checks conjugation, sorted coefficients through degree two, phase orthogonality, ordered sums by independent Fourier grouping, the lifted Dirichlet count and the complex transfer identity.
