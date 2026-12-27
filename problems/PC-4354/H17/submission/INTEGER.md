# A fixed-coupling integer test and the scales reached

We use the chord cost defined in [FIXED.md](FIXED.md). If the energy $e$ is affine on $[0,r]$, the cost in (F1) is zero for every $0<\delta<r$ with $y=0$. The converse already follows from one interior equality. The question is how to certify equality, as opposed to a small gap. Here is an integer formulation and an explicit family of partial witnesses. No result on phase separation by Goel enters the argument.

## 1. Exact equivalence with an unbounded sequence of tests

Fix a nonnegative rational $U=A/B$ in hopping units, $A,B$ integers and $B>0$, and a rational $0<r\le1$. Use the open $l\times l$ square, $N=l^2$, and denote its centered many-body Hamiltonian by $H_l$, total deficit by $Q$. Let $g_l(d)$ be the minimum energy per site at **mean** deficit $dN$, minimizing over mixtures of fixed counts. This is the lower convex envelope of the integer count minima. It satisfies
$$
 e(d)\le g_l(d)\le e(d)+4/l\qquad(-1\le d\le1).
 \tag{1}
$$
Indeed, on arbitrarily large compatible even tori repeat two fixed-count minimizing boxes in proportions approaching the chosen mixing weights. The cross terms have zero expectation. For the opposite inequality cut the large torus into open squares, paying at most two per deleted bond and deleting $2/l$ bonds per site. Apply convexity in the box counts. Both arguments hold for each fixed $l$ before taking $l$ large. In particular
$$
 \left|\frac{g_l(0)+g_l(r)}2-g_l(r/2)
 -\left(\frac{e(0)+e(r)}2-e(r/2)\right)\right|\le4/l .
$$

**Test at scale $l$.** Require integers $s,t_0$ such that
$$
 M_l=2B(l H_l-s Q),\qquad M_l-t_0 I\succeq0 .
 \tag{2}
$$
Require in addition two rational mixtures of nonzero integer vectors of definite count, of mean deficits $0$ and $rN$, respectively, both of mean $M_l$ at most
$$
 t_0+10B l^2+2 .
 \tag{3}
$$
Integer vectors here mean that their occupation-basis coefficients before normalization are integers. Each expectation is the quadratic form divided by the squared norm. Every test is rational, including (2) by exact elimination or principal minors. The size is not claimed to be small. An analytic operator lower bound may replace explicit matrix elimination.

**Claim.** $d_*(U)\ge r$ if and only if (2)–(3) hold on an unbounded sequence of $l$ at the **same** $U,r$. A positive result would in fact supply the tests at every scale.

* Necessity. Choose $s$ nearest $l\mu$ with $\mu=e'_+(0)$, the slope on the affine interval. Then $e(d)-(s/l)d\ge e(0)-1/(2l)$ for every feasible density, including negative values. The mean-count minima at both endpoints give $g_l(d)-(s/l)d\le e(0)+4/l+1/(2l)$. Thus by (1) the two endpoint excesses above the grand minimum per site are at most $5/l$. Take $t_0=\lfloor\lambda_{\min}(M_l)\rfloor$. This rounding costs less than one in (3). At a rational mean the lower convex envelope uses one or two integer counts in rational proportions. The matrices are real symmetric. Approximate each of the real minimizing vectors within its count sector by a normalized integer vector using less than one further unit of energy error in (3).
* Sufficiency. The affine lower bound $d\mapsto (s/l)d+t_0/(2Bl^3)$ holds for $g_l$. At the two endpoints the excess above it is at most $5/l+1/(Bl^3)$. Hence the thermodynamic chord gap at $r/2$ is at most $9/l+1/(Bl^3)$ by (1). Along unbounded $l$ this gives zero. Convexity then gives the full interval, with no convergence requirement on the selected fields.

This test concerns the zero-temperature canonical thermodynamic energy, with total spin unrestricted. No finite list of successes suffices for the implication just proved.

## 2. An explicit family reaching $l=U/2$

Fix any **even** integer $n\ge8$ and use the parameters
$$
 U=n^4/4,\quad r=1/n^2,\quad z=U/2,\quad w=U-9,\quad B=1.
$$
For every multiple $l$ of $n$ up to and including $n^4/8$ the following integers and product vectors satisfy (2)–(3),
$$
 s=\left\lfloor l(z-4-7/w)\right\rfloor,\qquad
 t_0=-\left\lceil10 l^3/w\right\rceil .
 \tag{4}
$$

**Lower witness.** The star estimate in [ENDPOINT.md, Section 2](ENDPOINT.md) works on the open graph. It uses only degree at most four. To spell out what is needed, in the sector of $q\ge0$ net holes and $D$ doubles there are $q+2D$ nonsingles. Moves preserving $D$ cost at most $4(q+2D)$ by the row bound. The part converting an adjacent singlet to a double and an empty site costs at most
$$
 (U-8)\langle D\rangle+(5N+7q)/w .
$$
Here $D$ is an operator in the full sector. The conversion bound follows by weighting the squared inverse amplitude at a new double by the reciprocal of its number of empty neighbors and using $2\sum_{y\sim x}S_{xy}\le j+1$ on a single center with $j$ single neighbors. The inequality $(1+p)(5-p)\le5+3p$ counts $p$ empty neighbors of the source. The residual double coefficient $w+2/w$ is at most $U-8$. Combining these terms with $zq+UD$ proves
$$
 H_l\ge (z-4-7/w)|Q|-5N/w .
 \tag{5}
$$
Both-spin particle-hole conjugation gives the negative sectors. Since $0\le s/l\le z-4-7/w$, (5) gives (2) with (4). There is no truncation of fermionic occupation sectors.

**Upper witnesses.** The half-filled all-up product has energy zero. For the other trial tile the square by $n\times n$ boxes with all up spins except one missing electron per box. In the up-filled reference vector apply
$$
 \sum_{i,j=1}^n(-1)^{i+j}u_i u_j c_{ij,\uparrow},\qquad
 u_i=i(n+1-i),
$$
on each box, fixing an order of the boxes. These operators give integer Fock coefficients including the signs from annihilation. The full band has trace zero. Removing a mode costs the negative of its hopping expectation, and the alternating sign reverses the hopping. Equivalently the one-hole hopping on the smooth weights is the negative adjacency. Each box is at definite count, so interbox hopping has zero mean. With $u_0=u_{n+1}=0$,
$$
 2u_i-u_{i-1}-u_{i+1}=2,\qquad
 \sum_{i=1}^n u_i=\frac{n(n+1)(n+2)}6,\qquad
 \sum_{i=1}^n u_i^2=\frac{n(n+1)(n+2)(n^2+2n+2)}{30}.
$$
The last identities follow by finite differences of the polynomial sums of powers, or by expanding $i(n+1-i)$. Thus the centered energy per hole is $z-4+20/(n^2+2n+2)$, with no double occupation. The mean grand excess per site above the real lower bound $-5/w$ for both trials is bounded by
$$
 D_{n,l}=\frac5w+\frac1{n^2}\left(\frac{20}{n^2+2n+2}+\frac7w+\frac1l\right).
$$
It suffices that $lD_{n,l}\le5$. This left side increases with $l$, so take $l=n^4/8$. Multiplying $5/l-D_{n,l}$ there by $n^6(n^4-36)(n^2+2n+2)$ gives, for $v=n-8$,
$$
 40v^7+2244v^6+53880v^5+716968v^4+
 5701056v^3+27026400v^2+70496320v+77696064 .
$$
All coefficients are positive. This proves (3), including the rounding of (4). The [integer verifier](check_pressure.py) regenerates this polynomial, checks the one-hole signs, and prints the range reached. At $n=8$, $U=1024$, $r=1/64$ the same explicit witnesses also pass for every multiple of eight through $560$, and fail the upper test at $568$. This is a failure of those witnesses. It says nothing about the existence of better ones at that scale.

## 3. The residual obstruction and an unconditional bound at fixed $U$

Put $A_n=20/(n^2+2n+2)$ and
$$
 J(\delta;r)=(1-\delta/r)e(0)+(\delta/r)e(r)-e(\delta).
$$
For fixed $n$ the argument yields the following genuine bound at the thermodynamic limit, for $0\le\delta\le r$,
$$
 0\le J(\delta;r)\le
 \min\left\{\frac5w+\delta(A_n+7/w),\
 \frac{\delta}{r}\left(\frac5w+r(A_n+25/U)\right)\right\}.
 \tag{6}
$$
For the first estimate use $e(0)\le0$, $e(r)\le r(z-4+A_n)$ and (5) at $\delta$. For the second one use $e(0)\ge-5/w$ and the [induced-sector estimate](EXCESS.md) giving
$$
 e(\delta)\ge e(0)+\delta\sqrt{z^2-8z-8}.
$$
In fact $z-4-\sqrt{z^2-8z-8}=24/(z-4+\sqrt{z^2-8z-8})\le25/U$ since $U\ge1024$ and $\sqrt{z^2-8z-8}\ge z-5$. These arguments keep track of the intercept separately. Equation (6) can be read as an upper bound on the [energy cost of a prescribed charge contrast](FIXED.md).

Neither term tends to zero at fixed $n$ and fixed interior $\delta$. In the explicit certificate above the cost for a fixed $n$ has a positive bulk term. Even the chosen half-filled vector fails (3) eventually with the stated $t_0$. Increasing $n$ increases both the tested box size and the coupling, and decreases the proposed interval. This operation **does not** prove a nonzero interval at any fixed finite coupling.

## 4. Second attempt with the exact half-filled energy as reference

We can extend the size range without using any other phase separation paper. This step proves **existence** of rational witnesses by approximation. It does not compute the exponentially large matrices at the largest sizes. Let $\gamma=\sqrt{z^2-8z-8}$ and let $E_l(0)$ denote the open-square centered minimum at half filling. Take
$$
 s=\lfloor l\gamma\rfloor,\qquad t_0=\lfloor2lE_l(0)\rfloor.
$$
By [EXCESS.md, (1)](EXCESS.md) on the open square, $H_l-(s/l)Q$ has its minimum exactly at half filling. The open square embeds as an induced graph in an even torus. The same conclusion holds by taking $\gamma_0=z-4-3/125$ in place of $\gamma$ for $U=1024$, since $\gamma_0$ is positive and $\gamma_0^2<\gamma^2$.

For $r\le x\le\pi/4$ take the fully polarized state missing a disk of modes of radius $\sqrt{4\pi x}$ around the band top. First form the infinite-volume one-body matrix by the normalized Fourier integral. Equivalently take reduced states of larger and larger polarized tori on this fixed square and pass to a convergent subsequence. The mean deficit is $x l^2$. If $K_x$ is the kinetic energy per site, then
$$
 -4x\le K_x\le-4x+2\pi x^2
$$
by integrating the dispersion as in [ENDPOINT.md, Section 4](ENDPOINT.md). The open restriction keeps the fraction $1-1/l$ of bonds in each direction, so its kinetic energy per site is at most $-4x+2\pi x^2+4x/l$. The centered potential per site is $zx$.

Mix the restriction with weight $r/x$ and the true half-filled minimizer with the remaining weight. The mean deficit density is exactly $r$. Since $E_l(0)/l^2\ge-5/w$ by (5), the mean excess per site for the field $s/l$ is at most
$$
 r\left(z-4-\gamma+2\pi x+\frac{5}{wx}+\frac5l\right) .
 \tag{7}
$$
When using a smaller reference field replace $\gamma$ accordingly. In particular whenever this is at most $5/l$, the argument in Section 1 using the convex envelope and rounding gives (2)–(3). Rationality of the disk wave functions is unnecessary. Only the rational mean $r$ and a strict approximation of an attained two-sector minimum are needed. The integer $t_0$ in this argument is defined spectrally. The explicit $t_0$ in (4) is computable directly.

* For every even $n\ge8$, $x=9/(5n^2)$ bounds the constant part of the parentheses in (7) by $A/n^2$, where
$$
 A=\frac{44}{7}\frac95 +\frac{100}{9}\frac{4096}{4060}+\frac{100}{64}
   =\frac{3520471}{146160},\qquad A/5+5/64<5.
$$
  Thus **all** integer sizes $l\le n^4/5$ have witnesses, without a divisibility condition.
* At $U=1024$, $r=1/64$, take $x=7/250$ and the rational $\gamma_0$ above. The constant in parentheses is at most
$$
 3/125+(44/7)(7/250)+5/(1015\cdot7/250)=2671/7105 .
$$
  Thus the sufficient test is $2671l\le315\cdot7105$, which holds through $837$. At $838$ this particular estimate no longer certifies success. It does not show failure of the test itself.

**Retaining the exact field rounding.** At the same $U,r,x$ we can reach every $l\le846$. The alternating cosine estimate through order six bounds the kinetic energy per missing electron by $-4+D$, where
$$
 D=2\pi x-\pi^2x^2/3+\pi^3x^3/36\le D_+=12194831/70312500 .
$$
For a uniform disk of radius $a=\sqrt{4\pi x}$ the means of $|k|^2$, $k_1^4+k_2^4$ and $k_1^6+k_2^6$ are $a^2/2$, $a^4/4$, $5a^6/32$ by radial integration and the elementary even moments of sine and cosine. Multiply them by $1,-1/12,1/360$, respectively. The cubic polynomial in $\pi x$ is increasing on $[0,1]$, giving the rational bound by $\pi<22/7$. The seventh and higher order remainder estimate used here follows by the alternating tail starting with the eighth power, since $a<1$.

Use $s=\lfloor\gamma l\rfloor$. Since $846(508-\gamma)\le20$, the integer $508l-s$ is at most 20 throughout the range. Thus the sufficient test, multiplying the per-site bound by $64l$, becomes
$$
 (l-1)D_+ +4+20+\frac{5l}{1015x}
 \le 845D_++24+\frac{5\cdot846}{1015x}<320 .
$$
The left side of the actual estimate with the same $D_+$ and exact field rounding exceeds 320 at $847$ because the field loss becomes 21. This last comparison concerns the sufficient bound, not the true variational minimum.

Using the same polarized construction for $0\le\delta\le r$ after taking the thermodynamic limit yields another unconditional upper bound, which can improve (6) after choosing $x$,
$$
 0\le J(\delta;r)\le \delta\left(z-4-\gamma+2\pi x+\frac5{wx}\right).
 \tag{8}
$$
Indeed apply the mixture at $r$, using the half-filled energy as the intercept, and use $e(\delta)\ge e(0)+\gamma\delta$. At the example parameters this gives $J(\delta;1/64)\le(2671/7105)\delta$. The optimized $x=\sqrt{5/(2\pi w)}$ is admissible when $r$ is at most this $x$.

**Why this route stops.** For every fixed finite coupling the second trial mixture itself has excess at least $r(z-4-\gamma)>0$ per site at the chosen field. The kinetic cost per polarized hole is at least $-4$, $E_l(0)\le0$, and $s/l\le\gamma<z-4$. Thus its bulk error cannot vanish by increasing the box size. It is still possible that a different trial or the actual two-sector minimum passes. A proof by this route would need a field approaching the true tangent and a trial with vanishing excess per site at positive density.

## 5. Combining two operator inequalities

A useful refinement works for every even $n\ge8$. Take $\tau=35/64$, $x=r/\tau$ and
$$
 \sigma=(1-\tau)(z-4-25/U)+\tau(z-4-7/w),\qquad s=\lfloor l\sigma\rfloor,
 \qquad t_0=\left\lfloor 2l\left[(1-\tau)E_l(0)-5\tau N/w\right]\right\rfloor.
$$
Combine the lower bound $H_l\ge E_l(0)+(z-4-25/U)|Q|$ with (5) in proportions $1-\tau,\tau$. This proves (2). In the upper trial at $r$ use the same weights for the true half-filled state and the restricted band state of deficit density $x$. Now the unknown half-filled energy cancels from the comparison at $r$. At the zero endpoint the excess per site before integer rounding is at most $5\tau/w$, since $E_l(0)\le0$. As in Section 1, the two units in (3) cover the floor of $t_0$ and rational approximation.

Let $D_x$ be any upper estimate on $K_x/x+4$ as above. It suffices to check
$$
 l\tau\le w,\qquad
 4+(l-1)D_x+5l/(wx)+\lceil l(z-4-\sigma)\rceil\le 5n^2.
 \tag{9}
$$
With $D_x=2\pi x$ and $l\le5U/6$, the second left side divided by $n^2$ is at most
$$
 \frac5{n^2}+\frac56\left[\frac{\pi}{2\tau}+
 5\tau\frac{U}{w}+\frac{25(1-\tau)+7\tau U/w}{n^2}\right].
$$
This decreases in $n$ since $U/w=1+9/(U-9)$. At $n=8$ and $\pi$ replaced by $22/7$ it is less than five. The first inequality holds since $\tau<1$ and $w/U\ge1015/1024$. Thus every integer $l\le5U/6$ is covered.

For $U=1024$, $r=1/64$, $x=1/35$ take $D_x=2y-y^2/3+y^3/36$, $y=(355/113)x$, using the [rational enclosure of $\pi$](check_endpoint.py). At $l=868$ the ceiling in (9) is 13 and the second inequality has slack $2125857053/172229957508$. All smaller sizes pass by monotonicity. At $l=869$ this sufficient estimate fails. The test still involves the floor of an unknown ground energy. The small executable verifies the bounds proving existence of witnesses, not a diagonalization of an $868$ by $868$ lattice.

This refinement cannot turn the construction into a proof at unbounded $l$ for fixed $U$. Its field still lies strictly below $z-4$, and even relative to the **actual** grand minimum the mixture has excess at least $r(z-4-\sigma)$ per site by comparison with the half-filled state. This is a limitation of the chosen trial and field together.

## 6. An exact check on the logic of the limits

A convex scalar example illustrates what the missing estimate must exclude. For $0<a<1$, let
$$
 f_a(x)=\begin{cases}
 k x+x^2/2,&0\le x\le a,\\
 (k+a)x-a^2/2,&a\le x\le1 ,
 \end{cases}\qquad k\ge0.
$$
Both branches and their derivatives agree at $a$. This energy is affine throughout $[a,1]$, has a right derivative $k$ at zero and differs from $kx$ by at most $ax$. The extended outer line misses the origin by only $a^2/2$. Nevertheless for $0<r\le a$ its midpoint chord gap is $r^2/8>0$. No affine interval starts at zero. One may take $a=2^{-j}$ with $j$ arbitrarily large but fixed. A supporting-line argument using only the slope approximation or affinity between positive densities cannot finish the proof. This is a counterexample to the abstract inference only.
