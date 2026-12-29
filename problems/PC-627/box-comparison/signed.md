# Signed energy insertions on arbitrary boxes and on the full array

Consider the subcritical zero-field ferromagnetic Ising model on
$\mathbb Z^3$ with log weight $\sum_{z,i}K_i\sigma_z\sigma_{z+e_i}$,
strictly positive $K_i$ and spins $\pm1$. Write $s=\chi\ge2$,
$G(x)=\langle\sigma_0\sigma_x\rangle$, $L_i=\max(1,\lceil\xi_i\rceil)$,
$V=\prod_iL_i$, where $\xi_i$ are the exponential correlation lengths,
and $\Gamma$ for the Hessian of the pressure per site in $K$. Constants
are uniform for $K$ in the subcritical part of a compact positive box.
For an arbitrary real vector $h$ write
$$
 E_h(z)=\sum_i h_i\left[\tfrac12\sigma_z(\sigma_{z+e_i}+\sigma_{z-e_i})
                  -G(e_i)\right],\quad
 R_h(x,y)=\langle E_h(0)\sigma_x\sigma_y\rangle,\quad
 H=h^\top\Gamma h .
$$
We prove
$$
 \boxed{\quad
 \sup_{U,W}\left|\sum_{x\in U,y\in W} R_h(x,y)\right|
 \ \le\ C s\sqrt{V H},\qquad
 \sum_{x,y}|R_h(x,y)|\ \le\ C(1+\log s)^{12}s\sqrt{V H} .
 \quad}                                                        \tag{1}
$$
The supremum includes all products of integer intervals, finite or
infinite. In particular the second bound also applies to
$\sum_w|h\cdot\nabla_K G(w)|$, by summing over $y-x=w$ first.
For nonnegative $h$ the first estimate at full space already bounds
the absolute sum by GKS. For signed $h$ the cancellation kept in
$H$ is essential. The earlier [Information (1)](../width-comparison/information.md)
bounded the full signed sum $h\cdot\nabla_K\chi$. It does not allow
restriction to arbitrary boxes by monotonicity when signs differ.

## 1. Modulated box sums

The inputs from [Planes §§1–2](../fixed-ratios/planes.md) are
$c\sqrt s\le L_i\le C s$, the plane bound
$\sum_{x_i=0}G(x)\le C s/L_i$ and monotonicity in each $|x_i|$.
The constants in the lower length bound use the infrared bound on
a compact positive coupling box. We also use [Information §§2,5](../width-comparison/information.md)
for the half-space mixing estimate and $H\ge c|h|^2$.
All the sums below at a fixed subcritical vector converge by
exponential decay.

For a lattice rectangle $B$ with sides $b_i$ between $L_i$ and $8L_i$,
let
$$
 X(p)=\sum_{x\in B}e^{ip\cdot x}\sigma_x,\qquad
 Z(p)=\sum_{x\in B}e^{ip\cdot x}E_h(x).
$$
Frequencies are reduced to $[-\pi,\pi]$, and
$m(p)=\max_i L_i|p_i|$. Uniformly over the location,
$$
 \begin{split}
 \|X(p)\|_6 &\le C\sqrt{V s},\\
 \|X(p)\|_4 &\le C\sqrt{V s}\,(1+m(p))^{-1/8},\\
 \|Z(p)\|_2 &\le C_\eta\sqrt{V H}\,(1+m(p))^\eta
                                  \qquad(\eta>0).
 \end{split}                                                    \tag{2}
$$
For the first line expand $|X|^6$ and bound each moment by GKS
with all phases removed. The unmodulated bound is the GHS moment
estimate of [Information §3](../width-comparison/information.md).
For the second, the second moment divided by $|B|$ equals the Fourier
sum of $G(x)\prod_i(1-|x_i|/b_i)_+$. Summing along a maximizing
axis $i$ first, the absolute value at any fixed transverse position
is bounded by $C/|p_i|$ times the value of the sequence at zero,
by monotonicity and the geometric sum formula. Use the plane bound
and the trivial row sum bound. This gives
$\|X\|_2^2\le C Vs/(1+m(p))$. Interpolate between the second and
sixth norms.

For the energy, fix an axis $i$ and sum on each transverse section
with its transverse phases. Write $c_j$ for the covariance at layer
separation $j$ of two such section sums, conjugating the first and
dividing by section area. The numbers are real and even by coordinate
reflections. For $j\ge2$, $c_j\ge0$ by midpoint reflection positivity.
The symmetric energy includes both orientations and may touch the
midpoint site plane at $j=2$. There is a sharper bound for the first
mode than needed for the unmodulated sum,
$$
 |c_1|\le C |h|^2\log(2+s).
$$
Indeed bond covariances are bounded by the two cross products of
spin pairs. Drop the phases, use Cauchy–Schwarz and reduce all
fixed-height squared sums of $G$ to height zero by monotonicity.
With normalized torus measures, Parseval and the infrared bound give
$$
 \sum_{x_i=0}G(x)^2
 =\int\left(\int\widehat G(q,t)\,dt\right)^2dq
 \le C\int_{[-\pi,\pi]^2}\min(\sqrt s,1/|q|)^2\,dq
 \le C'\log(2+s),
$$
where $t$ is axial and $q$ transverse. Here
$0\le\widehat G(k)\le\min(s,C/|k|^2)$.

The variance per site $c_0+2\sum_{j\ge1}(1-j/b_i)_+c_j\cos(jp_i)$
is at most the infinite axial limit at zero axial frequency plus
$C |c_1|(b_i^{-1}+p_i^2)$. Apply this along all three axes, taking
the previous limits by absolute convergence. This bounds the
variance per site by
$$
 H+C |h|^2\log(2+s)\sum_i(1/L_i+p_i^2).
$$
Now $\log(2+s)\sum_i p_i^2\le
C\log(2+s)\min(1,m(p)^2/s)\le C_\eta(1+m(p))^{2\eta}$.
This proves (2).

## 2. A bound for six independently restricted gaps

In each direction $i$, take any two coordinates $(u_i,v_i)$ from
$(x_i,y_i)$ by an integer linear transformation with determinant
$\pm1$ and entries and inverse entries of modulus at most one.
This includes the two successive signed gaps in any fixed ordering
of $0,x_i,y_i$. Let $Q$ restrict each transformed coordinate to an
integer interval $I$ of at most $L_i$ sites. Write $\rho_I=|I|/L_i$.
Pick any $(x^0,y^0)\in Q$ and put
$D=\max_i\max(|x_i^0|,|y_i^0|)/L_i$, with the maximum over $i$
applying to the whole quotient. For an absolute $\epsilon>0$,
$$
 \left|\sum_Q R_h(x,y)\right|
 \le C e^{-cD}s\sqrt{VH}\prod_I \rho_I^\epsilon .               \tag{3}
$$

Average the left sum before taking absolute values over translations
by $z\in B_0=\prod_i[0,L_i-1]$. The translated pair $(a,b)=(x+z,y+z)$
lies in fixed rectangles $B_1,B_2$ with respective lower corners
$x^0-2L,y^0-2L$ and sides $8L_i$. Subtracting $z$ and using the
six interval indicators recovers exactly the desired selection
among all $a\in B_1,b\in B_2$. Expand each indicator on the cyclic
group of order $N_i=64L_i$. This is exact after reducing modulo $N_i$,
since every transformed input differs from its value at the selected
reference point by less than $16L_i$. Thus a false periodic translate
cannot be selected. With centered frequency indices $m_I$ the
normalized Fourier coefficients have modulus at most
$$
 C\min\{\rho_I,(1+|m_I|)^{-1}\}.
$$
The phases in a term are $p\cdot a+q\cdot b-(p+q)\cdot z$.
Axis by axis the two spin frequency indices are the transpose
matrix applied to the two interval indices modulo $N_i$. Bounded
entries of its integer inverse and the triangle inequality for
circular distance give
$$
 1+\max(m(p),m(q))\asymp 1+m,\qquad
 m(p+q)\le C m,\qquad m=\max_I |m_I|.
$$
The expectation accompanying this product of coefficients is
$V^{-1}\langle X_1(p)X_2(q) Z_0(-p-q)\rangle$ using the three
rectangles above. By (2) and Hölder it is bounded by
$C s\sqrt{VH}(1+m)^{-1/8+\eta}$.

A second bound is $C s\sqrt{VH}e^{-c D}(1+m)^\eta$.
For bounded $D$ use (2). Otherwise in a maximizing direction one of
the two consecutive gaps among $0,x_i^0,y_i^0$ has length at least
$D L_i/2$. It isolates one rectangle, leaving at least $D L_i/4$
sites of separation for large $D$, including the extra energy sites.
If the energy is isolated, use centered half-space mixing
[Information (3)](../width-comparison/information.md) between it and
the spin product. If one spin sum is isolated, take its conditional
expectation given all spins in the supports of the other two factors. The projected second norm is at most
$Ce^{-cD}\sqrt{Vs}$ by mixing and centering, while the sixth norm is
at most $C\sqrt{Vs}$ by conditional Jensen. Interpolate to the third
norm, then apply Hölder with exponents $3,6,2$. Real and imaginary
parts may be treated separately.

Take the geometric mean of the bounds with $\eta=1/32$. The resulting
decay in $m$ is $(1+m)^{-1/32}$ besides $e^{-c'D}$. To sum absolutely
use
$$
 (1+m)^{-1/32}\le\prod_I(1+|m_I|)^{-1/192},\qquad
 \min(\rho,(1+j)^{-1})\le \rho^{1/384}(1+j)^{-1+1/384}.
$$
Each series converges with a uniform bound. This gives (3) with
$\epsilon=1/384$. Partition arbitrary ordinary rectangles into tiles
of side $L_i$ and clip boundary tiles. The location factors are
summable in the six tile indices. This proves the first bound in (1).

## 3. Keeping the signs of individual entries

For $|h|=1$, outside $\max_i(|x_i|,|y_i|)\le T=\lceil100 s\log(2+s)\rceil$
the total absolute mass is bounded by a constant. Indeed each bond
covariance is nonnegative and bounded by two translated products of
$G$. The plane tails of [Growth (G2)](../layer-comparison/growth.md)
and $\xi_i\le s$ when $\xi_i\ge1$ suffice. For lengths below one
the same conclusion follows directly from $S_i(n)\le S_i(0)e^{-n/\xi_i}$.
We can cover that cube by larger cells as follows.

Order $0,x_i,y_i$ separately along each axis, fixing ties by labels.
Use as coordinates the two consecutive nonnegative gaps. Each can be
restricted independently to $[0,2T]$ with zero omitted whenever the
tie order would be violated. This overcover of the cube is disjoint
across orderings. Split positive gaps in dyadic ranges $[2^j,2^{j+1})$
into eight consecutive parts as equal as possible, discarding empty
parts and clipping to $[0,2T]$. Use a singleton for zero. If a part
exceeds $L_i$ sites split it further into consecutive pieces of $L_i$
sites with the final piece clipped. Call the resulting products $Q$.

For each nonsingleton interval of length $N=\max I-\min I$ we have
$\min I\ge 2N+1$. Moving the chosen gap moves the group of labels
on the side away from zero, leaving all its internal separations
unchanged. In each bond term the other energy label lies at projection
$0,\pm1$ and is fixed. The moving group is separated from every fixed
label by at least $2N$. Therefore, as in
[Rectangles §2](../mixed-comparison/rectangles.md), the signed array
along this line is approximated with uniform error $C2^{-n}$ by a
polynomial of degree $n$. Indeed in each relevant moment the
changing transfer power is across the separating gap. The other
powers and all insertion operators remain fixed. The same works for
a simultaneous translation of two spins on the moving side, including
when they coincide. Use the analytic disk of radius $N$ about the
midpoint and the positive contraction in that reference.

Take $n=\lceil100\log(2+s)\rceil$, $\delta=C2^{-n}$. On a cell let
$A=\max_Q |R_h|$. On lines with $N\ge4n^2$, Markov's polynomial
inequality and rounding to the nearest integer bound the continuous
polynomial supremum by $2(A+\delta)$ and the derivative by
$4n^2(A+\delta)/N$. Around an absolute maximizer, retain in each
such coordinate the part within $N/(200n^2)$ of it. Freeze all
shorter coordinates at the maximizer. The product $Q'$ has at least
$c n^{-12}|Q|$ sites even at a corner. Moving one coordinate at a
time shows that all values there have the same sign and absolute
value at least $A/2$ if $A>100\delta$. In all cases
$$
 \sum_Q |R_h|
 \le C n^{12}\left|\sum_{Q'}R_h\right|+100\delta |Q| .
$$
Apply (3) on $Q'$ using the upper bounds for widths from $Q$.
Any choice of reference in $Q'$ has $D\ge c\max_I(\min I/L_i)$
with the corresponding axis $i$ in each quotient, since each gap
is at most twice the larger absolute site coordinate on its axis.

For one gap the sum of $\rho_I^\epsilon e^{-c\min I/L_i}$ is bounded
independently of $s$. Below scale $L_i$ this is a geometric sum in
$2^j/L_i$ with at most eight pieces per range. At larger scales the
counts per range are $O(1+2^j/L_i)$ with exponential decay. Divide
the location exponent between the six factors, then sum over the
finitely many orderings. The accumulated error $O(\delta(1+T)^6)$ is
bounded and $H\ge c$ at $|h|=1$. Homogeneity proves (1).

## 4. A directional consequence

At fixed shape $J$ put $r=J\cdot\nabla_K s$ and
$a=(\nabla_K s)/r$. Write $R$ for the vector of three arrays.
Then $R-a R_J$ is the signed error after assigning to every
spatial pair the same proportions as in the total response.
Taking $h=e_i-a_iJ$ in (1) bounds its $i$th component using
$h^\top\Gamma h$. On any set where $R_J>0$, the local vector
$R/R_J$ is defined. For example
$$
 \mathbb E_{R_J/r}\left|\frac{R_i}{R_J}-a_i\right|
 \le C(1+\log s)^{12}\frac{s\sqrt{V(e_i-a_iJ)^\top\Gamma(e_i-a_iJ)}}{r}.
$$
The expectation uses the actual mixed response at the fixed shape.
The estimates do not show that the right side decays. They do not
compare the radial normalizations at two fixed ratios.

## 5. Narrow regions and a weighted variant

Write
$$
 d(x,y)=\max_i \frac{\max(|x_i|,|y_i|)}{L_i},\qquad
 r(x,y)=\min\left(1,\min_i\frac{1+\min(|x_i|,|y_i|,|x_i-y_i|)}{L_i}\right).
$$
For every $0<a<1/2$ there is $c_a>0$ such that
$$
 \boxed{\quad
 \sum_{x,y} e^{c_a d(x,y)} r(x,y)^{-a}|R_h(x,y)|
 \ \le\ C_a(1+\log s)^{12}s\sqrt{VH}.
 \quad}                                                        \tag{4}
$$
For a hard box as in (3), one also obtains
$$
 \left|\sum_Q R_h\right|\le
 C_a e^{-c_a D}s\sqrt{VH}\left(\min_I\rho_I\right)^a
 \prod_I\rho_I^{\delta_a}                                     \tag{5}
$$
with some $\delta_a>0$. For ordinary boxes allowing longer sides,
replace $\rho_I$ by $\min(1,|I|/L_i)$ in (5), remove the product
and take $D=\inf_{(x,y)\in Q}d(x,y)$. This follows by partitioning
into the same tiles as in §2. Keep half the exponential for summation,
decreasing $c_a$ if necessary.

Indeed all fixed finite $L^p$ norms of each modulated spin sum
are bounded by $C_p\sqrt{Vs}$ by using the next even moment in §1.
In the expectation after Fourier expansion, take the spin sum at the
larger frequency in $L^p$ with $p>2$ as close to two as needed, and
the other in $L^{2p/(p-2)}$. Keep the energy in $L^2$. For $2<p<6$,
interpolation between two and six gives a decay exponent
$\tfrac12(3/p-1/2)$ on the first spin sum. Take a geometric
interpolation with a sufficiently small positive weight on the
distant-rectangle bound of §2. By taking $\eta$ in (2) small,
the opposite frequency decay is now $(1+m)^{-b}$ for some
$a<b<1/2$, retaining $e^{-c_aD}$. Assign $a$ of the decay to
one narrowest interval and split the remaining exponent evenly
among all six. In the coefficient estimate extract a factor
$\rho_I^{\delta_a}$ from each and an additional $\rho_I^a$ from
that narrowest interval, with $\delta_a=(b-a)/12$. The six series
remain absolutely summable. This proves (5).

On a gap cell of §3 one has $r(x,y)\ge c\min_I\rho_I$ because
the smallest of the three absolute distances on an axis equals
the smaller consecutive gap. Also $d(x,y)\le D+C$ throughout that
cell using any reference in its subcell $Q'$. Apply (5) on $Q'$,
bounding its widths above by those of the parent. The factors
$(\min_I\rho_I)^a$ and half the exponential pay for the weights
in (4). The positive exponents $\delta_a$ suffice to sum over all
cells as before. To justify the small error uniformly, truncate
instead at $|x_i|,|y_i|\le T_i=\lceil 100 L_i\log(2+s)\rceil$
on each axis and restrict the two gaps to $[0,2T_i]$. Then
each coordinate on the overcover is bounded in magnitude by $4T_i$
because two consecutive gaps of size $2T_i$ can add. Thus
$d\le404\log(2+s)$ and $r^{-a}\le (Cs)^{1/2}$.
Take $c_a\le 1/100$ and decrease it if needed. The previous
$\delta(1+\max T_i)^6$ multiplied by these weights is bounded
by $C(2+s)^{-100\log 2+6+4.04+1/2}\log^6(2+s)=o(1)$.
Outside the truncation use the plane tails at each axis and
sum the exponential tail with this smaller weight. Indeed a pair
of independent row samples, even after a unit shift, has
$\Pr(d>u)\le C e^{-u}$ for $u\ge2$ by the same plane bounds.
Multiplication by $Cs^{5/2}$ to cover the product mass and
$r^{-a}$ leaves a bounded error.

In particular let $h=J$, $v=\partial_\beta\log\chi$ at $K=\beta J$.
The law $Q(x,y)=R_J(x,y)/(sv)$ obeys
$$
 Q\{r\le u\}\le C_a(1+\log s)^{12}u^a
               \sqrt{VJ^\top\Gamma J}/v\qquad(0<u<1).
$$
For a sharper estimate on the thermal marginals see [Strips](strips.md).
If one set of narrow layers carries a fixed positive mass,
then $VJ^\top\Gamma J/v^2$ must exceed a constant times
$u^{-2a}(1+\log s)^{-24}$. The argument uses only the ordinary
thermal covariance. It gives no upper bound on this ratio.

## 6. Finite check

Run [check_signed.py](check_signed.py) with Python 3.10 or newer.
It first enumerates a $3\times2\times2$ torus with relative aligned
bond weights $2,3,5$ and the signed direction $(4,-3,-1)$. The
symmetrized insertion is doubled to use integers. On a slice having
both signs of the mixed covariance it checks the common translation,
transpose frequency map and recovery of each selected pair. The
cyclic DFT algebra is tested in the field modulo $65537$, without
testing the sizes of the Fourier coefficients. A separate enumeration
checks the gap partition including ties. These checks do not address
the analytic bounds or infinite-volume limit.
