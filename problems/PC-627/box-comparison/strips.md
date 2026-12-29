# A square-summable axial marginal with the endpoint exponent

Use [Signed](signed.md) notation. The local energy has both orientations
of each incident bond. Let $R_h$ be its mixed response for coefficients
$h\in\mathbb R^3$, $H=h^\top\Gamma h$ the bulk energy variance per site,
$L_j=\max(1,\lceil\xi_j\rceil)$ and $V=\prod L_j$.
For every axis $i$, write
$$
 b_{h,i}(n)=\sum_{x_i=n,\ y\in\mathbb Z^3} R_h(x,y).
$$
For a fixed positive shape and all large subcritical $s=\chi$ we get
$$
 \boxed{\quad
 \sum_{n\in\mathbb Z}e^{c|n|/L_i}|b_{h,i}(n)|^2
 \le C s^2 V H/L_i .\quad}                                     \tag{1}
$$
For nonnegative $h$ the same upper bound holds when one restricts
$x,y$ to any subset of the pairs, by GKS. The
estimate concerns the signed sum at each $n$ before squaring.

Take $h=J$, $v=\partial_\beta\log\chi$, $U=\sum_j J_j G(e_j)$ and
$$
 \Theta(s)=V(s)U'(\beta)/v(s)^2,\qquad Q=R_J/(sv).
$$
Then $H=U'(\beta)$, $Q$ is a probability, and $\Theta\gtrsim1$
by [Information (1)](../width-comparison/information.md).
For **any** finite set of heights $B$, Cauchy–Schwarz gives
$$
 Q\{x_i\in B\}\le C\sqrt{\Theta(s)|B|/L_i}.
 \tag{2}
$$
The same holds for the second endpoint. Thus a fraction $p_0>0$ of
the signal on a proportion $\delta$ of the layers forces
$\Theta\ge c p_0^2/\delta$. This is an energy cost for a thin
partner box, even when the chosen heights form no interval.

## 1. A vector of spin sums

Let $B_X$ be a lattice rectangle with sides $\le 4L_j$. Choose
$N=16L_i$ and write $\omega_m=2\pi m/N$ reduced to $[-\pi,\pi]$.
Put $X_m=\sum_{a\in B_X} e^{i\omega_m a_i}\sigma_a$.
The following estimates take the Euclidean norm over **all**
frequencies before the probability norm:
$$
 \left\|\left(\sum_m|X_m|^2\right)^{1/2}\right\|_6\lesssim\sqrt{Vs},
 \qquad
 \left\|\left(\sum_m\omega_m^2 |X_m|^2\right)^{1/2}\right\|_2^2
       \lesssim Vs( L_i/s+1/L_i).                              \tag{3}
$$
Indeed by Parseval the first square sum is $N\sum_l S_l^2$, with
$S_l$ the spin sum over the section at height $l$. Let $A$ be
its transverse area. By GHS for nonnegative spin sums and the
plane estimate, $\|S_l\|_6^2\lesssim\langle S_l^2\rangle
\le A B_i\lesssim A s/L_i$. Sum these bounds by the triangle
inequality in $L^3$, using $A\lesssim V/L_i$.

For the second use $\omega^2\lesssim |e^{i\omega}-1|^2$
and Parseval on cyclic first differences of the zero-padded sections.
At the two boundary jumps use the preceding second moment estimate.
For consecutive nonempty sections
$$
 \mathbb E (S_l-S_{l+1})^2
 \le 2 A\sum_{z_i=0}[G(z)-G(z+e_i)]\lesssim A.
$$
The differences are nonnegative by coordinate monotonicity.
The last bound follows from
$\int(1-\cos u)\widehat G(ue_i)\,du/(2\pi)\lesssim1$
by the infrared bound as in [Contacts (2)](../mixed-comparison/contacts.md).
This proves (3), including clipped rectangles of one plane.

Write $w_m=1+\sqrt{\log(2+s)}|\omega_m|$. Then
$$
 \left\|\left(\sum_m w_m^2|X_m|^2\right)^{1/2}\right\|_4
 \lesssim\sqrt{Vs}.                                             \tag{4}
$$
Indeed $L_i\gtrsim\sqrt s$ and $L_i\lesssim s^{25/26}$ by
[Planes (4)](../fixed-ratios/planes.md). Interpolate the second
quantity of (3) between the second and sixth norms, the latter
bounded by $\pi$ times the first quantity in (3). The resulting
power saving absorbs the logarithm. For $h=J$ alone one can
take $w_m=1$ throughout since the energy covariances are nonnegative.

## 2. A test on an arbitrary subset of layers

Take $B_0=\prod_j[0,L_j-1]$ on the integer lattice.
Let $(a_n)$ be an arbitrary finitely supported real sequence.
Take arbitrary rectangles $B_X,B_Y$ with sides at most $4L_j$,
and $B_Z$ a full translate of $B_0$. For the next bound, $D$ is
computed from representative displacements $x^0=a^0-z^0$,
$y^0=b^0-z^0$ in the three boxes. Use $Y$ for the unmodulated
spin sum on $B_Y$, and $Z_m$ for the energy sum on $B_Z$ at
frequency $\omega_m e_i$. For any weights $a$ restricted to the
possible differences in height $a_i'-z_i$, the length of the
difference interval is less than $N$. Extend by zero modulo $N$.
Write $\widehat a_m$ for the normalized DFT, so
$\|\widehat a\|_2\le\|a\|_2/\sqrt N$. Then
$$
 \left|\frac1V\sum_{z\in B_Z,x'\in B_X,y'\in B_Y}
 a_{x'_i-z_i}\langle E_h(z)\sigma_{x'}\sigma_{y'}\rangle\right|
 \le C e^{-cD}s\sqrt{VH}\ \|a\|_2/\sqrt{L_i}.                  \tag{5}
$$
In fact the expression inside the modulus is
$V^{-1}\sum_m\widehat a_m\langle X_m Y Z_{-m}\rangle$.
By [Signed §1](signed.md),
$\|Z_{-m}\|_2\le C w_m\sqrt{VH}$. At bounded $D$, apply
Cauchy–Schwarz in probability then in $m$ and use
$$
 \left(\sum_m w_m^2\|X_m Y\|_2^2\right)^{1/2}
 \le \left\|\left(\sum_m w_m^2|X_m|^2\right)^{1/2}\right\|_4\|Y\|_4
 \lesssim Vs .
$$
For large $D$ one box is isolated by an axial gap at least
$c D L_j$ including the support of the energy, as in
[Signed §2](signed.md). If it is the energy, centered half-space
mixing gives the extra exponential in every covariance. For an
isolated spin box condition its spin sum, or its whole frequency
vector, on the opposite half-space containing the other two boxes.
The second norm of this projection contracts by $Ce^{-cD}$ by
[Information (3)](../width-comparison/information.md), also for
the vector by summing squares. Its fourth norm does not increase
by conditional Jensen. Interpolation gives an exponential gain in
the third norm. If $X$ is isolated, use the projected vector in
the third norm and $Y$ in the sixth. If $Y$ is isolated use its
projection in the fourth norm (interpolate its second and sixth)
and the vector in (4). This proves (5).

For the full signed marginal, tile the variables **after translation**,
that is $x',y'$ independently in the full space, keeping $z\in B_0$.
Each translated sum has the same value and the exponential factors
in (5) are summable over tile locations. Duality gives the
unweighted square bound. To obtain the exponential, use (5) on
$a_n e^{c'|n|/L_i}$ on each difference interval, where that
extra factor costs at most $\exp(c'(D+8))$. Choose $c'$ small.
For $h=J$, the restricted version also follows by positivity.

## 3. Joint projections of both positions

For sets of axes $I,J'$ put $L_I=\prod_{i\in I}L_i$ and
$C_I=\sum_{z:z_I=0}G(z)$, so $C_\varnothing=s$. For
$|I|,|J'|\le1$ and arbitrary signed $h$ we have
$$
 \boxed{\quad
 \sum_{n,l} e^{c(|n|_L+|l|_L)}
 \left|\sum_{x_I=n,\ y_{J'}=l}R_h(x,y)\right|^2
 \le C V H C_I C_{J'}.\quad}                                   \tag{8}
$$
Here $|n|_L=\sum_{i\in I}|n_i|/L_i$ with the analogous convention
for $l$. The projected axes may coincide. For nonnegative $h$,
(8) holds for **all** sets of axes. Thus the thermal probability
of any finite set $B$ of height pairs on axes $i,j$ is bounded by
$C\sqrt{\Theta |B|/(L_i L_j)}$. Taking both projections full
bounds the exponentially weighted squared mass of the entire
thermal response array by $CVH$.

In the signed case with one axis on each side use the two-dimensional
DFT of the test $a_{n,l}$, with $N_i=16L_i$ and $N_j=16L_j$.
The three sums in (5) become $X_m,Y_r,Z_{-m,-r}$, with energy
frequency $-\omega_m e_i-\omega_r e_j$ and weight bounded by
$C w_m w_r$. The $L^6$ version of (4) follows by using $L^8$
in place of $L^6$ for the unweighted vector in (3) and interpolating
the gradient between $L^2$ and $L^8$. These even moment bounds
follow from GHS as before. Thus the sum over $m,r$ of the squares
of the weighted product norms is bounded by Hölder applied to
the two Euclidean norms, since
$$
 \sum_{m,r} w_m^2 w_r^2 |X_m Y_r|^2
 = \left(\sum_m w_m^2|X_m|^2\right)
   \left(\sum_r w_r^2|Y_r|^2\right).
$$
For large $D$ use the third norm for an isolated projected vector
and the sixth for the other. An isolated energy is treated as in (5).
The dual factor is now $(N_iN_j)^{-1/2}$. Use
$C_{\{i\}}=B_i\asymp s/L_i$.

For $h\ge0$ no frequency weights are needed. The unweighted
version of (3) for a vector indexed by all frequencies on $I$
has squared sixth norm bounded by $C L_I V C_I$.
Indeed each section of transverse size $A$ has spin-sum variance
at most $A C_I$. The sum of section sizes is at most $64V$,
and Parseval contributes $16^{|I|} L_I$. The same bound holds
on the other projection. Here $\|Z\|_2^2\le VH$ for every mode.
Cancel $L_I L_{J'}$ from the two squared spin bounds against
the squared DFT factor before summing the tile estimates. This
proves (8), also with empty projections.

For $h=J$ this also gives a bound with no logarithmic loss on
the negative moments of the closest coordinate gap. With $d,r$ as in
[Signed §5](signed.md), for every $0<a<1/2$ and small enough $c'>0$,
$$
 \mathbb E_Q\,e^{c'd(x,y)}r(x,y)^{-a}\le C_a\sqrt{\Theta}.
                                                                  \tag{9}
$$
To keep the exponential on the **full** distance, first multiply
each tile in (5) and its two-projection version by
$\exp(c'(D+8))$, as above. Since all entries are nonnegative, this
proves (8) for $R_J(x,y)e^{c'd(x,y)}$ with smaller exponential
weights on the left. For a coordinate of one site, (1) now bounds
the weighted mass with $1+|x_i|\le u L_i$ by
$C\sqrt{u\Theta}$. For the difference use (8) with both heights
on the same axis. The sum of the inverse exponential weights over
$1+|n-l|\le u L_i$ is at most $C u L_i^2$, by summing first over
$l$ at fixed $n$. The same holds with $||n|-|l||$ instead of
$|n-l|$. Cauchy–Schwarz again gives $C\sqrt{u\Theta}$.
Sum the resulting nine bounds dyadically over $u\le1$, including
the uncut exponential moment from empty projections. This proves
(9), even with absolute-coordinate gaps.

## 4. Consequences at fixed and averaged susceptibility

At a level with $g_B(t)>M^\kappa g_A(t)$ in the notation of
[Dense §3](dense.md), the lower cutoff on every coordinate of
$H'$ in §7 there may be increased to
$$
 c_0 \xi_i\max\{g_B(t)/t,\ \Theta_B(t^2)^{-1}\}.                 \tag{6}
$$
Indeed (2) bounds the additional cost by $O(\sqrt{c_0})$ if
the new cutoff exceeds one, and otherwise at most the zero layer
is lost, already removed. Choose $c_0$ sufficiently small.
The upper cutoff $2\xi_i\log s$ may also be decreased to
$C\xi_i\log(2+\Theta_B)$ using (1) and Cauchy–Schwarz with the
exponential weights. Apply the smaller of the two upper cutoffs.
All mass, partition and interpolation arguments in Dense §7 still
hold. In particular a bound $\Theta_B=O(1)$ on the centers makes
**both** partner boxes macroscopic along **every** axis. No such
bound has been assumed in (1).

There is an exact integrated test without an assumed pointwise estimate.
Use $W_B(S)$ from [Windows](../width-ratios/windows.md) and set
$$
 I_B(S)=V_B(2S)\,[U_B(b_B(2S))-U_B(b_B(S))]\,W_B(S).
$$
Then
$$
 \int_S^{2S}\sqrt{\Theta_B(s)}\,d\log s\le \sqrt{2 I_B(S)}.       \tag{7}
$$
Indeed $d\log s=v_B\,d\beta$, and the length of this temperature
interval is at most $2W_B(S)$. Use Cauchy–Schwarz and monotonicity
of $V_B$. Thus outside a fraction $O(1/K)$ in log level one has
$\Theta_B\le K^2 I_B(S)$. This use of a heat increment does not
convert logarithmic sampling into original thermal sampling.
