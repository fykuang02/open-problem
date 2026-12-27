# A single-cut lower bound for the sharp XXX spin wall

[Problem PC-14065](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Compact bilocal identity and signed second moment](../yangian/README.md) · [Finite checks](check.py) · [Output](check_output.txt)

**Candidate theorem, pending independent expert review.** Use the infinite spin-half XXX chain with $H=\sum_x S_x\cdot S_{x+1}$, $S^a=\sigma^a/2$, in units of inverse exchange. At time zero use the product of $(I+h s_x S_x^z)/2$, with $s_x=1$ for $x\le0$ and $s_x=-1$ for $x>0$. Let $B_0(h,t)$ be the expectation of the time-integrated rightward current across bond $(0,1)$. At zero bias interpret $B_0(h,t)/h$ by differentiation.

For each fixed $K<\infty$ there are $c_K>0$, $\rho>0$ and $T_K$ such that for every $T\ge T_K$, there is a measurable $E_T\subset[T,2T]$ of length at least $\rho T$ on which, **simultaneously for $|h|\sqrt T\le K$**,

$$
 \frac{B_0(h,t)}{h}\ \ge\ c_K\left(\frac{T}{\log(2T)}\right)^{1/3}.
 \tag{1}
$$

Along an unbounded sequence of $T$ the logarithm can be omitted. Section 6 extends the lower bound simultaneously to a growing interval of cuts around the origin. Both statements hold also for the mean of $B_0(h,t)/h$ over the full window, with a change of constant. The bound concerns cumulative transfer up to time $t$, not the current integrated from $T$ to $2T$. It does not assert pointwise monotonicity, prove the expected exponent $2/3$, or identify the evolving magnetization profile.

The starting ideas of bilocal smoothing and time doubling come from [Hexagon 2612.04305v1, §§2–3, submitted by Toru Tanaka](https://hexagonmath.org/pdf/2612.04305v1), which studies compact ramps and the positive part of the second moment. For the compact zero-momentum difference and its exact increment we use [the accompanying note, (2)–(3)](../yangian/README.md). The steps connecting these ideas to **one physical cut** are a disjoint momentum-shell estimate and a spatial estimate on products of the smoothed legs for times beyond the smoothing length. We do not use positivity of real-space spin correlations or a hydrodynamic hypothesis.

## 1. Charging the homogeneous current to disjoint momentum intervals

Use $\omega$ for the product trace, $U_t$ for Heisenberg evolution and $\tau_x$ for translation. Put $J_i=S_i\times S_{i+1}$ and $B_i^a(t)=\int_0^t U_uJ_i^a\,du$ as operators. Use $\|\cdot\|_2$ for the tracial norm. Define

$$
 V(t)=\|B_0^z(t)\|_2^2,\qquad
 W(T)=\int_0^\infty e^{-u}V(Tu)\,du .
$$

Section 5 recalls why $V$ is the linear response at the wall. Write $\|\cdot\|_k$ for the translation fiber norm, the square of which on a centered local density $D$ is $\sum_x e^{-ikx}\omega(D^\dagger\tau_x D)$. With $j=J_0^z$ let

$$
 m_k(s)=\left(j,\frac{s^2}{s^2+L_k^2}j\right)_k,\qquad
 X(t)=\|B_0^z(t)\|_{k=0},\qquad a(t)=t\,m_0(1/t).
$$

Here $L_k$ generates $U_t=e^{itL_k}$ on the fiber. The anchored Pauli representation, core and locality details are in the [accompanying proof](../yangian/README.md). The same vector $j$ represents the bond at every momentum. In the common basis $\|L_k-L_0\|\le3|k|$ for $|k|\le\pi$. Completing the square gives
$m_k(s)=\inf_g(\|j-L_k g\|^2+s^2\|g\|^2)$. Testing a common $g$ and interchanging the two momenta gives

$$
 m_k(s)\le 2(1+3|k|/s)^2m_0(s),\qquad
 m_0(s)\le 2(1+3|k|/s)^2m_k(s).
 \tag{2}
$$

Spectral calculus and Parseval give, for $0\le u\le t$,

$$
 \|B_0^z(u)\|_k^2\le8t^2m_k(1/t),\qquad
 W(T)=2T^2\int_{-\pi}^{\pi}m_k(1/T)\frac{dk}{2\pi}.
 \tag{3}
$$

Indeed the spectral factors on the left are respectively at most $\min(t^2,4/\lambda^2)$ and exactly $2T^2/(1+T^2\lambda^2)$ after Laplace averaging. In particular $X(t)^2\le8t a(t)$, $V(u)\le4W(t)$, and $W$ is nondecreasing, with $W(1)>0$ and $W(2T)\le4W(T)$.

**Shell estimate.** For any $T\ge1$,

$$
 \sum_{\substack{t=2^j,\ j\ge0\\ t\le T}} a(t)\ \le\ C W(T).
 \tag{4}
$$

In fact on $1/(2t)<k\le1/t$, (2) gives $m_k(1/t)\ge m_0(1/t)/32$. Also $T^2m_k(1/T)\ge t^2m_k(1/t)$ since $T\ge t$. Integrate on this band and sum the disjoint bands in (3). The single-band argument also gives $a(t)\le C W(t)$ for all real $t\ge1$.

## 2. The compact charge and its short-time estimate

Fix an integer $l\ge2$. Use the triangular probability $w$ obtained by convolving the uniform probability on $\{0,\ldots,l-1\}$ with itself. A bar denotes $\bar D_i=\sum_u w_u D_{i+u}$. With $P_i=S_i^x$, $Q_i=S_i^y$ and $D\circ F=(DF+FD)/2$, set

$$
 A_l=\sum_r\left(\operatorname{sgn}r-\sum_{u,v}w_u w_v
           \operatorname{sgn}(r+u-v)\right)P_0\circ Q_r ,
 \qquad D_l(t)=\|(U_t-1)A_l\|_{k=0}.
$$

This finite operator has $\|A_l\|_{k=0}\le C\sqrt l$, $(j,A_l)_0\to1/8$, and $D_l(t)\le Ct/\sqrt l$ for $0\le t\le1$. The exact cancellation of the contact terms of the XXX commutator gives, as an identity in the zero fiber,

$$
 (U_t-1)A_l=
 \bar B_0^x(t)\circ U_t(\bar Q_0+\bar Q_1)
 -(\bar P_0+\bar P_1)\circ\bar B_0^y(t).
 \tag{5}
$$

See [the derivation of (3)](../yangian/README.md). Products are taken before passage to the fiber. Each product and its translates have zero trace by a common spin rotation.

We will need the following estimate, uniform for $t\ge1$,

$$
 D_l(t)^2\le C\left(1+\frac{t}{l}+\log(2(l+t))\right)
                \|\bar B_0^z(t)\|_2^2+C(l+t)^{-6}.
 \tag{6}
$$

The key point is that the logarithm is **added** to $t/l$. Section 3 proves the estimate. For now, (2)–(3) and Parseval show that

$$
 \|\bar B_0^z(t)\|_2^2\le
 \begin{cases}
 C t\,a(t)/l,&1\le t\le l,\\
 4 W(t),&t>l.
 \end{cases}
 \tag{7}
$$

Indeed the short-time bound follows by integrating $C t^2m_0(1/t)(1+t^2 k^2)|\widehat w(k)|^2$ using $\|w\|_{\ell^2}\le1/\sqrt l$, $\|\nabla w\|_{\ell^2}\le 2/l^{3/2}$ and $|k|\le(\pi/2)|1-e^{ik}|$. The second line uses convexity and (3).

## 3. A spatial estimate for the products

We give the details of (6) for either product in (5). Write $Y_i=\bar B_i^a(t)$ and $Z_i$ for the corresponding sum of two neighboring smoothed spins of a different axis, either all at time zero or all at time $t$. The $Z_i$ commute among themselves. No commutation with $Y_i$ is required.

Let $N=l+t$ and choose an integer $R=\lceil C_0 N\rceil$ with sufficiently large fixed $C_0$. For $F_i=Y_i\circ Z_i$ one has

$$
 \|F_0\|_{k=0}
 \le \sqrt{2}\left\|(2R)^{-1/2}\sum_{i=1}^{2R} F_i\right\|_2
        + O(N^{-4}).
 \tag{8}
$$

To see this first suppose the support diameter is less than $R$. With $G_r=\|\sum_{i=1}^r F_i\|_2^2/r$, disjoint independence implies $\|F_0\|_{k=0}^2=2G_{2R}-G_R$ by expanding the triangular weights. For the actual operators, project onto an interval containing the initial supports and extended on each side by $\lfloor R/4\rfloor$. The [finite-range Lieb–Robinson estimate](https://arxiv.org/abs/1004.2086) applied to each spin or bond, integrated for $Y$, bounds the operator norm error by $C(1+t)^2 e^{vt-c R/4}$. Projection here is by the product trace conditional expectation, so centering is preserved. The interval has diameter less than $R$ for large $C_0$. Telescoping projections on successively larger intervals and bounding the fiber norm by the tracial norm times the square root of twice the interval length makes the fiber error $O(N^{-4})$. The ordinary translated sum in (8) costs at most $\sqrt{2R}$ times the operator norm error. This proves (8) with the **original** untruncated factors on its right.

In the joint spectral measure of the $Z_i$, $l^{1/2}Z_i$ is uniformly subgaussian. Indeed its distribution is a weighted sum of independent fair signs with bounded sum of squared weights after rescaling. A common unitary evolution preserves their joint law. Within any residue class modulo $2l$, the $Z_i$ are independent under this law, since the corresponding unevolved supports are disjoint. Thus $\omega(e^{c l Z_i^2})\le C_1$ for absolute $c>0$. Exponential Markov in each of the $2l$ classes and a union bound give

$$
 \omega\left(\mathbf1_{\{\sum_{i=1}^{2R} Z_i^2>M\}}\right)\le C N^{-20},
 \qquad M=C_2(R/l+\log(2N)).
 \tag{9}
$$

Explicitly, a class of size $d$ has $\sum l Z_i^2\le (d\log C_1+24\log(2N))/c$ except with probability at most $(2N)^{-24}$. Sum and divide by $l$.

Let $\Pi$ denote the good projection in (9). For $\sum_i Y_i Z_i\Pi$ apply Cauchy–Schwarz to each matrix entry in a simultaneous eigenbasis of the $Z_i$. Equivalently, in the tracial $L^2$ space use right multiplication by the commuting $Z_i\Pi$ as a row operator, whose squared norm is at most $M$. This gives

$$
 \left\|\sum_i Y_i Z_i\Pi\right\|_2^2\le M\sum_i\|Y_i\|_2^2.
$$

On the complementary projection, $\|Y_i\|_\infty\le Ct$ and $\|Z_i\|_\infty\le1$ give total norm at most $CRtN^{-10}$. The reversed products are adjoints and have identical norm bounds. Inserting this into (8), using axis symmetry, then adding the two terms of (5) proves (6).

## 4. From the overlap to the scale of one bond

For $b(t)=(B_0^z(t),A_l)_0/t$ the current cocycle and unitarity give
$|b(2t)-b(t)|\le X(t)D_l(t)/(2t)$. As $t\downarrow0$ the limit is $(j,A_l)_0$. For a dyadic $T\ge l$, summing over dyadic times from zero to $T$ gives

$$
 |(j,A_l)_0|\le C\sqrt{lW(T)/T}+C/\sqrt l+
 \frac12\sum_{1\le t<T,\ t=2^j}\frac{X(t)D_l(t)}{t}.
 \tag{10}
$$

Here we used (3)–(4) at the terminal time and $X(t)\le Ct$, $D_l(t)\le Ct/\sqrt l$ for $t<1$. The square-root additive error in (6) contributes at most $C l^{-3}\log(2l)$ by $X(t)\le Ct$ and summation over dyadics, which we absorb into $C/\sqrt l$.

For $1\le t\le l$, (6)–(7) bound the remaining summands by $C\sqrt{\log(2T)/l}\,a(t)$. For $l<t<T$ they are bounded by

$$
 C\sqrt{a(t)W(t)}
 \left(\frac1{\sqrt l}+\sqrt{\frac{\log(2T)}t}\right).
 \tag{11}
$$

Apply (4) to the first range. In the second range use Cauchy–Schwarz, (4) and monotonicity of $W$. The sum of the squared parentheses over these times is $O(\log(2T)/l)$ by geometric summation. For all large $l$ the resulting inequality is

$$
 1\le C\left(\sqrt{l W(T)/T}+\sqrt{\log(2T)/l}\,W(T)\right).
 \tag{12}
$$

Choose $l=\lceil T^{2/3}\log(2T)^{1/3}\rceil$. Each term is bounded respectively by a constant times the square root or the first power of $W(T)(\log(2T)/T)^{1/3}$. We conclude, for **all** sufficiently large real $T$ by rounding down to a dyadic time,

$$
 W(T)\ge c(T/\log(2T))^{1/3}.
 \tag{13}
$$

Moreover $\limsup_{T\to\infty}W(T)/T^{1/3}>0$. Otherwise take $l=\lceil T^{2/3}\rceil$ in (10). The terminal term tends to zero. The short range costs at most $C\sqrt{\log(2T)/l}\,W(l)=o(1)$. In (11), $a(t)\le CW(t)=o(t^{1/3})$. Hence the first part sums to $o(T^{1/3}/\sqrt l)=o(1)$, the second to $O(\sqrt{\log(2T)}\,l^{-1/6})=o(1)$. This contradicts the nonvanishing overlap.

## 5. From a Laplace bound to a physical, biased sharp wall

First, the local current spectral measure gives

$$
 \frac1T\int_T^{2T} V(t)\,dt\ge c W(T),\qquad
 \sup_{0\le t\le 2T} V(t)\le16 W(T).
 \tag{14}
$$

For the first inequality compare $\int_1^2(1-\cos(uv))\,du$ with $v^2/(1+v^2)$. Their ratio tends to $7/6$ at zero and to one at infinity, and is positive and continuous elsewhere. The common prefactor for the spectral integrands is $2/\lambda^2$ with $v=T\lambda$, interpreted continuously at zero. The second inequality follows from (3). Consequently on a set of length at least $\rho T$ within the window one has $V(t)\ge cW(T)/2$, for a fixed $\rho>0$.

For the bias comparison restrict temporarily to the open chain $[1-L,L]$. Let $Q=\sum_i s_i S_i^z$ and write $q_i,q_f$ for its initial and final values on pairs of spin configurations. The equilibrium two-time law is
$2^{-2L}|\langle f|e^{-itH_L}|i\rangle|^2$. It is invariant under endpoint exchange by reality and symmetry of $H_L$, and under simultaneous spin reversal. Conservation identifies $d=(q_i-q_f)/2$ with transfer to the right. Its second moment is $V_L(t)=\|B_{0,L}^z(t)\|_2^2$ by the two-time trace identity. The biased initial configuration has relative weight $e^{\eta q_i}/\cosh(\eta/2)^{2L}$ with $\eta=2\operatorname{arctanh}(h/2)$. Denoting the finite-volume **mean** by $B_{0,L}(h,t)$, the symmetries give

$$
 \frac{B_{0,L}(h,t)}h=
 \frac{\mathbb E_0[d(\sinh(\eta q_i)-\sinh(\eta q_f))]}
 {2h\cosh(\eta/2)^{2L}}
 \ \ge\ \frac{\eta}{h}(1-h^2/4)^L V_L(t).
 \tag{15}
$$

Indeed the divided difference of $\sinh$ is at least one. Equality in the zero-bias limit yields the equilibrium identity. This also shows that the biased transfer divided by the bias is nonnegative at all times. The two-time formula is used solely for the mean and the equilibrium second moment. No intermediate measurement or independence assumption is used.

Choose $L=\lceil C_3 T\rceil$ with $C_3$ a sufficiently large constant. Uniformly for $0\le t\le2T$, finite-range locality applied to the central current and then integrated gives $|V_L(t)-V(t)|\le C e^{-cT}$. For the mean after division by $h$, including arbitrarily small $h$, use nested intervals of radii $r,r+1$ for $r\ge L$. The difference of their integrated central current operators has norm $\le C(1+T)^2e^{2vT-cr}$ by the same locality bound. Its unbiased expectation vanishes. The product state on the larger interval has derivative in trace norm at most $C(r+1)$ for $|h|\le1$, by the product rule. The mean-value theorem and summation over $r$ give an error at most $C e^{-c'T}$ also for the quotient. This proves $\partial_h B_0(0,t)=V(t)$ and justifies passing the comparison to infinite volume.

For $|h|\sqrt T\le K$, the prefactor on the right of (15) is bounded below by a positive constant depending only on $K$ and $C_3$. Thus $B_0(h,t)/h\ge c_K V(t)-C e^{-c'T}$. Equations (13)–(14) imply (1) and the assertion along a sequence. The full-window mean follows by nonnegativity. The argument is uniform in this bias range and uses no assumption about the spatial decay of the eventual rescaled profile.

## 6. Implication for the profile and limits of the result

At any good time in (1), the signed mass gained by the right reservoir divided by $h$ has the same lower bound. Indeed the integrated lattice continuity equation telescopes on the first $n$ sites of that half-chain. The distant bond contribution vanishes as $n\to\infty$ at fixed time by locality and stationarity of the homogeneous reservoir. At zero bias the derivative of the distant expectation also vanishes in this limit. Truncate around the distant bond within the homogeneous side and telescope larger intervals as in Section 5 to bound the derivative by $O_t((1+n)e^{-cn})$. An evolution with identical stationary data on both sides and exactly zero transfer is thereby excluded even on the indicated growing scale. This does not localize the gained mass to the expected $T^{2/3}$ spatial scale. It leaves open both the exact power and the profile. All lower bounds in this note are for the homogeneous, deterministic XXX chain.

### A simultaneous spatial consequence

There is a quantitative strengthening of (1). For some $\epsilon_K,c'_K>0$, the **same** set $E_T$ satisfies

$$
 \inf_{|j|\le\epsilon_K W(T)}
 \frac{B_j(h,t)}h\ \ge\ c'_K W(T),\qquad
 t\in E_T,\qquad |h|\sqrt T\le K .
 \tag{16}
$$

Here $B_j$ denotes the mean transfer to the right across bond $(j,j+1)$, keeping the initial wall at zero. In particular on the right, the signed magnetization gain beyond $\lfloor\epsilon_K W(T)\rfloor$ divided by $h$ is of this order or larger. There is no assumption about the sign of each site's gain.

**Proof.** First $W(T)\le C T$ for $T\ge1$. Indeed conservation in the momentum fiber implies $4\sin^2(k/2)\|B_0^z(t)\|_k^2\le 4\chi$ with $\chi=1/4$. Together with $\|B_0^z(t)\|_k\le t\|j\|_k$ this bounds the integrand for $V(t)$ by $C\min(t^2,k^{-2})$. Integrate first in $k$ and then against the Laplace weight.

In the finite box of Section 5 set $d_j$ equal to final minus initial spin strictly to the right of $j$. Write $b_j=B_{j,L}(h,t)/h$. Define a positive endpoint weight, with continuous values at zero denominators,

$$
 D=\frac{1}{\cosh(\eta/2)^{2L}}\int_0^1
 \exp\!\left(\eta[(1-u)q_f+u q_i]\right)\,du .
$$

Exchange of endpoints gives **for all interior cuts**
$b_j=(\eta/h)\mathbb E_0[d_j d_0 D]$.
In particular the same formula at zero holds by continuity. The second moment of $D$ is bounded uniformly by $C_K$ since convexity bounds it in expectation by $\cosh(\eta)^{2L}/\cosh(\eta/2)^{4L}$ and $L h^2$ is bounded. Also $d_j-d_0$ is up to sign the change of the spin on a segment of length $|j|$. Each endpoint has the product trace distribution, so $\mathbb E_0(d_j-d_0)^4\le C|j|^2$. Two applications of Cauchy–Schwarz give

$$
 |b_j-b_0|^2\le b_0\,(\eta/h)\mathbb E_0[(d_j-d_0)^2D]
               \le C_K b_0 |j|.
 \tag{17}
$$

On $E_T$, (14)–(15) give $b_0\ge c_K W(T)$ for all large $T$. Taking $\epsilon_K$ sufficiently small makes $b_j\ge b_0/2$ throughout (16), while ensuring $|j|\le T$. The comparison to infinite volume in Section 5 is uniform for these cuts upon increasing $C_3$ at the outset, since their distance to the boundary is at least $L-T$. This proves the claim.

For instance, a deterministic choice of the distance in (16) is $\lfloor c''_K (T/\log(2T))^{1/3}\rfloor$ with sufficiently small $c''_K$. Neither (16) nor (17) implies a sign for the instantaneous current at that distance. They control the net mass on the far side, which is precisely the absolute normalization missing from a statement about local profile differences alone.

## 7. A restriction on one-scale hydrodynamic predictions

There is a second, independent application to the profile. It concerns linear response and uses the stronger second-moment estimate in [the companion theorem](../yangian/README.md). Define

$$
 b_j(t)=\partial_h B_j(0,t),\qquad
 g_i(t)=\left.\partial_h\langle S_i^z(t)-S_i^z\rangle_h\right|_{h=0}.
$$

Then, at every fixed time,

$$
 \sum_i(i-1/2)g_i(t)=\sum_j b_j(t)=X(t)^2 .
 \tag{18}
$$

Indeed $g_i=b_{i-1}-b_i$ by continuity. Equation (17)'s endpoint formula at zero bias gives $b_j=\mathbb E_0 d_jd_0$. Expanding the product of the two measured increments identifies this with the normalized trace of the two integrated current operators multiplied together. At each endpoint the two spin sums commute, and cyclicity supplies the two mixed terms. Taking the bulk limit, $b_j=\omega(B_j^z(t)B_0^z(t))$. These covariances decay exponentially outside a linear cone by localization of both centered factors. Thus summation by parts has no boundary term and the covariance sum gives the zero-fiber squared norm. This is consistent with the equilibrium linear-response identity of [Ljubotina, Žnidarič and Prosen](https://arxiv.org/abs/1903.01329).

Consequently, for each large $R$ some dyadic $t\in[R^{1/3},R]$ satisfies

$$
 \sum_i(i-1/2)g_i(t)
 \ \ge\ c\, t^{3-\sqrt3}(\log t)^{-(2-\sqrt3)} .
 \tag{19}
$$

For any proposed single width $r(t)$, suppose the microscopic prediction is accurate enough to imply either
$\sum_i|i-1/2|\,|g_i(t)|=O(r(t)^2)$ or $\sum_j |b_j(t)|=O(r(t)^2)$.
Both conditions are natural for a full profile with integrable weighted tails. Then $r(t)\ge c t^{(3-\sqrt3)/2}(\log t)^{-(2-\sqrt3)/2}$ on those witnesses. In particular a uniform power law $r(t)=O(t^\nu)$ under either tail condition requires

$$
 \nu\ge (3-\sqrt3)/2=0.633974596\ldots .
$$

This excludes a purely diffusive **full** linear-response profile obeying those tail bounds. It leaves open a diffusive central region with sufficiently extended tails. Spatial convergence on compact sets by itself cannot control (18).
