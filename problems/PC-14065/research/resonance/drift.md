# An instantaneous current–spin test and a common lag dependence

[Two-input notation](../deeper/charge/README.md) · [Output test](../advance/band.md) · [Interval identity](../push/center/README.md) · [Power checks](check.py)

Consider the exchange-one spin-half XXX Hamiltonian, $S_i=\sigma_i/2$, infinite-temperature product trace, evolution $U_v$ and translation $\tau_i$. Write $J_i=S_i\times S_{i+1}$, $B_i(v)=\int_0^v U_wJ_i\,dw$. Use Jordan multiplication in every cross product. $[X]^L$ denotes the average over $L$ consecutive translates. We use the box width $W(v)=\sup_{n\ge1}\sqrt n\|[B^z(v)]^n\|_2$, $R(v)^2=\sum_j|\omega(B_0^z(v)B_j^z(v))|$ and tracial norms.

## 1. Result and the unresolved estimate

Take $h=0.657113111778886\ldots$ as in the [box theorem](../further/bound.md). Suppose $W(v)\le C v^\nu$ at dyadic times $v\ge1$, with $h\le\nu<2/3$. This extends to real $v\ge1$ by the cocycle and binary expansion. For $0<v<1$ use $W(v)\le v/\sqrt8$.

The observable used below is built at **one time**. Use real even smooth dyadic spatial masks $\chi_r(q)$ at $|q|\asymp 1/r$ on the momentum torus, as in Section 2. With $d(q)=e^{-iq}-1$ set
$$
 M=r^{-1/2}\frac{\chi(q)}{d(q)} S,\qquad
 \dot M=r^{-1/2}\chi(q) J,\qquad
 G=r(\dot M\times M)^z .                                       \tag{1}
$$
Here each symbol acts by spatial convolution and $S,J$ refer to the fields at time zero. $\chi$ can be the sum or difference of two masks of comparable scales, with $r$ the larger length. Thus each component of $M$ is Hermitian. The derivative in (1) follows from spin continuity. $G$ involves at most three spin sites per monomial, with possible contact terms. No temporal filter occurs in its definition.

For each sufficiently large dyadic $T$, take $L=\lfloor c_* T^{2-2\nu}\rfloor$ with $c_*>0$ sufficiently small. There exist $1<t<T$, a dyadic $r$, and one of the fields (1) with the following property. Let $\Pi$ be the joint projection onto
$$
 L^{-1-\epsilon}\le |k|\le L^{-1+\epsilon},\qquad 1/8\le t|\xi|\le4
$$
for any sufficiently small fixed $\epsilon>0$ depending on $\nu$. Use $\lambda=\log_t L$, $\rho=\log_t r$, $q_*=\nu-1/2$, $p_*=(1-\nu)/\nu$, $\lambda_0=6-8\nu$ and $a=(\lambda-\lambda_0)/4$. Then
$$
 \begin{aligned}
 \|\Pi[G]^L\|_2&\ge t^{\lambda/2-\nu-o(1)},\\
 \lambda&\ge\lambda_0-o(1),\qquad
 \frac{\lambda-\nu}{q_*}-o(1)\le \rho\le
          \frac{\nu-\lambda/2+a}{p_*}+o(1).                     \tag{2}
 \end{aligned}
$$
In particular $r\ll L\ll t$ by powers. The upper estimate valid for such packets, including every choice of masks, is
$$
 L\|\Pi[G]^L\|_2^2\ \le\ r^{2\nu-1}t^{o(1)} .                    \tag{3}
$$
An extra factor $(r/t)^{2/3}$ on the right of (3) for all the candidate scales would exclude every slower power. Indeed $\rho\le(5\nu-3)/p_*+o(1)<\nu+o(1)$, so $(2\nu-1)\rho-\tfrac23(1-\rho)<0$ in the limit, while (2) requires at least $2(\lambda-\nu)>0$. Even a bound $t^{o(1)}$ on the left of (3) would suffice. We do not have either improvement for the full observable. The paired part is discussed in Section 5.

At $\nu=h$ the powers in (2) coincide.
$$
 \lambda=\lambda_0+o(1),\qquad
 \rho=\delta+o(1),\qquad \delta=(\lambda_0-h)/(h-1/2)=0.5472617340\ldots .
$$
The same conclusion holds under $W(v)\le v^{h+o(1)}$ by using fixed larger exponents approaching $h$ on successively later ranges of horizons, as in the [two-input proof](../deeper/charge/README.md). At this threshold any fixed power saving in (3) would exclude saturation. We also show that a single signed correlation would have to persist over a continuum of lags, in Section 4.

## 2. Sum the lag identity within each spatial band

We use only the outer test from [the band proof](../advance/band.md) and the [clipping construction](../deeper/charge/README.md) before any decomposition of the two input frequencies. Let $Q$ be the ordered charge averaged over endpoints as there. The construction gives a dyadic $t$ and a self-adjoint $X$ with spectral support in $\Pi$, with
$$
 \|X\|_2\lesssim1,\qquad \|X\|_\infty\le t^{a+o(1)},\qquad
 |(X,(U_t-1)Q)|\ge \sqrt L\,t^{1-\nu-o(1)} .                    \tag{4}
$$
For clarity, these preliminary steps hold throughout $h\le\nu<2/3$. Equation (3) of the band proof and its smoothing estimate give $\lambda\ge6-8\nu-o(1)$. The bound by $C\min(s,L)s^{2\nu}$ up to logs on the full measure there also gives $\lambda\le\nu/(3/2-\nu)+o(1)<1$ in the limit. These steps use only $W$. The two clipping errors divided by $\sqrt L\,t^{1-\nu}$ have sizes up to logarithms
$$
 \sqrt L t^{2\nu-1}/v,\qquad t^{\nu-1}\sqrt v\,Z^{-1+2/P}
$$
for a large even $P$. With $v=\lceil\sqrt L\,t^{2\nu-1+\eta}\rceil$ and $Z=t^{a+3\eta}$ both are power-small for fixed small $\eta>0$ and sufficiently large $P$. Indeed $\lambda/2>2\nu-1$ with fixed slack, and the second exponent is $-5\eta/2+2(a+3\eta)/P$. As in the clipped proof, restore the band by a smooth output filter and send $\eta$ to zero sufficiently slowly. This justifies (4) beyond the narrower range used for the input conclusions there.

Write $K(s)=(U_sB(s))\times B(s)$ and
$$
 \mathcal A_t D=t^{-1}\int_0^t U_v D\,dv,\qquad
 \mathcal S_t(K)=\frac1t\sum_{\substack{s<t\\s=2^j,\ j\in\mathbb Z}}
                  \sum_{m=0}^{t/(2s)-1} U_{2ms} K(s).
$$
Arbitrarily small dyadic $s$ are included. By the [interval identity](../push/center/README.md) and the angular doubling relation, $A(t)/t$ equals $\mathcal S_t(K)+\mathcal A_t((S_0+S_1)/2)$ at bond zero. This follows by starting the doubling at a time tending to zero. The small-scale series converges since $K(s)=O(s^2)$ in operator norm. In (4), after dividing by $t$, endpoint products cost at most $C\sqrt L\,t^{\nu/2-1}$ up to logs and the averaged spin term costs $C/\sqrt L$. Both are negligible since $3\nu/2<1$ and $\lambda>\nu$ with slack. Absorb one of the two endpoint translations into the test. We have
$$
 |(X,[\mathcal S_t(K)^z]^L)|\ge t^{\lambda/2-\nu-o(1)} .         \tag{5}
$$

Partition each transfer in space only. One may use $\psi(rq)-\psi(2rq)$ for dyadic $1\le r<t^8$ with $\psi$ smooth, real, even, one up to $1/2$ in modulus and zero from one onwards. Include $1-\psi(q)$ at $r=1$ and the remaining low pass at $t^8$. Write $B_r$ for a filtered transfer. Uniformly, for ordinary bands,
$$
 \|B_r(s)\|_2\le C\min(\sqrt r,\,s^\nu/\sqrt r).
                                                                    \tag{6}
$$
The first bound follows by continuity and the static spin norm of the mask divided by $d$. The second follows by summation by parts against the box estimate, since the sum of absolute spatial kernel differences weighted by $\sqrt{1+|j|}$ is $O(1/\sqrt r)$. It also holds for the final low pass. These estimates are componentwise.

Group pairs of masks without ordering them, retaining both orientations in $K$. Some such pair obeys (5) up to logarithms. With $\kappa=L^{-1+\epsilon}$, if either input has momentum magnitude at most $O(\kappa)$ throughout its band, matching requires the other band also to have length $\gtrsim\kappa^{-1}$. By the second estimate in (6), the cost in (5) is at most
$$
 C t^{a+o(1)}\kappa \sum_{s<t}s^{2\nu-1}\le t^{a+2\nu-1-\lambda(1-\epsilon)+o(1)}.
$$
The exponent minus $\lambda/2-\nu$ is at most $15\nu-10+\epsilon\lambda+o(1)<0$ for sufficiently small $\epsilon$. More precisely the same argument removes all pairs with both lengths at least a fixed small multiple of $\kappa^{-1}$, and the supports of the remaining contributing pairs must be comparable by the triangle inequality. Thus no final low pass remains. The matching rule follows from the addition of spectral supports for products of convolved observables. It does not require commutativity.

By polarization of the quadratic expression, a pair of comparable masks is a linear combination of squares with the sum and difference masks. One resulting square still satisfies (5). Now $B_\chi(s)=\sqrt r\,(U_s-1)M$. The clipped pairing of this square is at most
$$
 C t^{a+o(1)}\sum_{s<t}\min(r/s,s^{2\nu-1}/r)
 \le t^{a+o(1)} r^{-p_*}
$$
by (6) and splitting at $s=r^{1/\nu}$. This proves the upper restriction on $\rho$ in (2).

Set $F(v)=((U_v M)\times M)^z$. The exact identity
$$
 \mathcal A_t G=r F(t)/t+\mathcal S_t(K_\chi)^z                   \tag{7}
$$
follows by expanding $((U_s-1)M)$ in the cross product. Specifically $K_\chi^z(s)=r[(1+U_s)F(s)-F(2s)]$ and $r F'(0)=G$. Since $\|F(t)\|_2\lesssim1$ by the static spin fourth norm, the first term of (7) costs at most $C r/t$. It is negligible because $\rho\le\nu+o(1)$ and $2\nu-1-\lambda/2\le6\nu-4+o(1)<0$. Consequently
$$
 |(\mathcal A_t^*X,[G]^L)|\ge t^{\lambda/2-\nu-o(1)} .           \tag{8}
$$
This proves the lower norm bound in (2).

## 3. The short-time bound on the static density

We give the details of (3) since a bound on the unaveraged product at time zero would lose a power. Write $\Delta_v=U_v-1$. For $0\le v\le r$ one has
$$
 \|\Delta_v M\|_2\lesssim v^\nu/r,\qquad
 \|M\|_P+\|r\dot M\|_P\lesssim\sqrt P\quad(P\ge2)
$$
componentwise. The first estimate is (6). For the second, the coefficients of the spin and current sums have bounded square sum, by Parseval. A spin component is a sum of independent signs in the product trace. Split the current into even and odd bonds, using independence of disjoint bounded centered variables within each group and the triangle inequality. The subgaussian moment bounds are unchanged under evolution.

The identity
$$
 \mathcal A_r G=F(r)+
 \int_0^r \big[(U_v\dot M)\times\Delta_v M\big]^z\,dv
$$
gives $\|\mathcal A_r G\|_2\lesssim_{\log}r^{\nu-1}$, using $F(r)=(\Delta_r M\times M)^z$. In each term clip the spin or the scaled current at a sufficiently large multiple of $\sqrt{\log(2r)}$. The tail costs $O(r^{-10})$ in fourth norm by subgaussianity, while $\Delta_v M$ has bounded fourth norm. This argument bounds either operator order.

The convolved spin and scaled current have kernels bounded by $C_N r^{-1/2}(1+|j|/r)^{-N}$ for any fixed $N$. For $|v|\le r$, localization of each product to radius $D\ge C_* r$ therefore gives a second-norm error at most $C_N(1+D/r)^{-N}$. Indeed truncate first at $D/2$, using the same fourth-moment bounds with the tail square sums, then use finite propagation for the retained sites. Its exponential errors absorb the $O(\sqrt r)$ coefficient sums. Conditional expectations onto these intervals preserve centering and commute with rotations. Products at separation much larger than $r$ can thus be approximated by disjoint centered products. For distances through $C_* r^{1+\eta}$ use the second-norm estimate on $\mathcal A_r G$, and beyond this use the tail bound with sufficiently large $N$ at fixed $\eta>0$. This gives
$$
 \|[\mathcal A_r G]^L\|_2^2\lesssim_{\eta,\log} r^{2\nu-1+\eta}/L .
$$
On the output band $|\xi|\le4/t$ the average multiplier of $\mathcal A_r$ is bounded below in modulus since $r/t\to0$. Taking $\eta$ arbitrarily small proves (3) and the remaining inequality of (2). Inserting $\lambda_0$ in the interval for $\rho$ gives equality of its endpoints at $\nu=h$ by the defining cubic.

## 4. A single test must detect a linear term for a continuum of lags

Take the critical situation $W(v)\le v^{h+o(1)}$ at dyadic times. Let $b=\delta/h=0.8328272929\ldots$ and $c=5h-3$. The construction gives the **same** $M,L,t$ and self-adjoint $Z=\mathcal A_t^* X$ with $\|Z\|_2\lesssim1$, $\|Z\|_\infty\le t^{o(1)}$. There is a real coefficient $D_t=(Z,[G]^L)$ with
$$
 |D_t|=t^{-c+o(1)}.
$$
The lower bound is (8) and the upper follows from (3), since $\delta(h-1/2)-\lambda_0/2=-c$. For every fixed $0<\epsilon'<b$, uniformly on **all real lags** $0<v\le t^{b-\epsilon'}$,
$$
 (Z,[F(v)]^L)=\frac{v}{r}\,D_t\left(
 1+O\left(t^{-(2h-1)\epsilon'+o(1)}+t^{b-\epsilon'-1+o(1)}\right)\right).       \tag{9}
$$

To see this, start the doubling identity at $v/2^j$ and take $j$ to infinity. The series in (7) now runs over $s=v/2,v/4,\ldots$ with $v/(2s)$ translates per scale. In the pairing with $Z$ the series costs at most
$$
 t^{o(1)}\sum_{s=v/2,v/4,\ldots} s^{2h-1}/r
 \lesssim t^{o(1)}v^{2h-1}/r
$$
by the first-norm bound using (6). At times below one the linear instantaneous estimate suffices. This error is smaller than $|D_t|$ by the first power in (9), because $b(2h-1)-\delta=-c$. Finally replacing $\mathcal A_v G$ in the pairing by $G$ costs at most $C(v/t)\|\Pi[G]^L\|_2$ by the output frequency support of $Z$. This proves (9). The $o(1)$ losses for the nonuniform critical envelope are understood by diagonalizing the preceding fixed-exponent bounds. In particular, a large signal confined to a single lag cannot saturate the threshold in this test.

## 5. Connected contribution to the static test

The connected subtraction here concerns the four **spin** inputs, using the two legs $M,\dot M$ as a jointly Gaussian comparison family with the same two-point functions. The derivative is taken on a spin leg by continuity. Equivalently compute the ordered spin pairings first and then differentiate. This is distinct from subtracting pairings of the six individual site factors after expanding the currents.

For $W(v)\le C v^\nu$ the Gaussian part on the output band obeys
$$
 \|\Pi[G]^L\|_{2,\rm pair}^2
 \lesssim_{\log} r^{4-3/\nu} L^{1/\nu-2}+r^3/(Lt^2)           \tag{10}
$$
at the critical scales, and whenever $1\le r^3/L\le t^{2\nu}$. With the stronger envelope $R(v)\le C v^\nu$ for all real $v\ge1$, the bound is $O_{\log}(1/L)$ at **all** the scales (2).

Here are the details. A time-frequency shell $|\omega|\asymp 1/w$ of $M$, $1\le w\lesssim t$, has total spectral mass at most $C\min(1,w^{2\nu}/r^2)$ by the increment estimate at a suitable constant times $w$. Its spatial marginal density is bounded by $C r$ by the static spin spectrum. Under the $R$ hypothesis it is also bounded by $C w^{2\nu}/r$ using the spatial covariance sum of $B$ and $\Delta_v M=r^{-1/2}\chi B(v)$. For $w<1$ the bounds with $w^{2\nu}$ replaced by $w^2$ follow in both versions directly from the bounded spatial spectral density of $J$ and the time integration multiplier.

In the Gaussian product, the pair measure is given by convolutions of spin spectra, with squared derivative factor bounded by $C r^2/w^2$ when the larger input frequency is of order $1/w$. To verify the bound directly, the two spin axes have zero cross covariance. Antisymmetrizing in the two axes replaces the derivative multiplier by $ir(\omega-\omega')$ on the product of the two independent axes. Outside $|\omega|,|\omega'|\lesssim 1/t$, matching to $|\xi|\le4/t$ forces comparable input frequencies. The squared box multiplier in the output momentum has supremum one and integral $1/L$ with respect to $dk/(2\pi)$. Thus for $w\ge1$ the contribution is at most
$$
 C\frac{r^2}{w^2}\min\left\{\frac{w^{4\nu}}{r^4},\
                         \frac{r}{L}\frac{w^{2\nu}}{r^2}\right\}.
$$
The two powers meet at $w=(r^3/L)^{1/(2\nu)}$ and decay geometrically away from this maximum. At $w<1$ use the first bound with exponent one. If both inputs are within $O(1/t)$, the static density bound alone gives $C r^3/(Lt^2)$. This proves (10).

With the additional $R$ bound the shell estimate for $w\ge1$ improves to
$$
 \frac{C}{L}\min\{w^{4\nu-2}/r,\ r w^{2\nu-2}\},
$$
whose largest value is $C r^{3-2/\nu}/L\le C/L$. Shorter times sum to $O(1/L)$ as well, and $r^3\lesssim t^2$ by (2). This proves the second assertion.

At $\nu=h$, the first term of (10) divided by the forced squared norm in (2) has exponent
$$
 (4-3/h)\delta+(1/h-2)\lambda_0+2c=-0.09364594\ldots<0 .
$$
The second term is also negligible. With the $R$ hypothesis throughout $h\le\nu<2/3$, the comparison follows from $\lambda>\nu$ with slack. In either case subtracting the Gaussian measure leaves a positive connected integral against the squared box multiplier of size at least $t^{\lambda-2\nu-o(1)}$ on the band. These facts do not rule out the remaining connected concentration.
