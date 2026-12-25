# A width lower bound for the graded permutation chain

We prove a superdiffusive lower bound on the root mean square width, with a time average. This is a result about the response to a weak step. It does not require the signed response to be a probability distribution.

## 1. Model and statement

Each site has an orthonormal basis of colors $a$ of parities $|a|\in\{0,1\}$. Let $\epsilon_a=(-1)^{|a|}$, and denote matrix units by $E^{ab}$. We use the graded product convention. At distinct sites homogeneous operators of parities $u,v$ commute with sign $(-1)^{uv}$. The parity of $E^{ab}$ is $|a|+|b|$ modulo two. Take
$$
 \begin{aligned}
 P_{ij}&=\sum_{a,b}\epsilon_b E_i^{ab}E_j^{ba},\qquad
 H=g\sum_x P_{x,x+1},\qquad g\in\mathbb R\setminus\{0\},\\
 L&=[H,\cdot],\qquad D=iL,\qquad \alpha_t=e^{itL}.
 \end{aligned}                                                     \tag{1}
$$
On a finite ordered interval this convention can be realized by putting the local parity matrix $\sum_a\epsilon_a E^{aa}$ at every preceding site of an odd matrix unit. In particular $P_{x,x+1}$ sends $|a,b\rangle$ to $(-1)^{|a||b|}|b,a\rangle$. Thus (1) is the ordinary nearest-neighbor graded swap Hamiltonian in the tensor representation. We use the graded convention throughout, including when measuring locality. A long product of parity matrices between two odd factors is then accounted for by their exchange signs.

The state $\omega$ is the product of one-site states with density matrix $\rho=\operatorname{diag}(p_a)$, with $p_a>0$ and $\sum p_a=1$. It is even and stationary because each swap commutes with the product density. Assume two colors $+,-$ of the same parity have $p_+=p_-=p$, and **every other color is of the opposite parity**. This includes the spin doublet in the supersymmetric $t$–$J$ chain and the vacancy and double occupancy doublet in the EKS graded permutation chain. Relative chemical potentials may be included in the state. In the dynamics any uniform diagonal field constant on the doublet can be discarded for the longitudinal correlation, since the total color numbers commute with $H$ and the longitudinal density. In particular the argument will evolve all auxiliary color-changing operators using precisely (1).

Write $s=(E^{++}-E^{--})/2$, $\chi=\omega(s^2)=p/2$ and
$$
 C(x,t)=\omega(\alpha_t(s_x)s_0),\qquad
 M_2(t)=\chi^{-1}\sum_x x^2 C(x,t).
$$
For a step in the conjugate field the discrete gradient of the linear response is proportional to $C(x,t)$. In fact the derivative at zero of a site weight proportional to $\rho e^{h_x s}$ is $\rho s$, so the response is convolution with $C$. The color probabilities outside the doublet and the total doublet density stay unchanged to linear order in the initial perturbation. At each fixed time the sums converge absolutely as explained below.

The theorem is
$$
 \begin{aligned}
 M_2(t)&\ge0,\\
 \mathcal W(t)&=\left[\frac1t\int_0^t M_2(u)\,du\right]^{1/2}
                       \ \ge\ c t^{3/5} \qquad (t\ge1),\\
 \limsup_{t\to\infty}\frac{\log\mathcal W(t)}{\log t}
             &\ge\frac{3-\sqrt3}{2}.
 \end{aligned}                                                      \tag{2}
$$
Constants may depend on the probabilities and exchange. The same estimates hold for the running maximum of $\sqrt{M_2}$. We will also prove that for any two colors with $\epsilon_a p_a\ne\epsilon_b p_b$, including every opposite-parity pair, the norm of the integrated uniform $ab$ current grows at most as $C\sqrt t$. This last estimate concerns a color-changing current. Ballistic degrees of freedom in diagonal charge transport are compatible with the conclusion.

## 2. Locality and norms at nonuniform filling

We give details because the use of strings in an ordinary tensor representation could otherwise affect separation estimates. Take an orthonormal basis of one-site matrices in the scalar product $\omega(X^\dagger Y)$, consisting of the identity and centered homogeneous matrices. Ordered products of centered basis elements on distinct sites, together with the identity, are orthonormal in the product state. Indeed a nonzero pairing requires equal support and matching parity at every site. Bringing corresponding factors together in the product of the adjoint of the first word and the second word introduces total sign $+1$, since matching pairs are even. For disjoint regions the product state factors in the graded sense. An isolated centered factor always gives zero.

For a centered local observable $X$ collect its word coefficients according to the leftmost occupied site $x$, and translate their shapes so that the leftmost site is zero. Write the resulting shape vectors as $X_x^{\rm sh}$ and
$$
 X(k)=\sum_x e^{-ikx}X_x^{\rm sh},\qquad
 \langle X(k),Y(k)\rangle=\sum_b e^{ikb}\omega(X^\dagger\theta_bY).  \tag{3}
$$
Here $\theta_b$ translates by $b$. The second identity follows by matching shapes, with the inner product linear in its second argument. An expression summed over all simultaneous translations is interpreted in the zero-momentum space, with norm denoted by $\|\cdot\|$. Center products before using (3). For support in an interval of length $m$, $\|X(k)\|\le\sqrt m\|X\|_{2,\omega}$ by Cauchy-Schwarz on the anchors, with $\|X\|_{2,\omega}^2=\omega(X^\dagger X)$.

The group $\alpha_t$ is well defined in operator norm on local observables. For a proof, in finite volume first evolve inside the initial support interval, then expand by Duhamel with the next commutator at either end of that interval. Enlarge the interval by the boundary bond used and repeat. The two commutators together have norm bound $4|g|$, and internal evolutions are isometries. After $n$ enlargements the remainder is at most $(4|gt|)^n\|X\|_\infty/n!$. This uses only that each bond is even, so it commutes with all disjoint operators. Comparing the expansions gives the volume limit and
$$
   \|\alpha_t X-\alpha_t^{I^{+l}}X\|_\infty
       \le 2\|X\|_\infty \exp(4e|gt|-l)                            \tag{4}
$$
for support $I$, with $I^{+l}$ enlarged by $l$ sites at either end. This proves the assertions on absolute convergence for $C(x,t)$ by factorization and yields continuity of the fibers at all momenta by telescoping in the truncation radius. The same argument applies to time integrals on compact time intervals. Differentiating the field response at zero can also be justified term by term in this expansion, since each shell acquires at most a factor proportional to its size.

Each commutator with a single $P_{x,x+1}$ is symmetric in the product-state Hilbert space since the density commutes with $P_{x,x+1}$. It has norm at most two there. The commutator only acts on a word when the bond touches an occupied site. It cannot remove both sites of the bond since its conditional average over that pair vanishes. Thus it changes the size of a word by at most one and its leftmost site by at most one. In left-endpoint coordinates the generator in each fiber has the form
$$
              L(k)=L_{\rm diag}+e^{-ik}B+e^{ik}B^\dagger,
            \qquad \|B\|\le 2|g|.                                 \tag{5}
$$
Indeed a shift one to the left uses just the bond crossing that endpoint. The reverse shift is its translated adjoint. To justify the domains, on words of size at most $m$ the absolute matrix column sums of $L(k)$ are $O(m+1)$ uniformly in $k$, since each of at most $2m$ bonds has a fixed finite expansion. The corresponding row bound follows by symmetry on finite words, also after folding translations with phases. Thus the norm on that sector is at most $C(m+1)$, giving the bound $C^n(m+n)!/m!$ on the $n$th power applied to a unit vector there. Finite words are a dense set of analytic vectors and give a self-adjoint closure. The differences $L(k)-L(0)$ are bounded on a common domain, with norm at most $C|k|$ by (5). The fiber of $\alpha_t X$ is $e^{itL(k)}X(k)$. For instance the identity follows at small time by the commutator series for a local $X$, then at all times by the group law in the direct integral and the pointwise continuity in $k$ from (4) and (5). For the small-time series in operator norm count bonds meeting the growing interval at each step, giving the same factorial estimate with the initial interval length in place of $m$ and an enlarged constant.

## 3. The current and cut-off bilinear

For any one-site matrix unit define
$$
 \begin{aligned}
 Y_{ij}^{ab}&=i(E_i^{ab}-E_j^{ab})P_{ij}
       =i\sum_c\epsilon_c(E_i^{ac}E_j^{cb}-E_j^{ac}E_i^{cb}),\\
 j_x^{ab}&=gY_{x,x+1}^{ab},\qquad
 DE_x^{ab}=j_{x-1}^{ab}-j_x^{ab}.
 \end{aligned}                                                       \tag{6}
$$
Indeed $P_{ij}=P_{ji}$ by graded commutation. An adjacent permutation interchanges the two site algebras by conjugation. This gives the continuity equation and $i[gP_{x,x+1},Y_{x,x+1}^{ab}]=2g(E_x^{ab}-E_{x+1}^{ab})$. All currents are centered by stationarity of the single bond. Linear combinations labelled by $s$ use the same coefficients as $s$.

Set
$$
 X^{ab}=E^{ab}-\delta_{ab}p_a,\qquad z_a=\epsilon_a p_a .
$$
Replacing $E$ by $X$ in the bilinear formula in (6) leaves the additional linear term
$$
                  i(z_b-z_a)(X_i^{ab}-X_j^{ab}).                   \tag{7}
$$
The latter vanishes after summing translations at any fixed separation. In particular $\mathcal J^{ab}$, the zero-momentum vector of $j_0^{ab}$, is represented by centered two-site words only.

Take a smooth real function $\phi$ equal to one on $[0,1]$ and zero on $[2,\infty)$. For $R\ge 2$ put
$$
 f_r=\phi(r/R),\quad d_r=f_r-f_{r+1}\quad (r\ge1),\qquad
 Q_R^{ab}=\sum_{i<j} f_{j-i}Y_{ij}^{ab}.
$$
Define $u_{r+1}=u_{-r}=d_r$ for $r\ge1$ and $u_0=u_1=0$. The coefficients are supported at distances between $R-1$ and $2R+1$, satisfy $\sum u_r=2$, and have $j$th differences bounded by $C_jR^{-1-j}$. By (7) and orthogonality of distinct two-site supports up to translation,
$$
   \|Q_R^{ab}\|\le C\sqrt R,\qquad
   \langle\mathcal J^s,Q_R^s\rangle=2g\chi.                        \tag{8}
$$
Indeed the $s$ combination has no linear term even before summation, and $\omega((Y_{01}^s)^\dagger Y_{01}^s)=\omega((s_0-s_1)^2)=2\chi$.

The key exact identity is
$$
 \begin{aligned}
 D Q_R^{ab}&=2i(z_b-z_a)\mathcal J^{ab}+B_R^{ab},\\
 B_R^{ab}&=i\sum_{x,n}u_{n-x}\sum_c\epsilon_c
            \big(j_x^{ac}X_n^{cb}-X_n^{ac}j_x^{cb}\big).
 \end{aligned}                                                       \tag{9}
$$
To see this, the same-bond commutators computed after (6) telescope. In a different bond $(x,x+1)$ with spectator $n>x+1$ one combines the terms at $i=x,x+1$. The coefficient of $j_x^{ac}E_n^{cb}-E_n^{ac}j_x^{cb}$ after removing $i\epsilon_c$ is $f_{n-x-1}-f_{n-x}$. For $n<x$ reversing the endpoint order in (6) gives $f_{x-n}-f_{x+1-n}$. No odd factors are interchanged in this computation. Centering $E_n$ now produces $i(z_b-z_a)j_x^{ab}$ times the sum of the weights, proving (9).

The error has
$$
                            \|B_R^{ab}\|\le C R^{-1/2}.             \tag{10}
$$
For large $R$ the support of the centered current is disjoint from the centered distant factor. Expand each current in a fixed list of words supported on one or two sites. Each shape in the product has at most a fixed number of preimages under translation once the sign of the offset and the word are specified. Thus the squared norm is bounded by a constant times $\sum_r |u_r|^2$. Enlarging the constant covers bounded $R$.

Writing $I^{ab}(k,t)$ for the fiber of $\int_0^t\alpha_v j_0^{ab}\,dv$, we conclude for $z_a\ne z_b$ that
$$
     \sup_{0\le v\le T}\|I^{ab}(0,v)\|
       \le \frac{2\|Q_R^{ab}\|+T\|B_R^{ab}\|}{2|z_b-z_a|}
       \le C_{ab}\sqrt T\qquad(T\ge1),                            \tag{11}
$$
by taking $R=\max(2,T)$. The nonzero coefficient for every odd matrix unit is the sum of the two color probabilities in absolute value, even when all the probabilities coincide.

## 4. Which uniform currents enter the spin estimate?

Write $w(t)=\|I^s(0,t)\|$, $W(t)=\sup_{0\le v\le t}w(v)$ and $\mathcal J=\mathcal J^s$. For every zero-momentum vector $A$ in the domain of $L(0)$,
$$
    t|\langle\mathcal J,A\rangle|
       \le w(t)\|A\|+\|L(0)A\|\int_0^t w(v)\,dv .                  \tag{12}
$$
Indeed integrate $\langle\alpha_v\mathcal J,\alpha_v A\rangle$ by parts on the first factor, using the fiber group for both arguments. Applied to $A=Q_R^s$ with $R=\max(t,2)$, (8)–(10) give
$$
                         W(t)\ge c\sqrt t \qquad(t\ge1).           \tag{13}
$$

In $B_R^{aa}$ for $a=+,-$, the contribution of $c=a$ vanishes since the current and density are even and disjoint. For the other doublet color, the currents in (9) are the raising and lowering currents. The state and Hamiltonian are invariant under rotations of the doublet, so their integrated norms are at most $2W(T)$ for $0\le v\le T$. Indeed they are linear combinations with coefficients $1,\pm i$ of the two transverse components, both related to $s$ by rotation. For every other $c$ the currents involved are odd and satisfy (11). Thus every current on the first or second side of the product in $B_R^s$ has integrated norm bounded by $C W(T)$, by (13). No bound on the integrated current of the total doublet population has been used.

For any of these matrix-unit currents suppress the two color indices. Let $j(k)$ be the initial fiber and $I(k,v)$ the integrated fiber. Since $j_0$ is local, $\|j(k)-j(0)\|\le C|k|$. The inhomogeneous equation for $I$ gives
$$
 I(k,v)-I(0,v)=\int_0^v e^{i(v-y)L(k)}
   [j(k)-j(0)+i(L(k)-L(0))I(0,y)]\,dy .
$$
Consequently
$$
       \sup_{0\le v\le T}\|I(k,v)\|
                       \le C W(T)(1+|k|T),\quad T\ge1.            \tag{14}
$$
The fiber norms of a single evolved density $X^{ab}$ or instantaneous current stay bounded uniformly in $v,k$ by unitarity.

## 5. Two distant factors

For $T=\delta R$ with fixed sufficiently small $\delta>0$, take $0\le v\le T$. Write $U,V$ for centered homogeneous factors at the origin, each an evolved matrix unit with its mean removed, an instantaneous current, or its time integral up to $v$. For real coefficients $a_r$ supported on one sign of offsets, $R-2\le |r|\le 2R+2$, put
$$
   \mathcal B(a;U,V)=\sum_{x,r}a_r\,(\theta_x U)(\theta_{x+r}V),
                \qquad \widehat a(k)=\sum_r a_r e^{ikr}.
$$
Assume $\sum_r|a_r|\le C$. We claim that up to an additive $O(e^{-cR})$ in the squared norm,
$$
     \|\mathcal B(a;U,V)\|^2
        =\int_{-\pi}^{\pi}|\widehat a(k)|^2
             \|U(k)\|^2\|V(-k)\|^2\,\frac{dk}{2\pi}.              \tag{15}
$$
The same estimate holds with the two factors in the product written in reverse order.

Truncate each factor to radius $l=\lfloor R/12\rfloor$ using internal evolution, preserving centering and parity. The error in norm of (15)'s product vector is exponentially small. In fact compare consecutive truncations at radii $b,b+1$ from $l$ to infinity. By (4) one difference has operator norm at most $C(1+T)e^{4e|g|T-b+O(1)}$ and the other factor has operator norm at most $C(1+T)$. Centering and passing to the fiber cost at most $C\sqrt{1+R+b}$ by (3). Sum in $b$, choosing $\delta$ small. Polynomial losses can be absorbed in the exponential, also when passing to squared norms. The same single-factor bound applies uniformly in $k$ on the right.

For the truncated terms the four centers in the inner product are $0,r,b,b+r'$. If one is isolated by more than $2l$ the expectation vanishes. The original pairs each have separation greater than $4l$, so all nonzero terms split into two pairs, with $0$ paired with $b$ and $r$ with $b+r'$ since the offsets have the same sign. In this case the product state gives
$$
    \omega(U^\dagger\theta_bU)\,
             \omega(V^\dagger\theta_{b+r'-r}V).
$$
For odd factors this sign is positive. In the order $V^\dagger U^\dagger U V$ the two $U$ factors together are even. The reverse order follows the same way. Conversely the product of the two expectations already vanishes if either matched pair is too far apart. Summing and using (3) proves (15). This argument avoids assuming that odd operators are local in an ordinary ungraded tensor product.

Apply this result to $a_r=u_r$ or $\Delta u_r=u_{r+1}-u_r$, split into positive and negative groups. For each group Parseval and the finite-difference bounds after (8)'s definitions give
$$
  \int_{-\pi}^\pi|\widehat a(k)|^2(1+R|k|)^2\,\frac{dk}{2\pi}
     \le\begin{cases}
         C/R & (a=u),\\
         C/R^3 & (a=\Delta u).
        \end{cases}                                                \tag{16}
$$
Here $|k|\le \pi|e^{ik}-1|/2$ and splitting the groups creates no jump near zero. With $I(v)$ any of the integrated currents of Section 4, and $X(v),j(v)$ the corresponding spectator density and its instantaneous current, (14)–(16) give
$$
 \begin{aligned}
   \|\mathcal B(u;I(v),X(v))\|&\le C R^{-1/2} W(T),\\
   \|\mathcal B(\Delta u;I(v),j(v))\|&\le C R^{-3/2} W(T).
 \end{aligned}                                                       \tag{17}
$$
Both orders of multiplication are allowed.

## 6. Improved test vector

Take $R$ large enough that $T=\delta R\ge1$ and define
$$
             A_R=\frac1T\int_0^T\alpha_v Q_R^s\,dv .
$$
It satisfies
$$
  \|A_R\|\le C\sqrt R,\qquad
  |\langle\mathcal J,A_R\rangle|\ge |g|\chi,\qquad
  \|L(0)A_R\|\le C R^{-3/2}W(R).                                  \tag{18}
$$
The first bound follows from (8). For the second, $DQ_R^s=B_R^s$. Every term of the latter is a product of separated centered operators, and $\langle\mathcal J,\alpha_v B_R^s\rangle=O(e^{-cR})$ for $v\le T$. Indeed after the truncation in Section 5, no translate of the initial current can touch both factors and the term vanishes. Integrate the derivative and use (8).

For the last bound, $D A_R=T^{-1}\int_0^T\alpha_v B_R^s\,dv$. For each product in (9) integrate the current in time, moving the derivative onto the spectator. In the first order of multiplication this gives exactly
$$
  \int_0^T\mathcal B(u;j_{\rm first}(v),X(v))\,dv
    =\mathcal B(u;I(T),X(T))
       -\int_0^T\mathcal B(\Delta u;I(v),j_{\rm spectator}(v))\,dv.
$$
The difference of weights follows from $\partial_v X_n(v)=j_{n-1}(v)-j_n(v)$. The other order is preserved throughout the integration, so no exchange of operators at unequal times is necessary. The shell estimates in (4) justify these manipulations in the centered fibers. By (17) the norm after division by $T$ is at most $C W(T)(R^{-1/2}/T+R^{-3/2})$, proving (18).

Insert (18) in (12). For all $t\ge1$ and all sufficiently large $R$,
$$
             t\le C W(t)\left(\sqrt R+
                         \frac{tW(R)}{R^{3/2}}\right).              \tag{19}
$$
Put $R=t^{4/5}$ and use $W(R)\le W(t)$. Then $1\le C(y+y^2)$ with $y=W(t)t^{-3/5}$, proving the first growth bound for large $t$. For a bounded range use (13). If $W(t)\le C_\beta t^\beta$ with $\beta<1$, choose $R=t^{1/(2-\beta)}$ to get $W(t)\ge c_\beta t^{1-1/(4-2\beta)}$. The limsup exponent $b$ lies in $[3/5,1]$ by unitarity. For $b<1$ let $\beta$ decrease to $b$ to obtain $b\ge1-1/(4-2b)$, hence $b\ge(3-\sqrt3)/2$.

## 7. Returning to the spin response

By (6) and (3),
$$
  |e^{ik}-1|^2\|I^s(k,t)\|^2
   =\|(\alpha_t s_0)(k)-s_0(k)\|^2
   =2\sum_x(1-\cos kx)C(x,t).
$$
The correlation is real since $s_0$ commutes with the product density, and reflection and total doublet spin conservation give evenness and $\sum_x C(x,t)=\chi$. Divide by $k^2$ and pass to zero using (4) to conclude $\chi M_2(t)=w(t)^2$. This proves the nonnegativity in (2).

If $\mu$ is the spectral measure of $\mathcal J$ for $L(0)$, the spectral theorem gives
$$
 \frac1t\int_0^t w(u)^2\,du
   =\int\frac{2(1-\sin(\lambda t)/(\lambda t))}{\lambda^2}\,d\mu(\lambda)
   \asymp\int\frac{t^2}{1+\lambda^2t^2}\,d\mu(\lambda)
   \asymp W(t)^2 .
$$
Use the continuous values at zero. The second comparison uses the pointwise upper bound on $|(\exp(i\lambda u)-1)/\lambda|^2$ for $0\le u\le t$, and the fact that the average is bounded by the running maximum squared. This completes (2). In particular the real part of the Abel current integral with weight $e^{-u/t}$ grows at least as $c t^{1/5}$. These estimates leave open pointwise sharp-time asymptotics, control of the rescaled tails of the signed response, the KPZ shape, and the role of ballistic density modes in corrections to that shape.
