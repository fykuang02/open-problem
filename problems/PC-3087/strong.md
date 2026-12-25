# The strong-coupling diffusive window at full infinite temperature

Use the hopping-one Hamiltonian in [the width bound](lower.md) and take the thermodynamic limit of open chains first. For either $q=S^3$ or $q=\eta^3$ write
$$
 f_U(x,t)=\chi^{-1}\omega(q_0\alpha_t q_x),\qquad
 \chi=1/8,\qquad M_2(t)=\sum_x x^2 f_U(x,t).
$$
Use the two commuting half-chain transfers $Q_s,Q_\eta$ and their common variance $A_U(t)$ from [the transfer argument](transfer.md). We always keep all four on-site states in the trace, including the doublons.

## 1. Results and relation to earlier work

As $t\to\infty$ with $t^{3/2}/|U|\to0$, we obtain
$$
\begin{aligned}
 \sum_x f_U(x,t) F(x/\sqrt t)&\longrightarrow\int_{\mathbb R} g(y)F(y)\,dy,
 &g(y)&=\frac1{2\sqrt2}\exp(-\pi y^2/8),\\
 M_2(t)/t&\longrightarrow 4/\pi,
 &A_U(t)/\sqrt t&\longrightarrow \sqrt2/(4\pi),\\
 t^{-1/4}(Q_s,Q_\eta)&\ \Longrightarrow\,
                 \tfrac12\sqrt{|Z|}\,(G_s,G_\eta).
\end{aligned}                                                     \tag{H1}
$$
Here $Z,G_s,G_\eta$ are independent centered Gaussians of variances $1/\pi,1,1$. The first assertion holds for Schwartz $F$ and for each Fourier mode. The two limiting transfers are uncorrelated but share the same random variance. In the smaller window $t^{7/2}/U^2\to0$ we have the local and absolute-sum limits
$$
 \sqrt t\,\| f_U(\cdot,t)-g_t\|_\infty
       +\| f_U(\cdot,t)-g_t\|_{\ell^1}\longrightarrow0,\qquad
               g_t(x)=t^{-1/2}g(x/\sqrt t).                       \tag{H2}
$$
Both statements also hold with the resonant hopping defined below, the result of first sending $|U|\to\infty$ at fixed time. Our convention for the diffusion coefficient is $M_2(t)\sim 2Dt$, hence $D=2/\pi$. The time windows are sufficient conditions. The limits leave open the actual scale at which the diffusive approximation breaks down.

The separation into a free positional degree of freedom and two ordered strings is known. See [Murakami et al., Eq. (4) and the following discussion](https://arxiv.org/pdf/2212.06263#page=2). For the model projected onto no doublons, [Gamayun et al., Sec. 4, Eqs. (79)–(82)](https://arxiv.org/pdf/2301.13840#page=12) derive diffusive spin correlations. The variance rate here agrees with the integral in their Eq. (82) at constant occupation $\rho=1/2$, namely $\rho^{-2}\int_{-\pi}^{\pi} |2\sin k|\rho(1-\rho)\,dk/(2\pi)$. Their unbiased three-state infinite-temperature trace would instead have $\rho=2/3$. For that projected model [Fujimoto et al.](https://arxiv.org/pdf/2602.24008#page=3) derive the M-Wright law of the scaled spin transfer. See also [Moca et al., Eq. (1)](https://arxiv.org/pdf/2609.04814#page=1) on conditioning spin transfer on charge transfer. We give the full-trace two-sector calculation with uniform local and tail estimates, then prove growing-time comparison estimates for finite coupling. The latter include the displacement moment even though the finite-coupling response need not have a sign.

## 2. The resonant model

Write $H=UV+H_0$, with $V=\sum_x(n_{x\uparrow}-1/2)(n_{x\downarrow}-1/2)$. Split the hopping into
$$
 H_0=T_0+T_++T_-,\qquad [V,T_m]=m T_m,\qquad T_+^\dagger=T_-,
$$
where the changes $m=0,1,-1$ are determined on the hopping bond. They are the changes of the number of doublons since total particle number is conserved. Use a subscript $\mathrm r$ for the evolution by $T_0$. Adding $UV$ to $T_0$ makes no difference to any of our diagonal observations.

The resonant term interchanges a singly occupied site with an adjacent empty or doubly occupied site. With Fock order by site and then up before down, the amplitude is $-1$ across a vacancy and $+1$ across a doublon, as the latter hop crosses one occupied orbital in the ordering. Conjugation by the diagonal sign $(-1)^{\sum_x x n_{x\uparrow}n_{x\downarrow}}$ changes the second amplitude to $-1$. Thus each sector with prescribed ordered strings of spin labels on the singles and eta labels on the other sites is the open spinless hopping chain on the flags of single occupancy. The tracial two-time law of diagonal observations is obtained by drawing initial and final flag configurations $a,b$ from the free spinless chain at occupation $1/2$, then transporting each of the two independent strings of fair signs $\pm1/2$ by rank. Indeed the squared transition amplitudes are independent of both strings, and every initial flag configuration has the same number of labelings. Degenerate diagonal measurements give the same law by summing squared matrix entries in the corresponding blocks.

Put $Q_x=\sum_{j\le x} b_j-\sum_{j\le0} a_j$ in an open box containing $0,x$. Averaging the labels gives
$$
       f_{\rm r}(x,t)=2\,\mathbb E[a_0 b_x\,{\bf1}_{Q_x=0}].       \tag{H3}
$$
Here and below a finite-box formula at fixed $x,t$ passes to the line by increasing both boundary distances. The formula for spin follows from equality of ranks and $1/(4\chi)=2$. The eta calculation replaces the flags by their complements, which have the same law by the spinless staggered particle-hole symmetry. In particular the resonant profile is nonnegative with total mass one by conservation and locality.

## 3. Local limit and tails

Let $h$ denote the one-particle spinless hopping matrix. Use projections $P=P_{\le0}$ and $R=e^{ith}P_{\le x}e^{-ith}$, with $P_{\le x}$ the position cutoff. The exterior-power trace formula of [the transfer proof](transfer.md) gives
$$
 \phi_x(z)=\mathbb E e^{iz Q_x}=\det M,\qquad
                M=(1+e^{izR}e^{-izP})/2.
$$
The two-projection decomposition there works also for unequal ranks. Each angle $\theta$ gives a factor $1-\sin^2\theta\sin^2(z/2)$, including $\theta=\pi/2$ for paired orthogonal directions. The $|x|$ excess directions give factors $(1+e^{i\,{\rm sgn}(x)z})/2$. Thus $Q_x$ has the distribution of a sum of independent variables of absolute value at most one, with mean $x/2$ in total and variance
$$
 V_x=\tfrac14{\rm Tr}\big[(P-R)^2\big],\qquad
      {\rm Tr}(1-M^\dagger M)=4 V_x\sin^2(z/2)                     \tag{H4}
$$
for real $z$. This trace is the unnormalized one-particle trace. In the infinite-box limit
$$
 V_x=\tfrac14\sum_{j\in\mathbb Z}|j-x|\,J_j(2t)^2,\qquad
       V_x\ge V_0\sim t/\pi,\qquad |V_x-V_0|\le |x|/4.            \tag{H5}
$$
Indeed the projection trace in (H4) sums transition probabilities with differing initial and final cutoff indicators. For displacement $j$ the indicators disagree at $|j-x|$ initial positions. The line probabilities follow by Fourier transformation and the finite-box passage follows from the exponential tail of the hopping expansion at fixed $t$. The displacement law is symmetric. For displacement divided by $t$, the characteristic function at $p$ is the uniform $k$ average of $\exp(2it[\cos(k+p/t)-\cos k])$ up to reversal of $p$. It tends to that of $2\sin k$, with second moment exactly $2$ by differentiation. This proves the stated first absolute moment asymptotic.

To include the endpoints in (H3), put $A=|0\rangle\langle0|$ and $B=e^{ith}|x\rangle\langle x|e^{-ith}$. Then $\Phi_x(z)=\mathbb E[a_0 b_x e^{izQ_x}]$ is the coefficient of $rs$ in
$$
 \det\!\left[(1+e^{izR}(1+rB)e^{-izP}(1+sA))/2\right].
$$
Indeed the exterior power of $1+rB$ acts by $1+r$ on occupied states of its orbital and by one on the others. Uniformly in the box,
$$
 |\Phi_x(z)|\le C e^{-2 V_x\sin^2(z/2)},\qquad
 \frac{\Phi_x(z)}{\phi_x(z)}
   =\frac{1+|\langle x|e^{-ith}|0\rangle|^2}{4}+O(|z|)
                         \quad (|z|\le c).                       \tag{H6}
$$
For the bound, the matrix perturbations at $r,s,rs$ each have rank at most one and norm at most one. A determinant coefficient inserting $j=1,2$ rank-one matrices is bounded by the product of the largest $L-j$ singular values of $M$ in a box of $L$ sites. Indeed rotate the left and right insertion vectors into the first $j$ rows and columns respectively. The coefficient is the product of the two insertion volumes times a complementary minor, bounded by the exterior-power norm. A dependent family gives zero. Since $M$ is a contraction, (H4) bounds the product by $\exp(j/2-2 V_x\sin^2(z/2))$. Apply this to the single $rs$ insertion and the pair $r,s$. For small $z$, $M=1+O(|z|)$ in operator norm. Factoring out $M$ leaves a determinant with only the insertion vectors, of bounded dimension by the matrix determinant lemma. All vectors and $M^{-1}$ vary by $O(|z|)$, uniformly. At zero the coefficient is $(1+{\rm Tr}(AB))/4$ by expanding the determinant, proving (H6).

For $x/\sqrt t\to y$ the one-particle amplitude in (H6) tends to zero on the line. In its Fourier integral remove arbitrarily short neighborhoods of $\sin k=0$ and integrate by parts on the rest, where the phase derivative is of order $t$. For fixed $u$, (H4)–(H5) give
$$
 \phi_x(u/\sqrt t)\ \longrightarrow\
                    \exp(iuy/2-u^2/(2\pi)).
$$
The error in the centered logarithm after its quadratic term is bounded by $C |u|^3 V_x/t^{3/2}$ by the bounded independent summands. Invert (H3) on $[-\pi,\pi]$, with $z=u/\sqrt t$. The first bound of (H6) dominates the rescaled integral by $C e^{-cu^2}$. The limiting integral gives $\sqrt t f_{\rm r}(x,t)\to g(y)$. These arguments can all be made in boxes arbitrarily large at each $x,t$, approximating (H3), (H5) and the one-particle amplitude to any prescribed accuracy.

For all large $t$ one also has
$$
       f_{\rm r}(x,t)\le C t^{-1/2}
              \exp[-c x^2/(t+|x|)].                              \tag{H7}
$$
Split the independent summands for $Q_x$ into two groups, each carrying at least a third of the variance. This is possible greedily since $V_x$ is large and each summand has variance at most one. Each group has maximum atom at most $C/\sqrt{V_x}$ by Fourier inversion of its factors as in (H4). If the sum is zero, one group differs from its mean by at least $|x|/4$. Use Bernstein's inequality on that group and condition on it to bound the remaining atom. Now apply (H3) and (H5). Thus (H2) holds for the resonant evolution with convergence of every fixed polynomial moment in the rescaled coordinate.

At the transfer cut $Q_0$ counts the net change of the number of singles. Exactly $|Q_0|$ ranks change sides in each string, with opposite crossing directions. Consequently the joint characteristic function equals
$$
      \mathbb E\big[(\cos(z_s/2)\cos(z_\eta/2))^{|Q_0|}\big].
$$
Since $Q_0/\sqrt t\Rightarrow Z$ with bounded second moments, substitution of $t^{-1/4}(z_s,z_\eta)$ gives (H1) for the resonant transfers. The common variance is $\mathbb E|Q_0|/4$. This completes the resonant calculation.

## 4. Comparison of diagonal two-time tests

In an open box of $L$ sites use normalized Schatten norms $\|X\|_p=\omega(|X|^p)^{1/p}$. Put
$$
 B_U=UV+T_0,\quad S=T_+-T_-,\quad D_a=[S,T_0]+a[S,T_++T_-],
              \quad D_*=\int_0^1 D_a\,da.
$$
The sizes below are independent of the volume and $|U|\ge1$ except where displayed. For $p=2,4,8$,
$$
 \|S\|_p+\sup_{0\le a\le1}(\|D_a\|_p+\|[S,D_a]\|_p)\le C_p\sqrt L.
                                                                    \tag{H8}
$$
Each is a sum of uniformly bounded centered even terms on fixed-length intervals, with bounded multiplicity per site. Indeed disjoint terms commute, commutators have zero trace and each hopping term is off diagonal. In the expansion of the $p$th moment any isolated support forces zero by the product trace, leaving at most $p/2$ clusters and $O_p(L^{p/2})$ terms.

As $S$ is anti-Hermitian and $[S,V]=-(T_++T_-)$, Taylor's formula with integral remainder gives the exact identity
$$
 e^{S/U}H e^{-S/U}=B_U+E_U,\qquad
 E_U=\frac1U\int_0^1 e^{aS/U}D_a e^{-aS/U}\,da.                 \tag{H9}
$$
Indeed expand the on-site part to first order with second derivative remainder, and the hopping to order zero with first derivative remainder. Thus $\|E_U\|_p\le C_p\sqrt L/|U|$ and $\|E_U-D_*/U\|_p\le C_p\sqrt L/U^2$ by one more differentiation and (H8).

Let $W=e^{-itH}$ and $W_B=e^{-itB_U}$. For any two diagonal observables $X,Y$,
$$
 \left|\omega(X W^\dagger Y W)-\omega(X W_B^\dagger Y W_B)\right|
       \le C\|X\|_4\|Y\|_4\, (1+t)^2 L/U^2.                      \tag{H10}
$$
To prove it, Duhamel's formula and (H9) first give $\|W-W_B\|_4\le C(1+t)\sqrt L/|U|$, including the two conjugating factors. More precisely
$$
\begin{split}
 W&=W_B+U^{-1}Z_B+R_U,\qquad
 \|R_U\|_2\le C (1+t)^2 L/U^2,\\
 Z_B&=-S W_B+W_B S
       -i\int_0^t e^{-i(t-y)B_U}D_* e^{-iyB_U}\,dy .
\end{split}
$$
Indeed replacing $E_U$ by $D_*/U$ costs $Ct\sqrt L/U^2$ in norm two. With $B_U$ held fixed, expand $e^{-a S}e^{-it(B_U+aD_*)}e^{a S}$ at $a=0$ through first order. The second derivative is bounded in norm two by $C(1+t)^2 L$ since each term has two insertions of $S$ or $D_*$ between unitary factors, controlled by (H8) and the Schatten Hölder inequality.

The probability $|W_{ij}|^2$ between any two Fock states is even in $U$. The staggered gauge on both species takes $H(U)$ to $-H(-U)$, and both Hamiltonians are real in this basis. The same probability for $W_B$ is independent of $U$. In the linear term $\overline{(W_B)_{ij}}(Z_B)_{ij}$ the two states must have equal $V$ eigenvalue. Then $S$ and $[S,T_0]$ cannot contribute. The remaining insertion $[T_+,T_-]$ preserves $V$, so the on-site phases cancel exactly. The linear term before its factor $1/U$ is therefore independent of $U$. Average the test at $U$ and $-U$. The surviving errors linear in $R_U$ and quadratic in $W-W_B$ are bounded by
$$
  \|X\|_4\|Y\|_4(2\|R_U\|_2+\|W-W_B\|_4^2)
$$
by tracial Hölder, proving (H10).

Here are the localization details used throughout. The bound (L5) in [the width proof](lower.md) holds uniformly for both models since each has bounded bonds, independently of the on-site term. Thus at fixed time one can first work in any sufficiently large finite box, then pass to the line. This also proves convergence to the resonant diagonal tests at fixed time as $|U|\to\infty$ by first fixing the approximation box and using (H10). For $t\ge1$ take $n=\lceil C_0 t\rceil$ with $C_0$ a sufficiently large absolute constant. Both profiles have exponentially small absolute tails outside $[-n,n]$, even with fixed polynomial weights. Indeed truncate the evolved observable short of the other site and use centering. The same estimate holds inside finite open chains at separation $>n$ by truncating within the chain. Replacing a line correlation by its open-box version when the evolved site has boundary distance at least $n$ also costs $O(e^{-ct})$. Fixed polynomial losses can be absorbed by reducing $c$.

For transfers use a box with both boundaries at distance at least $n$ from the cut. The change of each half-chain charge is the time integral of a bounded bond current. Thus its error in operator norm relative to larger boxes is $O(e^{-ct})$, also for the resonant model. For characteristic functions use Section 2 of [the transfer argument](transfer.md), or compare the unitary exponentials of the same initial half-chain charge plus these two integrated changes. In a larger box add the common initial charge on extra sites to both times of the smaller-box measurement. This leaves its characteristic function unchanged and bounds the difference of the two characteristic functions by $C(|z_s|+|z_\eta|)e^{-ct}$. The variance error is exponentially small too, by the norm bound $Ct$ on each change. Hence (H10) with two diagonal phases and $L=O(t)$ proves convergence of the scaled joint transfer characteristic function in (H1).

For any diagonal linear test $\sum_i a_i q_i$, its norm four is at most $C\|a\|_{\ell^2}$ by independence and centering in the trace. In a box $[-4n,4n]$ use (H10) with
$$
 X=(2n+1)^{-1/2}\sum_{|i|\le n} e^{-iki}q_i,\qquad
 Y=(2n+1)^{-1/2}\sum_{|j|\le 2n} e^{ikj}q_j.
$$
Up to exponentially small errors each $i$ sees the whole line sum in $j-i$. Thus
$$
 \sup_k\left|\sum_x e^{ikx}(f_U-f_{\rm r})(x,t)\right|
             \le C t^3/U^2+C e^{-ct}.                           \tag{H11}
$$
This proves the smooth-profile part of (H1) by Fourier inversion. Parseval gives the same bound in $\ell^2$, hence also in $\ell^\infty$. Cauchy–Schwarz on $[-n,n]$ and the exponential tails now give (H2) from the resonant calculation.

## 5. Comparison on the scale of the diffusive moments

To prove the remaining assertions of (H1) we compare **changes** of smooth charges, which have smaller tracial norms than the charges themselves. Continue to use $L\asymp t$, $t\ge1$. Let $X=\sum_i a_i q_i$ with real weights satisfying $|a_{i+1}-a_i|\le1$, or take the left-half charge. Define
$$
      N_X=\begin{cases}
       t^{1/4} &\text{for the left-half charge},\\
       \sqrt{Lt} &\text{for general weights as above}.
      \end{cases}
$$
The following estimate holds also with any fixed upper bound on the slope, changing constants. For $0\le s\le t$,
$$
             \|\alpha^{\rm r}_s X-X\|_4\le C N_X.                \tag{H12}
$$
Indeed for self-adjoint $X$ and $Y=\alpha^{\rm r}_s X$, the fourth moment of the measured two-time difference exceeds $\omega((Y-X)^4)$ by exactly $\|[Y,X]\|_2^2$ by expansion and cyclicity. It suffices to bound the measured moment. For the half-chain this is bounded by $C\,\mathbb E Q_0^2\le C L$ by the independent signs and (H4).

For general weights, let $d_i$ be the displacement of the label initially at $i$ in the relevant string, setting it to zero if absent. Uniformly in $i$ and in the open box,
$$
        {\mathbb P}(|d_i|\ge r)\le C e^{-c r^2/L},\qquad r\ge1.
$$
For a displacement to the right by at least $r$ the final flag count through $i+r-1$ is strictly less than the initial count through $i$. The difference has mean $(r-1)/2$. For a displacement to the left by at least $r$ the final count through $i-r$ is at least the initial count through $i$, with mean difference $-r/2$. A displacement outside the box is impossible. Use the independent bounded summands of (H4), now for cuts based at $i$, at most $L$ in number, and Hoeffding's inequality. Complementary flags give the same estimate. In particular $\mathbb E d_i^4\le C L^2$. Conditional on the flags the measured change is a sum of independent signs times half the weight differences. Its fourth moment is bounded by $C(\sum_i d_i^2)^2$. Averaging gives at most $C L^4\le C' N_X^4$, proving (H12).

Every local term of $S,D_a$ commutes with the total $q$ on its support. Subtracting a constant from the weights there bounds its commutator with $X$ by an absolute constant, and the commutator is centered. Hence
$$
    \|[S,X]\|_4+\sup_a\|[D_a,X]\|_4\le C\sqrt L.
$$
Using (H9) and moving the conjugation from $D_a$ onto $X$ gives
$$
 \|[E_U,X]\|_2\le C\frac{\sqrt L}{|U|}
                         \left(1+\frac{\sqrt L}{|U|}\right).
$$
Indeed conjugating $X$ by $e^{-aS/U}$ changes it in norm four by at most $C\sqrt L/|U|$. Pair this difference with $D_a$ by Hölder. Since $\alpha_s^{B_U}X=\alpha_s^{\rm r}X$, (H12) then gives
$$
\begin{split}
 \|[E_U,\alpha_s^{B_U}X]\|_2
 &\le \|[E_U,X]\|_2+2\|E_U\|_4\|\alpha_s^{\rm r} X-X\|_4\\
 &\le C\sqrt L\, N_X/|U|
 \qquad (\sqrt L\le |U|).
\end{split}
$$
Duhamel's formula integrates this estimate for the comparison of $B_U+E_U$ with $B_U$. In undoing the two rotations of (H9), the initial one costs at most $\|[S,X]\|_2/|U|$, and the final one on the reference evolution costs at most
$$
  \big(\|[S,X]\|_2+2\|S\|_4\|\alpha_t^{\rm r}X-X\|_4\big)/|U|.
$$
The error already estimated is unchanged in norm under that final rotation. Thus
$$
 \|(\alpha_t-\alpha_t^{\rm r})X\|_2
          \le C\frac{t^{3/2}}{|U|}\,N_X .                        \tag{H13}
$$
Taking the half-chain and using (H12), (H13) and the cut localization proves the variance limit in (H1).

For the second displacement moment work again in $[-4n,4n]$, with $n$ chosen after (H10). Take $X,Y$ of the above form with weights
$$
           a_i=(n-|i|)_+,\qquad b_i=i^2/n,
$$
of bounded slopes. For either finite-box evolution write $\Delta X=\alpha_t X-X$ and similarly for $Y$. By conservation, stationarity, and the equal-time product trace,
$$
 \omega(\Delta X\Delta Y)=
  \sum_{i,j}(a_i-a_j)(b_i-b_j)\,\omega(q_i\alpha_t q_j).
$$
Both row and column sums of the pairing on the right equal $\chi$. For $|j-i|\le n$ every nonzero term has both sites within $[-2n,2n]$. Replace by the line correlation at displacement $x=j-i$, with exponentially small total error as above. Larger separations are negligible even with the weights. For $|x|\le n$ the sum of weights equals
$$
 \sum_i (a_i-a_{i+x})(b_i-b_{i+x})
   =\sum_i a_i(2b_i-b_{i+x}-b_{i-x})
   =-2 n x^2,
$$
using the same formulas extended to the line and $\sum_i a_i=n^2$. Consequently $\omega(\Delta X\Delta Y)=-2n\chi M_2(t)+O(e^{-ct})$ for the corresponding model. The difference of these pairings between the two models is $o(Lt)$ by (H12)–(H13) in the stated window. Dividing by $2n\chi t$ proves the second-moment assertion. This step uses signed correlations throughout.

## 6. Simultaneous zero transfer

The shared variance in (H1) has a local signature. When $t\to\infty$ with $t^{7/2}/(U^2\log t)\to0$, including the smaller window of (H2),
$$
        {\mathbb P}_U(Q_s=Q_\eta=0)
              \sim \frac{\log t}{\pi\sqrt{2t}}.                  \tag{H14}
$$
In fact the full unscaled joint transfer laws for the two evolutions differ in total variation by at most $C t^3/U^2+C e^{-ct}$. First, in a finite box the proof of (H10) compares the entire initial and final Fock-state law. Sum the absolute errors after averaging the probabilities at $U,-U$. With the normalization by the Hilbert-space dimension the bound is $2\|R_U\|_2+\|W-W_B\|_2^2$ by entrywise Cauchy–Schwarz. Taking the transfer as a function of the two configurations cannot increase the distance. Next, for a box of size $O(t)$ as in Section 4 each point mass differs from its infinite-volume counterpart by at most $C e^{-ct}$ by characteristic-function inversion on $[-2\pi,2\pi]^2$ and cut localization. The finite law has at most $O(t^2)$ possible points. Summing there and bounding the mass outside by normalization gives the total variation estimate.

For the resonant law let $p_t(j)={\mathbb P}_{\rm r}(Q_0=j)$ for the flag transfer of Section 3. The same inversion used there, without the endpoint insertions, gives
$$
  \sup_j\left|\sqrt t\,p_t(j)-2^{-1/2}e^{-\pi j^2/(2t)}\right|=o(1).
$$
Indeed the rescaled characteristic functions, extended by zero off the inversion interval, converge in $L^1$ by (H4)–(H5) and the Gaussian domination, and the Fourier phases have modulus one. By sign independence the joint zero probability is
$$
 p_t(0)+\sum_{m\ge1}\big(p_t(2m)+p_t(-2m)\big)
                \left(4^{-m}\binom{2m}{m}\right)^2 .
$$
The square equals $1/(\pi m)+O(m^{-2})$ by Stirling's formula. The part $m>\sqrt t$ is $O(t^{-1/2})$ by normalization. Up to $\sqrt t$, the uniform local limit gives the leading sum
$$
 \frac{2}{\pi\sqrt{2t}}\sum_{1\le m\le\sqrt t}\frac{e^{-2\pi m^2/t}}m
       \sim\frac{\log t}{\pi\sqrt{2t}},
$$
since removing the exponential changes the sum inside by $O(1)$. This proves (H14) by the comparison just established.
