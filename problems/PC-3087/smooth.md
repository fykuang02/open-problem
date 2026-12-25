# Extension of the first correction to smooth spatial tests

Use (V1)–(V7) and (P1). Fix $a\ge0$, let $\lambda=U\sqrt t$, $t\to\infty$, $0<|\lambda|\to0$, and write
$$
            \Delta_t(p)=F_U(p/t,at)-F_0(p/t,at).
$$
We prove for all real $p$ and all sufficiently large $t$ and small $|\lambda|$,
$$
           |\Delta_t(p)|\le C_a|\lambda|^2(1+|p|)^2 .              \tag{S1}
$$
Consequently for any test $\varphi(x)=\int e^{ipx}\,d\mu(p)$ with $\int(1+p^2)\,d|\mu|(p)<\infty$, in particular any Schwartz function,
$$
 \begin{aligned}
 &\frac1{\chi\lambda^2}\sum_x\varphi(x/t)
      [C_U(x,at)-C_0(x,at)]\\
 &\qquad\longrightarrow
     \frac{a}{2\pi^2}\left[
        \frac14\int_{-2}^{2}\varphi(av)\,dv
           -\frac{\varphi(-2a)+\varphi(2a)}2\right].               \tag{S2}
 \end{aligned}
$$
This follows by the [closed form](fronts.md) for (P1) and dominated convergence. Fourier integration at fixed $t$ is justified by the spatial decay in Section 1 of [the upper bound](upper.md). The test class includes compactly supported functions with three square-integrable weak derivatives, by Cauchy–Schwarz in frequency. The subtraction is of the exact finite-time free answer.

## 1. A tunable microscopic commutator

Write $P=1+|p|$ and assume $|p|\le t/10$, so $|p_t|\le C P$. At a spatial length $l t$ with $0<l\le1$, choose the cutoff in (V5) as follows when $lt\ge4$. Take nonnegative even weights $e_r$ supported on $lt\le|r|\le2lt$ with $\sum_{r>0}e_r=1$ and $e_r\le C/(lt)$, for instance uniform on these positive integers and their negatives. Set
$$
   d_r=(e_r+e_{r-1})/2,\qquad
   f_r=\sum_{n>r}d_n\quad(r\ge1).
$$
Thus $f_1=1$, $d_0=d_1=0$, $d_{1-r}=d_r$, as required in (V5). Denote the resulting $C_t,B_t$ by $C_l,B_l$ with the same $t$ normalizations, and set $A_l=K+\lambda C_l$. We use only finite sums in the defining translation-invariant derivations. When $lt<4$ take $C_l=0$, $B_l=[G_t,K]/\lambda$. For either choice
$$
 [G_t,A_l]=\lambda B_l,\qquad
 \|C_l|_m\|\le C(m+1)^{3/2}\sqrt l,\qquad
 \|B_l|_m\|\le C(m+1)^{3/2}/\sqrt l,                              \tag{S3}
$$
where the restriction means input Majorana degree $m$. To sharpen (V6), among the three newly created Majorana indices at least two belong to one complete acting bilinear, on the same or neighboring sites. There are at most $C(m+1)$ choices for this pair in an output and $O(m+1)$ for the remaining index. Its missing partner is within one site. Hence at most $C(m+1)^2$ choices occur per output. The sum of squares before combining terms at one input is $O((m+1)l)$ for $C_l$ and $O((m+1)/l)$ for $B_l$ by their weight bounds. Cauchy–Schwarz and adjoints give (S3) since all anchor phases are unimodular. For $lt<4$ the formula for $B_l$ is a fixed-range quartic commutator times $\sqrt t\le2/\sqrt l$, by (U4), giving the same estimate.

At the main length $L=1/P$ we have $Lt\ge4$ for sufficiently large $t$. There is also an exact identity
$$
  B_L=[K,T_L],\qquad
  T_L=\operatorname{ad}_{\,i\sqrt t\,\sum_{x,y}e_{y-x}
                    (S_x^1 S_y^1+S_x^2 S_y^2)/2},\qquad
     \|T_L|_m\|\le C(m+1)^{3/2}/\sqrt L .                          \tag{S4}
$$
In fact $[\mathcal J^3,S_x^\pm]=\pm(j_{x-1}^\pm+j_x^\pm)/2$ by the bilinear commutator and the anticommutator of distinct spin matrices being zero. Apply this to each factor in $T_L$. Evenness of $e$ combines the two contributions. The mean of its two translates is exactly $d_r$, giving (S4) by Jacobi. Its degree bound follows as in (S3).

## 2. Frequency estimates for a finite graph approximation

For $0\le b\le a$ use the polynomial lifts of (V7)–(P4) with the main length $L$. We will implement the exponential and its generator by finite polynomials below. Until then the exponential notation denotes its coefficients at each fixed order of $\lambda$ via the recursion, with no infinite nonlinear exponential assumed. Write $g(x)=\exp(i p_t b x)$, $X=g(A_L)s$ and $h=(\partial_b-G_t)X$. For each fixed order, the exponential coefficient exists by boundedness of $K$ on bounded degree. The identity of formal coefficients is
$$
 h=i p_t\lambda g(A_L) C_Ls
       -\lambda[g(A_L),T_L]s
       +\lambda^2\,dg(A_L;[C_L,T_L])s .                           \tag{S5}
$$
Here $dg(A;B)$ inserts $B$ once in every possible position in each power. Indeed the recursion gives $G_t X=g(A_L)ip_t K s+\lambda dg(A_L;B_L)s$. Use $K=A_L-\lambda C_L$ and $B_L=[A_L,T_L]-\lambda[C_L,T_L]$.

The order $j\ge1$ coefficients of $X,h$ are bounded by
$$
             C_a^{\,j+1}\left(\sqrt P\sqrt{j+1}\right)^j .        \tag{S6}
$$
For $X$, use the ordered integral of $j$ insertions of $C_L$ between unitary exponentials of $K$. Its norm is bounded by
$$
        (C_a P)^j(j+1)^{3j/2} L^{j/2}/j! ,
$$
since the degree is at most $2+2j$. The ordered integral follows by collecting intervening powers of $K$ in the Taylor series, equivalently by iterated Duhamel on bounded-degree truncations. In (S5), the first two terms use $j-1$ such insertions and cost an additional factor bounded by $C(j+1)^{3/2}\sqrt P$. The last term uses $j-2$ insertions and one $[C_L,T_L]$, of norm at most $C(j+1)^3$, with an extra integration length $O_a(P)$ and the possible choices of position. These fixed polynomial factors in $j+1$ are absorbed into $C_a^{j+1}$. This proves (S6). The order-zero terms are the free trajectory and zero defect. The first-order terms have degree four and are orthogonal to every free trajectory of $s$, which has degree two.

### Finite polynomial implementation

We give details since a plain Taylor polynomial at large frequency may have large contributions in sectors of increasing degree. Take
$$
    T=1+\log(1/|\lambda|),\qquad M=P+T,\qquad
    B=\lceil B_0 M\rceil,\quad l=L e^{-C_0M},\quad
    n=\lceil C_1 BM\rceil .
$$
Restrict first to $P\le c_a/|\lambda|$, where $c_a>0$ is chosen sufficiently small. Replace $g$ by its Taylor polynomial through degree $n$ and replace $C_L$ by
$$
                 C_l+\zeta(C_L-C_l).
$$
In (V7) use $B_l+\zeta(B_L-B_l)$ as well. Keep the coefficients through order $B$ in the **auxiliary scalar** $\zeta$ and add them. This operation is a linear combination of finite graph pairs. The physical $G_t$ is unchanged. In particular the resulting $X,h$ are genuine finite polynomials with $h=(\partial_b-G_t)X$ and $X(0)=s$.

The coefficients through order $B$ in $\lambda$ are exactly those of the main-length Taylor polynomial, since the auxiliary degree at each order $j$ is at most $j$. We check that all errors compared with retaining orders $0,\ldots,B$ of the untruncated fixed-order expressions are $O_a(|\lambda|^4)$ in norm, uniformly in $b$. The following bounds refer to the **original** recursion, so no commutator identity at the short length is needed.

Expand a fixed coefficient of order $j$ in length choices $l,L$. The sum of absolute combinatorial weights from retaining the auxiliary coefficients is at most $3^j$. Each term of the untruncated ordered-integral bound including $|\lambda|^j$ is at most
$$
   (1+j+P)^{C} L^{-1} e^{C_0M}
     \big(C_a|\lambda|\sqrt P\sqrt{j+1}\big)^j .                 \tag{S7}
$$
Here and in what follows constants may increase to absorb $3^j$. Indeed $j$ insertions of the short or long $C$ cost at most the all-long bound. The single possible marked $B$ from the recursion replaces one $\sqrt l$ by $1/\sqrt l$ at worst, hence the factor $1/l$. A time derivative or source $ip_t K s$ and the choice of marked position cost at most an additional polynomial. The same estimate with a multiplier
$$
         \sum_{k> n-j-1}
                  [C_a P(j+1)]^k/k!
$$
bounds the Taylor tail at orders $j\le4B$. This follows by majorizing the intervening powers of $K$ on the time simplex, where the interval lengths sum to $|p_t b|$, allowing one lost Taylor power for a derivative. For $j\le4B$ this multiplier is at most $e^{-C_1 BM/2}$ by taking $C_1$ large enough. It absorbs $e^{C_0M}$, polynomial losses and the finite sum of tails.

For $B<j\le4B$ the untruncated bound (S7) itself is exponentially small in $M$ after choosing $c_a$ small. Indeed $|\lambda|\sqrt{P(j+1)}\le C\sqrt{B_0}|\lambda|M$ and $|\lambda|M\le c_a+|\lambda|T$. Thus the power in (S7) can be made at most $e^{-10j}$, and $B_0$ can be taken larger than $2C_0+10$. For $4B<j\le n$, use absolute Taylor sums in place of the intervening unitaries, costing at most $e^{C_a M(j+1)}$. At least $j-B$ insertions must have short length, since an insertion of length $L$ requires a factor of $\zeta$. Thus (S7) gains a factor $e^{-C_0M(j-B)/2}$ even with its displayed $1/l$ for the marked insertion. This gain dominates the absolute Taylor loss and all other factors by taking $C_0$ sufficiently large first. More explicitly $j\le n=O(M^2)$, so the logarithm of the base of the power in (S7) is bounded above by $O_a(1)+O(\log M)$ at fixed $B_0,C_1$, which is $o(M)$ as $|\lambda|\to0$. The choices are therefore consistent in the order $C_0,B_0,C_1$ large, then $c_a$ small. The total error is $O_a(e^{-4T})$ as claimed.

Summing (S6) for $2\le j\le B$ with the powers of $\lambda$ gives $O_a(\lambda^2 P)$ because $C_a|\lambda|\sqrt{P(B+1)}$ is small, after factoring out the first two powers and summing a polynomial times a geometric series. We have proved the uniform bounds
$$
    X(b)=F_{b,t}+\lambda X_1(b)+O_a(\lambda^2P),\qquad
    h(b)=\lambda h_1(b)+O_a(\lambda^2P),\qquad
    \|X_1(b)\|+\|h_1(b)\|\le C_a\sqrt P ,
$$
where $F_{b,t}$ is the exact free trajectory and $X_1,h_1$ have degree four. The same argument holds on negative times in $[-a,0]$.

## 3. The scalar bound

Duhamel gives $\|e^{bG_t}s-F_{b,t}\|\le C_a|\lambda|\sqrt P$ for $|b|\le a$. In the pairing of $s$ with the forward Duhamel identity, the defect is paired with $e^{-(a-b)G_t}s$. Replacing this latter vector by its free counterpart costs $O_a(\lambda^2P)$ after time integration, and all order-one terms then vanish by degree orthogonality. Hence $|\Delta_t(p)|\le C_a\lambda^2 P$ for $P\le c_a/|\lambda|$ and $|p|\le t/10$.

If $P>c_a/|\lambda|$, unitarity alone gives $|\Delta_t(p)|\le2\le C_a\lambda^2 P^2$. If $|p|>t/10$, ordinary Duhamel to second order about the free microscopic dynamics gives $|\Delta_t(p)|\le C_a U^2 t^2=C_a\lambda^2t$. Indeed the first interaction commutator maps the freely evolved degree-two state to degree four, orthogonal to the free test, and two interaction commutators with free evolution between them have uniformly bounded norm on these degrees. One may use finite-word approximations in the bounded-degree sectors, where both free and interaction commutators are bounded for every real momentum, to justify the two integrations. Since $t\le10P$ in this case, this proves (S1).

## 4. A sharp-time rate for the comparison of transfers

Here take $a=1$ and write
$$
      E_t(p)=\|(e^{G_t}-e^{G_t^0})s\|
$$
with $G_t^0$ the free generator at the same momentum. For $|p|\le\pi t$ we have
$$
    |\Delta_t(p)|+E_t(p)^2
     \le C
      \begin{cases}
        \lambda^2 p^2,& |p|\le1,\\
        \lambda^2 P^{3/2},& |p|\ge1,\quad P\le c|\lambda|^{-4/3},\\
        1,&P>c|\lambda|^{-4/3}.
      \end{cases}                                                  \tag{S8}
$$
This adjustment of the frequency cutoff is useful in the integrated observable. For the first range, (P4)–(P8) on a compact complex disk give $E_t(p)\le C|\lambda|$ there, by Duhamel and (V2). At zero both evolutions fix $s$, so Cauchy's formula gives the factor $|p|$. For the scalar use (P1) and evenness. The final range uses unitarity.

In the intermediate range take the main length $L=P^{-3/2}$. If $tL<4$ or $|p|>t/10$, ordinary Duhamel gives $E_t(p)\le C |U|t$ and $|\Delta_t(p)|\le C U^2t^2$ as in Section 3. Since $t\le C P^{3/2}$ there, (S8) follows. Otherwise (S4) holds at this length. In (S5)–(S7) each ordinary insertion now has scale $P\sqrt L=P^{1/4}$, the single marked commutator with $T_L$ has scale $L^{-1/2}=P^{3/4}$, and the term with $[C_L,T_L]$ retains scale $P$ and starts at order two. Thus for $j\ge1$ the coefficient bounds for $X$ and $h$ are respectively
$$
      C^{j+1}P^{j/4}(j+1)^{j/2},\qquad
      C^{j+1}P^{(j+2)/4}(j+1)^{j/2}.
$$
Indeed the second bound allows either one marked factor of size $P^{3/4}$ in place of $P^{1/4}$ or a marked double factor of size $P$ in place of $P^{1/2}$. The proof of the finite polynomial construction is unchanged with the base in (S7) replaced by $C|\lambda|P^{1/4}\sqrt{j+1}$ and $L^{-1}=P^{3/2}$. For $j\le4B$ this base is bounded by
$$
    C\sqrt{B_0}\,|\lambda| (P+1+\log(1/|\lambda|))^{3/4},
$$
which is sufficiently small for $P\le c|\lambda|^{-4/3}$ upon first fixing the construction constants and then choosing $c$ small. This explains the restriction on the intermediate range. After summation the first-order terms have size at most $C|\lambda|P^{3/4}$, and both remainders from order two have size at most $C\lambda^2P$. Section 3 then gives (S8) by orthogonality and the squared first-order bound.

With $I_U(t)=\int_0^t\alpha_u j_0^3\,du$ the integrated current of one physical bond and $A_U(t)=\|I_U(t)\|_{2,\omega}^2$ as in (T2), the result is
$$
    \frac{\|I_U(t)-I_0(t)\|_{2,\omega}^2}{t}
          +\frac{|A_U(t)-A_0(t)|}{t}
              \le C|\lambda|^{4/3}.                              \tag{S9}
$$
For the first term use spin continuity, (V2) and Parseval as in (T4)–(T5), rotating the normalized positive spin test to Cartesian spin by isotropy. This gives the integral of $\chi E_t(p)^2/[t^2|1-e^{ip/t}|^2]$ on $|p|\le\pi t$ with measure $dp/(2\pi)$. For the second use (T2) and $|x|=\int_{-\pi}^{\pi}(1-\cos(kx))/(1-\cos k)\,dk/(2\pi)$ to get the absolute value of the integral of $-\chi\Delta_t(p)/[t^2(1-\cos(p/t))]$. Both denominators are bounded below by a constant times $p^2$ on this period. Applying (S8), the intermediate part costs at most $C\lambda^2(1+|\lambda|^{-4/3})^{1/2}$ and the last part at most $C|\lambda|^{4/3}$. This proves (S9). The same holds for eta charge by particle-hole substitution. The comparison of scaled transfer characteristic functions in (T5) therefore has error at most $C(|z_s|+|z_\eta|)|\lambda|^{2/3}$ at arguments $(z_s,z_\eta)$ relative to the free transfer at the same time. This estimate does not compute a second-order sharp-time transfer coefficient.
