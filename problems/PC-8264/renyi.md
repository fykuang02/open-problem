# Small-order Rényi entropies and finite-region rank

This appendix uses $\tau=|Jt|$, $S^a=\sigma^a/2$ and the initially filled left half of the chain. Let $\rho_R(\tau)$ be the right-half state on the infinite chain at fixed time. Write
$$
 S_\alpha(\tau)=\frac{\log\operatorname{Tr}\rho_R(\tau)^\alpha}{1-\alpha}
 \qquad(0<\alpha<1).
$$
All logarithms are natural.

## Scope of the results

* At every $\tau>0$ the half-chain Schmidt rank is infinite, although $S_\alpha(\tau)$ is finite for every $\alpha>0$ (with the usual definition at and above one).
* Outside one countable set of times, the reduced state of **every finite set of sites** has full rank. This includes sets that cross the cut. For a prescribed finite set, the possible exceptional times are isolated. This statement does not exclude a rank loss at an exceptional time.
* For almost every fixed $\tau>0$,
  $$
     \lim_{\alpha\downarrow0}\alpha\log(1/\alpha)\,S_\alpha(\tau)
        =\frac{\pi^2}{48}.                                      \tag{R1}
  $$
* In the joint regime $T\ge1$, $\alpha\downarrow0$, $\alpha T\to0$, for each fixed $0\le a<b<\infty$,
  $$
    \int_a^b\left|\alpha\log\!\frac1{\alpha T}\,S_\alpha(Tu)
                      -\frac{\pi^2}{48}\right|\,du\longrightarrow0 .
                                                                  \tag{R2}
  $$
  In particular this gives a long-time window average if $T\to\infty$ and the order decreases faster than $1/T$.

The estimates concern small Schmidt coefficients. Infinite rank alone gives no growing lower bound on the von Neumann entropy. Neither (R1) nor (R2) determines the asymptotics at a fixed positive Rényi order as time tends to infinity.

## 1. Diagram amplitudes

Let $A$ be the finite subset of nonnegative integers $a$ for which site $a+1$ on the right is filled. Let $B$ consist of the nonnegative $b$ for which site $-b$ on the left is empty. Their cardinalities agree. Define
$$
 w_A=\sum_{a\in A}(a+1/2),\qquad n=w_A+w_B .
$$
Here $n$ is the inversion count. Indeed the displacement of the particles relative to their initial positions is the sum of the occupied positions added minus those removed. Equivalently, if $x_i$ are particle positions in decreasing order, the numbers $x_i+i-1$ form the rows of a partition $\lambda$ of $n$. Each allowed exchange adds or removes one box.

Let $F_{AB}(z)$ be the amplitude of this configuration in $\exp(-izH)\phi$, where $\phi$ is the wall and $H=\sum_j(1-p_j)/2$ with $p_j$ the adjacent swap. The change of sign from the opposite exchange convention conjugates real-time amplitudes. Put $F_{AB}=0$ for unequal cardinalities. The singular values of $F(\tau)$ are the Schmidt coefficients. Write $f^\lambda$ for the number of paths that only add boxes from the empty diagram to $\lambda$.

Here are estimates used below. For a universal $C$,
$$
 \begin{split}
 F_{AB}(z)&=(iz/2)^n f^\lambda/n!+O_\lambda(z^{n+1}),\\
 |F_{AB}(z)|&\le (|z|/2)^n(f^\lambda/n!)
                 \exp[C(|z|\sqrt{n+1}+|z|^2)],\\
 |F_{AB}(\tau)|&\le(\tau/2)^n(f^\lambda/n!)e^{\tau^2/8}
                     \quad(\tau\ge0),\qquad
 \sum_{|\lambda|=n}(f^\lambda)^2=n!.
 \end{split}                                                     \tag{R3}
$$
To verify these facts, let $U,D$ add and remove a box with unit matrix elements. On the unrestricted graph $DU-UD=I$. For distinct diagrams of equal area the common predecessor and successor, when present, are their intersection and union. On the diagonal there is one extra addable corner. Thus $D U^m\phi=m U^{m-1}\phi$, which gives the sum of squares and the formal power series identity
$$
 e^{s(U+D)}\phi=e^{s^2/2}e^{sU}\phi .
$$
In the evolution with $H=(\deg-U-D)/2$, expand by off-diagonal moves, keeping the diagonal part exact. With $n+2l$ moves, the ordered time simplex and the last identity bound the contribution by
$$
 (|z|/2)^n(f^\lambda/n!)\frac{(|z|^2/8)^l}{l!}
 \exp\!\left[|\operatorname{Im}z|(1/2+\sqrt{2(n+2l)})\right].
$$
Indeed the degree at area $m$ is at most $1+2\sqrt{2m}$ by counting distinct positive row lengths. The shortest paths give the first Taylor coefficient. Sum the bound, using $2|z|\sqrt l\le l+|z|^2$ for complex times. The same bounds hold on finite chains by dropping unavailable paths. Every path of bounded length eventually fits in a sufficiently large chain. These summable bounds prove compact convergence for individual amplitudes and norm convergence of the state at each real time.

## 2. Rank of the two halves at every positive time

If the Schmidt rank were finite at $\tau>0$, only finitely many transfer sectors $|A|=|B|$ could have nonzero weight, since they are orthogonal on both sides. Suppose the largest such value were $q$. For $m>q$ let $F_m$ be the amplitude of the square diagram of side $m$. A diagram with transfer at most $q$ cannot contain the box $(q+1,q+1)$, so it is at least $(m-q)^2$ moves from this square. The Taylor derivatives of $F_m$ at $\tau$ therefore vanish through order $(m-q)^2-1$. Indeed the $k$-th derivative pairs the state with $H^k$ applied to the square, up to phase. This follows first in a finite box and then by (R3) and local stabilization of the test vector.

Normalize $F_m(z)$ by dividing by its first nonzero Taylor monomial at zero. The resulting entire function is one at zero, and (R3) bounds its log modulus on $|z|\le 2\tau$ by $C_\tau(m+1)$. Jensen's formula bounds the multiplicity of a zero at $\tau$ by $C_\tau(m+1)/\log 2$. This contradicts the required quadratic multiplicity for large $m$.

## 3. The leading minors and full rank on finite regions

On a box of $2l$ sites numbered from $1$ to $2l$ with the first $l$ sites initially filled, let $1\le y_1<\cdots<y_l\le2l$ be the final occupied positions. The shortest path coefficient is
$$
 \frac{f^\lambda}{n!}=\det[G_{y_i,j}]_{i,j=1}^l,\qquad
 G_{y,j}=\frac1{(y-j)!},                                      \tag{R4}
$$
where the entry is zero for negative factorial argument. To see this, count unrestricted rightward walks of $l$ particles, with one move at each step, antisymmetrizing over the initial labels. At the first collision the two incoming histories can be interchanged, cancelling the terms with collisions. Only the ordered start can reach the ordered end without a collision. Shortest paths in a box containing the diagram are the same as on the infinite chain. Multiplying row $y$ by $(y-1)!$ yields falling factorials of degrees $0,\ldots,l-1$ in $y-1$. Each $l$-row determinant of $G$ is therefore a positive Vandermonde divided by $\prod_i(y_i-1)!$.

Take $l=2M$ and use the central $2M$ sites of this box as a region $I$, with the other $2M$ sites denoted by $J$. Outside the box fix the wall configuration when selecting amplitudes. For any $k$, form the square amplitude matrix with rows indexed by $k$ occupied sites in $I$ and columns by $l-k$ occupied sites in $J$. In every determinant product, the total lowest power of $z$ is the same since the displacement is the sum of occupied positions minus the initial sum. Its coefficient, apart from a common factor, is the determinant of the matrix of minors in (R4).

Both $G_I$ and $G_J$ are invertible. Stack the selected rows from $I$ before those from $J$ in each minor. This changes the sign by $(-1)^{k\,\#\{\text{selected sites of }J\text{ left of }I\}}$, a column sign. Right multiplication by $G_J^{-1}$ now leaves selected rows of $G_I G_J^{-1}$ and selected rows of the identity. Expansion along the latter gives, up to complementing and signing columns, the matrix of the exterior power $\bigwedge^k(G_I G_J^{-1})$ with a common nonzero factor. This matrix is invertible, including the cases $k=0,l$. Thus the analytic amplitude determinant in every sector has a nonzero leading coefficient.

The union of these sector matrices, with exterior spins outside the box fixed, witnesses full row rank of the amplitude map for $I$ except at isolated zeros of finitely many nonzero entire functions. Consequently $\rho_I$ is positive definite there. Tracing out part of a positive definite finite-dimensional state preserves positive definiteness. Each prescribed finite set is contained in one such $I$. Taking the union over $M$ proves the simultaneous assertion.

We will need a second version of (R4). For $|A|=|B|$, define $C_{ab}=1/(1+a+b)$ on nonnegative indices. Then
$$
 \frac{f^\lambda}{n!}
  =\frac{\det C_{A,B}}{\prod_{a\in A} a!\,\prod_{b\in B}b!}.       \tag{R5}
$$
Indeed, in the Vandermonde ratio in (R4), replace the initial positions $l-b$ by $l+1+a$. The new Vandermonde divided by the old, including the factorial factors, gives
$$
 \frac{\prod_{a<a'}(a'-a)\prod_{b<b'}(b'-b)}
      {\prod_{a,b}(1+a+b)\prod_a a!\prod_b b!}.
$$
This is (R5) by the Cauchy determinant formula, or by clearing the denominators and comparing the alternating factors.

## 4. A uniform upper bound on the small-order entropy

For $c>0$ write $F(\tau)=D G D$ with $D_{AA}=e^{-c w_A}$. By (R3)
$$
 \|G\|_{\mathrm{HS}}^2
   \le \exp\big[\tau^2(1+e^{2c})/4\big].
$$
If $s_j$ are the singular values of $F$ in descending order and $d_j$ the decreasing entries of $D$, exterior powers give $\prod_{j=1}^k s_j\le\|G\|^k\prod_{j=1}^k d_j^2$. Hence $\sum_j s_j^{2\alpha}\le\|G\|^{2\alpha}\sum_j d_j^{4\alpha}$. For example, take logs of the product inequalities and maximize the first $k$ partial sums after subtracting a threshold $v$ from each entry. This compares the sums of positive parts above $v$. Integrate against $(2\alpha)^2 e^{2\alpha v}\,dv$ to obtain the power sums.

Thus, for $0<\alpha<1$,
$$
 (1-\alpha)S_\alpha(\tau)
 \le \sum_{j\ge0}\log(1+e^{-4\alpha c(j+1/2)})
        +\frac{\alpha \tau^2}{4}(1+e^{2c}).                        \tag{R6}
$$
The product underlying this sum runs over all finite subsets of the half-line. In particular all these entropies are finite. The remaining positive orders follow by monotonicity in the order.

Set $L=\log(1/(\alpha T))$, $\beta=4\alpha L$, and let $c=L-\log L$ for large $L$. Uniformly over $0\le\tau\le bT$ with fixed $b$, the last term of (R6) times $\beta$ tends to zero. Since $\beta\to0$ and $4\alpha c/\beta\to1$, the sum times $\beta$ converges to
$$
 I=\int_0^\infty\log(1+e^{-u})\,du=\frac{\pi^2}{12},
$$
by the midpoint sums and the alternating reciprocal-square series. This proves the uniform upper estimate $\beta S_\alpha\le I+o(1)$.

## 5. A lower bound from many small singular values

Fix $R>0$ and put $M=\lfloor R/\beta\rfloor$. Let $d_w$ count subsets of $\{0,\ldots,M-1\}$ with $w_A=w$. Take a weight $w$ maximizing $d_w e^{-\beta w}$ and denote that family by $\mathcal I$, of size $d=d_w$. There are at most $M^2+1$ distinct weights. Thus
$$
 \log d-\beta w
 \ge \sum_{j=0}^{M-1}\log(1+e^{-\beta(j+1/2)})-\log(M^2+1).          \tag{R7}
$$
Compress $F$ to the same family on both sides. Every potentially nonzero entry has $n=2w$. Normalize it by
$$
 A_{AB}(z)=F_{AB}(z)\frac{\prod_{a\in A}a!\,\prod_{b\in B}b!}
                                    {(iz/2)^{2w}},\qquad A,B\in\mathcal I .
$$
This is an entire matrix. At zero, each cardinality block is a principal compression of an exterior power of the $M$ by $M$ Hilbert matrix $C$ in (R5). This matrix is positive definite by the Gram representation with monomials on $[0,1]$, and has least eigenvalue at least $e^{-C_1 M}$ for an absolute constant $C_1$. One elementary verification solves $Cv=e_k$ by writing
$$
 \sum_{j=0}^{M-1}\frac{v_j}{s+j+1}
 =\frac{\prod_j(k+j+1)}{\prod_j(s+j+1)}
    \prod_{l\ne k}\frac{s-l}{k-l}.
$$
Residues at $s=-j-1$ have modulus bounded by $(2M)^{2M-1}/[k!(M-1-k)!j!(M-1-j)!]\le e^{C_2 M}$ by the factorial bounds. This controls the inverse norm. All the exterior powers used have least eigenvalue at least $e^{-C_1 M^2}$. It follows that $\det A(0)\ge e^{-C_1 dM^2}$.

By (R3) and (R5), $|A_{AB}(z)|\le\exp[C_3(M^2+|z|^2)]$, since each corresponding Hilbert minor is at most one in modulus by the Gram representation and Hadamard's inequality. As $d\le2^M$, the entire function
$$
 g(z)=\det A(z)/\det A(0)
$$
satisfies $g(0)=1$ and $\log|g(z)|\le C_4 d(M^2+|z|^2)$.

We record an elementary real-interval estimate. If an entire $g$ with $g(0)=1$ has $\log|g(z)|\le H$ on $|z|\le4bT$, with $H\ge1$, then
$$
 \frac1b\int_0^b
 \exp\left(\frac{c_0\log^-|g(Tu)|}{H}\right)\,du\le C_0,\qquad
 \log^- r=\max(0,-\log r).                                      \tag{R8}
$$
Here $b>0$ and $c_0,C_0$ are absolute. Rescale the disk to radius four. By Jensen's formula there are at most $H/\log(4/3)$ zeros in radius three, with multiplicity. Choose a circle of radius $r\in(2,3)$ avoiding zeros and divide out the zeros inside it by the factors $r(z-a)/(r^2-\bar a z)$. The zero-free quotient has log modulus at most $H$ and at least zero at the origin. Harnack's inequality for $H$ minus its log modulus bounds the log modulus below by $-2H$ on radius one. There each removed factor has modulus at least $|z-a|/4$. If there are $k>0$ factors, convexity of the exponential bounds the integrand on $[0,1]$ by a constant times the average of $(4/|u-a|)^{c_0 k/H}$. Choose $c_0$ so that $c_0 k/H\le1/2$. Each integral is bounded uniformly, proving (R8). The case without zeros follows directly from the harmonic bound.

The modulus of the chosen minor of $F$ is at most the product of its first $d$ singular values. The arithmetic-geometric mean inequality and the normalization of $A$ therefore give, for $u>0$,
$$
 \begin{split}
 (1-\alpha)S_\alpha(Tu)
 &\ge \log d+\frac{2\alpha}{d}\log|\det F_{\mathcal I,\mathcal I}(Tu)|\\
 &\ge \log d-4\alpha w\log\!\left(\frac{2M}{Tu}\right)
       -C_5\alpha M^2-\frac{2\alpha}{d}\log^-|g(Tu)|.               \tag{R9}
 \end{split}
$$
We used $\prod_{a\in A}a!\le M^{w}$ and the bound on $\det A(0)$. In (R8) we can take $H=C_b d(M^2+T^2+1)$. In particular the average over $[a,b]$ of the last cost in (R9) is at most $C_{a,b}\alpha(M^2+T^2+1)$.

For fixed $R$ one has $M/T\to\infty$ and $\log(2M/T)=L-\log L+O_R(1)$. Since $w\le M^2/2$, replacing $4\alpha w\log(2M/(Tu))$ by $\beta w$ costs $o(1/\beta)$ in interval average, including at $a=0$ by integrability of $|\log u|$. Also $\beta\alpha(M^2+T^2+1)\to0$. Equations (R7)–(R9) give
$$
 \liminf \frac1{b-a}\int_a^b\beta S_\alpha(Tu)\,du
 \ge \int_0^R \log(1+e^{-v})\,dv .
$$
Send $R$ to infinity. The uniform upper estimate from (R6) now gives convergence in $L^1$ to $I$, proving (R2).

## 6. Almost every fixed time

Take $T=1$, $\alpha_j=e^{-\sqrt j}$, $L_j=\sqrt j$ and fixed positive integer $R,b$. For the functions $g_j$ constructed above, (R8) shows that on $[0,b]$ the exceptional sets where
$$
 \log^- |g_j(u)|> C_b d_j(M_j^2+2)\,j^{1/4}
$$
have summable lengths. Here $d_j$ denotes the size of the chosen family at step $j$. By Borel–Cantelli, outside a null set the final error of (R9), multiplied by $\beta_j$, is eventually $O_{b,R}(j^{1/4}/L_j)=o(1)$. All other errors above vanish pointwise at fixed $u>0$. Use countably many $R,b$ to obtain $\beta_j S_{\alpha_j}(u)\to I$ for almost every $u>0$. Since $\beta_{j+1}/\beta_j\to1$ and Rényi entropy is nonincreasing in its order, consecutive terms squeeze the limit for every $\alpha\downarrow0$ at these same times. This proves (R1).
