# Exact exponential rate along a lattice axis

Use the notation of [the main theorem](theorem.md). For each fixed $0<\beta<\infty$ put
$$
 C_n=\langle\sigma_{(0,0)}\sigma_{(n,0)}\rangle,\qquad
 \mu_\beta=-\log|x|,\qquad x=-\tanh(\beta/2).
$$
We prove
$$
 \limsup_{n\to\infty}|C_n|^{1/n}=|x|,\qquad
 \mu_\beta<2a_\beta.                                             \tag{A1}
$$
This formulation allows oscillations and cancellations. The proof uses only the finite identities [(4)](signs.md), [(6)](solution.md), [(12) and the common periodic limit](periodic.md). It does not require a spin form factor or a Toeplitz asymptotic theorem.

## 1. Reduction of a straight path to a scalar determinant

Write $K(z,w)$ for the six-by-six symbol in (6), $D=\det K$, and $J=\operatorname{adj}K$, so $J_{ij}$ is the cofactor obtained by **deleting row $j$ and column $i$**, including its sign. Indices start at zero. Integrals in $z,w$ below use normalized angular measure on the unit circle. We use the Fourier vectors $z^j w^k$ at sites $(j,k)$, so an inverse kernel from column $(j',k')$ to row $(j,k)$ has multiplier $z^{j-j'}w^{k-k'}J/D$.

Take the straight path of $n$ horizontal edges, keeping $n$ fixed while taking the periodic limit. Denote its paired legs by
$$
 a_j=((j,0),0),\qquad b_j=((j+1,0),3),\qquad 0\le j<n .
$$
The edge substitution in [the local ratio](periodic.md) contributes $x^n$ and adds $\delta=x-x^{-1}$ to each matrix entry $(a_j,b_j)$, with the opposite change in the transposed entry. We evaluate (12) with the limiting inverse kernel. The two same-leg blocks vanish. Indeed expansion of the cofactors gives
$$
 J_{00}=-J_{33}=x(1-x^2)(1+z)\frac{w^2-z}{wz}.
$$
Replacing $w$ by $z/w$ preserves $D$ and angular measure and negates this expression. The remaining block, with rows $a_j$ and columns $b_k$, is
$$
 G_{jk}=\iint z^{j-k-1}\frac{J_{03}(z,w)}{D(z,w;x)}.
$$
Order the $a$ legs first and then the $b$ legs. In (12) the perturbation selects the same subset $I$ in both lists. For $p=|I|$, the Pfaffian of a skew block matrix with zero diagonal blocks and upper right block $H$ of order $p$ is $(-1)^{p(p-1)/2}\det H$, by grouping the matched pairs. The two such signs cancel in (12). Hence
$$
 C_n=x^n\sum_I(-\delta)^{|I|}\det G_{I,I}
     =\det\big(x\,\mathrm{Id}_n+(1-x^2)G\big).                   \tag{A2}
$$

For a Laurent series $f(z)=\sum_\ell f_\ell z^\ell$ let $T_n(f)=(f_{j-k})_{0\le j,k<n}$. The matrix on the right of (A2) is the **transpose** of $T_n(f)$ for
$$
 f(z)=\int\frac{xD+(1-x^2)z^{-1}J_{03}}{D}\,d\mu(w),
 \qquad d\mu(e^{i\theta})=\frac{d\theta}{2\pi}.
$$
Define
$$
 p(z)=1-\frac{2x(1+x^2)}{(1-x)^2}z+x^2z^2,\qquad
 d(z)=(1+x^2)^3+8x^3+c(z+z^{-1}),\qquad c=-x(1-x^2)^2.
$$
The following polynomial identities fix the sign and normalization of the symbol.
$$
 \begin{aligned}
 xD+(1-x^2)z^{-1}J_{03}&=-(1-x^2)^2z^{-1}p(z),\\
 D&=d(z)+c(1+z^{-1})w+c(1+z)/w,\\
 d(z)^2-4c^2(2+z+z^{-1})&=(1-x^2)^4 p(z)p(z^{-1}).
 \end{aligned}                                                   \tag{A3}
$$
For the first identity, deleting row 3 and column 0 gives the signed minor
$$
 J_{03}=(1+x)\left[
 x^2(1-x)(1+z)(w+z/w)
 +(x^4-x^3+3x^2+x)z-x^3+x^2+x-1
 \right]
$$
and substitution cancels all $w$ terms in the numerator. The other two identities follow by expanding (6).

Since $D>0$, $d(z)>2c|1+z|$. Rotating $w$ and using the tangent half-angle substitution gives
$$
 \int D^{-1}\,d\mu(w)=\big(d(z)^2-4c^2|1+z|^2\big)^{-1/2}.
$$
The discriminant of $p$ is $16x^3(1-x+x^2)/(1-x)^4<0$. Its two simple conjugate roots have modulus $1/|x|$ by their product. Choose $h(z)=\sqrt{p(z)}$ analytic in $|z|<1/|x|$ with $h(0)=1$. Its Taylor coefficients are real, so $h(z)h(1/z)=|p(z)|$ on the unit circle. Inserting (A3) yields
$$
 C_n=\det T_n(-z^{-1}g),\qquad
 g(z)=h(z)/h(1/z),\qquad |g(z)|=1\quad (|z|=1).                \tag{A4}
$$

## 2. Uniform inverse bounds for the unshifted matrices

Let $T(g)=(g_{j-k})_{j,k\ge0}$ act on $\ell^2(\mathbb N_0)$. All coefficients of $g$ decay exponentially by analyticity in the annulus $|x|<|z|<1/|x|$. Direct multiplication gives
$$
 T(g)=T(1/h(1/z))T(h(z)).
$$
The first symbol has only nonpositive powers, so no negative intermediate indices are needed in the convolution. Both triangular matrices have bounded inverses obtained by reciprocating their symbols. The reflected symbol $g(1/z)$ has the same property with $h$ replaced by $1/h$.

We show that the smallest singular values of $T_n(g)$ are bounded below by a fixed $\eta>0$ for all sufficiently large $n$. Otherwise there are unit vectors $y_n$ along a subsequence tending to infinite size with $\|T_n(g)y_n\|\to0$. Pass to a further subsequence along which each coordinate measured from either end has a limit. Both limiting half-line vectors have norm at most one. Testing output coordinates at each end shows that the left vector belongs to the kernel of $T(g)$ and the right vector to the kernel of $T(g(1/z))$. Indeed the tail in each fixed row is bounded by its $\ell^2$ tail norm, uniformly in $n$. Thus both vectors vanish.

Extend $y_n$ by zeros to $\mathbb Z$. The full Laurent convolution by $g$ is unitary by Fourier transformation. Its output outside $[0,n-1]$ tends to zero in norm. To see this, first truncate the convolution to $|\ell|\le K$. The output there depends only on the first and last $K$ input coordinates, all tending to zero. The discarded operator has norm at most $\sum_{|\ell|>K}|g_\ell|$, arbitrarily small for large $K$. The output inside the interval tends to zero by assumption, contradicting unitarity.

The singular values $s_j$ of $T_n(g)$ are at most one. Counting the squared entries lost from each column of the full convolution gives
$$
 \sum_j(1-s_j^2)=\sum_{\ell\in\mathbb Z}\min(n,|\ell|)|g_\ell|^2
 \le\sum_\ell|\ell|\,|g_\ell|^2<\infty.
$$
For $\eta\le s\le1$ one has $-\log s\le (1-s^2)/(2\eta^2)$. Consequently for some $d_*>0$ and all sufficiently large $n$,
$$
 d_*\le|\det T_n(g)|\le1,\qquad \|T_n(g)^{-1}\|\le\eta^{-1}.     \tag{A5}
$$

## 3. The corner entry and the radius of convergence

Removing row zero and column $n$ of $T_{n+1}(g)$ gives $T_n(z^{-1}g)$. The cofactor sign $(-1)^n$ accounts for the minus sign in (A4). For all sufficiently large $n$ put
$$
 v_n=T_{n+1}(g)^{-1}e_0,\qquad b_n=(v_n)_n.
$$
Here $e_0$ is the first coordinate vector. By the inverse formula,
$$
 C_n=\det T_{n+1}(g)\,b_n.
$$
Thus (A5) reduces the desired root limsup to that of $|b_n|$.

From the triangular factorization the generating series of $v=T(g)^{-1}e_0$ is $1/h(z)$. Its radius of convergence is exactly $1/|x|$, since its square is $1/p(z)$ with poles at both roots. Let $\Pi_n$ project onto coordinates $0,\ldots,n$, and extend finite vectors by zero. The residual of $\Pi_n v$ in the finite equation has norm at most $\|(1-\Pi_n)v\|$, since $T(g)$ is a contraction. Hence
$$
 \|v_n-\Pi_n v\|\le\eta^{-1}\|(1-\Pi_n)v\|.
$$
This proves $v_n\to v$. For every $|x|<r<1$ the tail norm and $|(v)_n|$ are $O_r(r^n)$ by the Taylor coefficient bound for $1/h$. Hence $|b_n|=O_r(r^n)$ as well, giving $\limsup |b_n|^{1/n}\le |x|$.

For the reverse inequality let $c_n$ be the last column of $T_{n+1}(g)$ with its last entry removed. Subtract the first $n$ equations for $v_n$ and $v_{n-1}$. This gives
$$
 v_n-v_{n-1}=b_n\binom{-T_n(g)^{-1}c_n}{1},\qquad \|c_n\|\le1
$$
on the first $n+1$ coordinates. If $\limsup |b_n|^{1/n}<|x|$, choose $0<r<|x|$ above this limsup. Then the differences have norm $O(r^n)$ by (A5). Summing them from $n=k$ to infinity gives $|(v)_k|=O(r^k)$ for the $k$-th coordinate of $v$, because $v_{k-1}$ is zero there. This contradicts the exact radius of $1/h$. The first assertion of (A1) follows.

Finally let $y=\cosh\mu_\beta$. Substituting $|x|=e^{-\mu_\beta}$ into $m^2$ in [the main theorem](theorem.md) gives
$$
 m^2=\frac{(y-1)(1+2y)}{y+1}>\frac{y-1}{2}=\sinh^2(\mu_\beta/2).
$$
Both branches of (15) satisfy $a_\beta\ge\operatorname{arsinh}m$, since $(5+m^2)^2-16(1+m^2)=(m^2-3)^2$. This gives the second assertion of (A1).

## 4. The leading Laurent coefficient and its amplitude

For every $|x|<r<1$ we have the more precise formula
$$
 C_n=E\,[z^n]\frac{1}{h(z)h(1/z)}+O_r(r^{2n}),\qquad
 E=\lim_{n\to\infty}\det T_n(g)>0.                               \tag{A6}
$$
Here $[z^n]$ takes the Laurent coefficient on the unit circle. The error is absolute, so the estimate also applies when the displayed coefficient is small.

Write $d_j=[z^j]\,h(z)^{-1}$ for $j\ge0$. Thus $v=(d_j)_{j\ge0}$ and $d_0=1$. Section 3 gives $\|v_n-v\|=O_r(r^n)$ with zero extension. The exact correction to truncation is
$$
 v_n-\Pi_n v=T_{n+1}(g)^{-1}\Pi_n T(g)(1-\Pi_n)v.
$$
Let $J_n$ reverse coordinates $0,\ldots,n$. Since $J_n T_{n+1}(g)J_n=T_{n+1}(g)^T$, the last row of $T_{n+1}(g)^{-1}$ is $v_n^T J_n$. Taking the last component gives
$$
 b_n=d_n+\sum_{j=0}^n (v_n)_j\sum_{k\ge1}g_{-j-k}d_{n+k}.
$$
The matrix $(g_{-j-k})_{j\ge0,k\ge1}$ has norm at most one, being the restriction of the full Laurent convolution to output sites $-j$ and input sites $k$. The vector $(d_{n+k})_{k\ge1}$ has norm $O_r(r^n)$. Replacing the zero-extended $v_n$ by $v$ in this bilinear expression therefore costs $O_r(r^{2n})$. Absolute convergence and $g(z)/h(z)=1/h(1/z)$ give
$$
 \sum_{j\ge0} d_j g_{-j-k}=[z^{-k}]\frac{g(z)}{h(z)}=d_k.
$$
Including $k=0$ accounts for the first term $d_n$, and we obtain
$$
 b_n=\sum_{k\ge0}d_kd_{n+k}+O_r(r^{2n})
     =[z^n]\frac{1}{h(z)h(1/z)}+O_r(r^{2n}).                    \tag{A7}
$$

Put $\Delta_n=\det T_n(g)$. The first component of $v_n$ satisfies
$$
 \Delta_n/\Delta_{n+1}=(v_n)_0=1+O_r(r^n).
$$
Since $|\Delta_{n+1}|\le1$, the successive differences are summable, with $\Delta_n=E+O_r(r^n)$ for some real $E$. The lower bound in (A5) gives $|E|\ge d_*$. To determine the sign, vary the coupling $y$ from $x$ to zero in the definition of $g$, obtaining $g_y$ with $g_0=1$. On the unit circle $g_y=p_y/|p_y|$ where $p_y$ is the polynomial in Section 1 with $x$ replaced by $y$. This family is real in its Laurent coefficients and continuous in the uniform norm. The eventual invertibility in Section 2 is uniform on this segment. Indeed, at each $y$ its positive lower singular value bound for all sufficiently large sizes persists with half that bound in a neighborhood, since
$$
 \|T_n(g_{y'})-T_n(g_y)\|\le\|g_{y'}-g_y\|_\infty.
$$
A finite subcover suffices. Thus for every sufficiently large $n$, the real determinant stays nonzero along the segment and equals one at zero coupling. It follows that $E>0$. Finally $C_n=\Delta_{n+1}b_n$ and $b_n=O_r(r^n)$, so the determinant error contributes only $O_r(r^{2n})$ in (A6).
