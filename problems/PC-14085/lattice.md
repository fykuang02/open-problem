# Lattice estimates and the rational theorem

Part of the [proof of PC-14085](solution.md). We use $\|\cdot\|$ for operator norm and $\|\cdot\|_1,\|\cdot\|_2$ for trace and Hilbert–Schmidt norms. All bounds are for $T\ge1$, uniformly in sufficiently large $n$ at each $T$.

## 1. Difference estimates

The orthonormal basis for the geometric reference grid in (5), after absorbing square roots of its masses including the exponential, gives an isometry into $\ell^2(\mathbb N_0)$ with range
$$
 V=\{ f_m=r^m p(m):\deg p<n \},\quad r=e^{-h\eta},\quad m=j-1.
$$
Here and below $p$ can be complex. The backward shift $Bf_m=f_{m+1}$ preserves $V$ and has only the eigenvalue $r$ there. Set $X=B-I$, $D=B-rI$ and $W=n h\eta=hT$. Write $P$ for orthogonal projection onto $V$. We have
$$
 \|X|_V\|_2^2\le2n(1-r)\le2W,\qquad
 \|X^2|_V\|_1\le2W.
 \tag{6}
$$
The first inequality follows by tracing $I+B^*B-B-B^*$ on $V$. The second uses invariance and Cauchy–Schwarz for singular values.

For each integer $l\ge1$,
$$
 \sum_{m\ge0}(m+1)\cdots(m+l)|(D^l f)_m|^2
 \le [n(1-r^2)]^l\|f\|^2,\quad f\in V.
 \tag{7}
$$
Indeed $D^l$ sends $r^m p(m)$ to $r^{m+l}$ times the $l$-th forward difference of $p$. Multiplication by the rising product restores the degree, and its zeros at $-1,\ldots,-l$ eliminate boundary terms when applying $(D^*)^l$. The resulting positive operator preserves the degree filtration and has diagonal $j(j-1)\cdots(j-l+1)(1-r^2)^l$ at degree $j$, zero for $j<l$. This proves (7). In particular the case $l=1$ gives the tridiagonal operator used in the irrational proof.

Write $\chi$ for restriction to $m\ge M$ with $M\ge1$, and put $\lambda=1-r+\sqrt{2W/M}$. Binomial expansion of $X=D-(1-r)I$ gives
$$
 \|\chi X^l|_V\|\le\lambda^l\quad(l\ge1),\qquad
 \|\chi X^l|_V\|_1\le2W\lambda^{l-2}\quad(l\ge2).
 \tag{8}
$$
For the second estimate factor off $X^2|_V$ on the right. We can make $\lambda$ as small as needed by taking $M/W$ sufficiently large and then $n$ sufficiently large.

## 2. Tails of two sampling grids

Let $F_m:V\to\mathbb C$ denote evaluation at $m$, with $f(x)=r^x p(x)$ also defined off the integers. Put $L_m=F_m^*F_m$ and write $\nabla$ for the forward difference of a sequence. For bounded real displacements $a_m$ and bounded complex coefficients $b_m$ define
$$
 J=\sum_{m\ge M}\left(b_m F_{m+a_m}^*F_{m+a_m}-L_m\right).
$$
Suppose $b_m-1$ and $b_m a_m$ are periodic, with the first of mean zero. Then for small enough $\lambda$,
$$
 \|J\|\le C\lambda,\qquad \|J\|_1\le C W.
 \tag{9}
$$
Constants may depend on bounds and periods. We will also use the undisplaced estimate on the entire half-line
$$
 \left\|\sum_{m\ge0}u_m L_m\right\|_1\le C_u (1+W)
 \tag{10}
$$
also valid at $0<T<1$, when $u_m$ is a single nonconstant unit-modulus exponential or a mean-zero periodic sequence.

Here are details. Newton expansion gives
$$
 F_{m+a_m}=F_m+a_m\nabla F_m+
 \sum_{l\ge2}{a_m\choose l}F_m X^l.
$$
For a fixed real exponent the binomial series for $B^{a}$ on $V$ converges since the spectrum of $X$ is $\{r-1\}$. It translates the argument by $a$: the nilpotent polynomial difference gives the finite Newton interpolation formula after factoring out $r^a$. This identity can be used separately at each row. The binomial coefficients grow at most polynomially in $l$ uniformly for bounded $a_m$. By (8) the last sum as an operator to the tail has norm $O(\lambda^2)$ and trace norm $O(W)$. In the Gram product every term containing this remainder, and the product quadratic in $\nabla F$, have the same bounds by (6)–(8). The linear term uses
$$
 F_m^*\nabla F_m+(\nabla F_m)^*F_m
 =\nabla L_m-(\nabla F_m)^*\nabla F_m .
$$
Thus it suffices to sum $(b_m-1)L_m$ and $b_m a_m\nabla L_m$.

A zero-mean periodic sequence has bounded periodic first and second discrete primitives (choose each primitive to have zero mean). The same holds for a nonconstant exponential by division by its difference multiplier. Sum by parts twice against $L_m$ or once against $\nabla L_m$. A constant times $\nabla L_m$ telescopes. The remaining sums have bounded coefficients times $\nabla^2 L_m$, with boundary terms involving only $L_m,\nabla L_m$ at the first two rows. Explicitly, for $u_m=v_m-v_{m-1}$ one gets $-v_{M-1}L_M-\sum_{m\ge M}v_m\nabla L_m$. The boundary row satisfies $\|F_m\|^2\le2\lambda$ on the tail by telescoping $|f_m|^2$ to infinity and applying Cauchy–Schwarz. To bound the remaining sums, expand
$$
 \nabla^2L_m=(\nabla^2 F_m)^*F_{m+2}
   +2(\nabla F_m)^*(\nabla F_{m+1})+F_m^*\nabla^2 F_m.
$$
With any bounded scalar multiplier the sum has norm $O(\lambda^2)$ and trace norm $O(W)$, by factoring the three products as operators through the tail and using (6)–(8). This proves (9). For (10) use the identical summation on the full grid with (6), the contraction bound on $B$ and unit boundary bounds. No small operator norm is required in (10).

## 3. Positive rational grid

For $\alpha=p/q$, enumerate the positive integers not divisible by $q$ as $x_j$. With $h=q/(q-1)$,
$$
 x_{(q-1)l+s}=ql+s=h((q-1)l+s)-s/(q-1),\qquad 1\le s\le q-1 .
$$
Let $D_S$ denote their determinant with constant mass $h$. Compare it to reference grids $y_j=hj+c$ for $c=-1,0$. Choose $M$ a multiple of $q-1$ of order $C_q W$, sufficiently large for (9) to have norm below $1/2$ for both choices. A hybrid grid uses $y_j$ for $j\le M$ and $x_j$ thereafter. Both hybrids are strictly increasing, including at the splice since $x_{M+1}=hM+1$. In the orthonormal basis for the corresponding $y$ grid, the hybrid Gram matrix is $I+J$ with $b_m=1$ and $a_m=(x_{m+1}-y_{m+1})/h$. By (9) its log determinant is $O_q(T)$ relative to the reference, since $|\log(1+s)|\le2|s|$ for real $|s|\le1/2$.

To compare a hybrid with $S$ itself use Cauchy–Binet, summing the nonnegative products of masses, exponentials and squared Vandermonde determinants over increasing tuples of indices. The exponential changes in log by at most $2\eta n$. For the selected head indices $I\subseteq\{1,\ldots,M\}$ put $\delta_j=x_j-hj$. The log of each head-head distance ratio is
$$
 \log\frac{x_j-x_i}{h(j-i)}
 =\frac{\delta_j-\delta_i}{h(j-i)}+O_q((j-i)^{-2})\qquad(i<j).
$$
The remainder sums to $O_q(M)$. The first terms sum to $h^{-1}\sum_{j\in I}\delta_j\sum_{i\in I,\,i\ne j}1/(j-i)$, also $O_q(M)$ by Cauchy–Schwarz. Indeed convolution on the integers with $1/k$ (zero at the origin) has $\ell^2$ norm at most $\pi$ by Parseval: its Fourier series is the sawtooth $i(\pi-\theta)$ on $0<\theta<2\pi$ with the positive-exponent convention, as follows directly by integrating for the Fourier coefficients.

For head-tail pairs, moving the head to $hj-1\le x_j$ can only increase the distance and moving it to $hj\ge x_j$ can only decrease it. Thus the former hybrid gives an upper bound for $D_S$ and the latter a lower bound up to the stated exponential factors. This one-sided comparison avoids summing an absolute harmonic series over the infinite tail. The two reference determinants differ only by $e^{2T}$ by (5).

## 4. Complex weights on the surviving sites

Relative to constant mass $h$ the multiplier is $b_m=(1-\omega^{x_{m+1}})/h$, periodic of mean one with real part bounded below by a positive constant depending on $q$. In the same reference basis ($c=0$) let $G$ be the full positive Gram matrix on $S$ and $C$ the complex one. Both are $I$ plus a matrix of rank at most $2M$ and a tail of trace norm $O_q(T)$ and norm below $1/2$ by (9), increasing $M$ as necessary.

The relative matrix $A=G^{-1/2}CG^{-1/2}$ is a compression of the diagonal multiplier on $S$. Hence $\|A\|\le\sup|b_m|$ and $\operatorname{Re}A\ge c_q I$. On the spectral subspace of $G$ with eigenvalues at least $1/2$, compression of $A-I$ is the sum of a rank $O(M)$ matrix and a matrix of trace norm $O_q(T)$ and bounded norm. The low-rank part has bounded norm too by subtraction. The omitted spectral subspace has dimension at most $2M$ by the rank bound for $G-I$ after removing the tail. Restoring its rows and columns adds rank $O(M)$ and bounded norm. Therefore $\|A-I\|_1=O_q(T)$. Along $(1-u)I+uA$ the inverse norm is uniformly bounded for $0\le u\le1$. Integration of the derivative of the log modulus of the determinant now gives $|\log|\det A||=O_q(T)$.

Combining with (5) and taking $n\to\infty$ at fixed $T$, the logarithm from the hyperbolic sines is $-(h^2-1)T^2/6$. All remaining terms cost $O_q(T)$. This proves (1).
