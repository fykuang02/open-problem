# PC-10890 · Cancellation and the leading pair harmonics in all orthogonal sine cumulants

**Partial answer to [the large-distance question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010890/).** I obtain the following pointwise formula for $\beta=1$ at every order $k\ge3$. For distinct fixed real numbers $u_1,\ldots,u_k$ let $U$ be their set. As $R\to\infty$,
$$
 \begin{aligned}
 \rho^{(k)}_{1,T}(Ru_1,\ldots,Ru_k)
 ={}&\frac{(-1)^{k-1}(-i)^k\,2^{k-4}}{(\pi R)^{k+2}}
 \sum_{\substack{a,b\in U\\a\ne b}}
 \frac{(a-b)^{k-6}e^{2\pi i R(a-b)}}
 {\prod_{v\in U\setminus\{a,b\}}(a-v)(v-b)}
 +O_U(R^{-k-3}).
 \end{aligned} \tag{1}
$$
The sum is over ordered pairs. Opposite orientations give conjugate contributions after including the prefactor. There is no constant harmonic. The pair at the extreme separation is unique in either orientation and has nonzero coefficient. Thus the displayed power is sharp in the limsup sense, allowing oscillatory zeros. More generally take $R=1$ with the actual locations in $U$ and replace the error by $O_k(d^{-k-3})$, where $d$ is their minimum separation tending to infinity. That absolute error need not be relatively small for disparate separations.

[Assiotis, Theorem 1.1](https://arxiv.org/pdf/2610.13484#page=3) treats pairs for all $\beta$. The orthogonal process already has an explicit Pfaffian kernel. The contribution here is the cancellation of its first two candidate powers, elimination of the nonoscillating term at the next power, and evaluation of every surviving coefficient. This does not settle general $\beta$ or a transition as $\beta$ varies.

## 1. Cycle expansion

Use the [orthogonal sine kernel of Bufetov, Nikitin and Qiu, (1.8)](https://arxiv.org/pdf/1810.09223#page=4) at unit intensity. Swapping the block indices and applying a common diagonal similarity to put the derivative in units of $\pi$ gives the self-dual block
$$
 K(x)=\begin{pmatrix}
 h(x)& h'(x)\\
 \int_0^x h(y)\,dy-\frac\pi2\operatorname{sgn} x & h(x)
 \end{pmatrix},
 \qquad h(x)=\frac{\sin x}{x},
$$
where $x=\pi R(a-b)$ for an edge from location $a$ to $b$. In particular $K(0)=I$. Write $C$ for a directed cycle through $U$, counted once up to cyclic shift, and $d_e=a-b$ for an oriented edge difference. Then
$$
 \rho^{(k)}_{1,T}=\frac{(-1)^{k-1}}2
 \sum_C\operatorname{tr}\prod_{e\in C} K(\pi R d_e).
 \tag{2}
$$
To check normalization, the generating polynomial with coefficients the ordinary correlation densities on subsets is the Pfaffian expansion by principal pairs, equivalently the formal square root of $\det(I+Z K)$ with constant term one. Here $K$ in this determinant is the full block matrix and $Z$ has one formal variable times the identity per location. The square-free coefficient using every variable in its logarithm gives the truncated density by the partition definition. In $\tfrac12\operatorname{tr}\log(I+Z K)$ the $k$ rotations cancel the logarithmic divisor.

With $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$, $X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$, and $E_{21}$ the matrix unit, integration by parts gives
$$
 K(x)=\frac{\sin x\, I+\cos x\, J}{x}
       -\frac{\sin x\, X}{x^2}
       +\frac{2\cos x\, E_{21}}{x^3}+O(|x|^{-4}).
$$
Indeed the lower left entry for $x>0$ is $-\int_x^\infty h(y)\,dy$, and is odd. All entries are $O(1/|x|)$ away from zero. Expanding (2) through order $k+2$ thus gives the stated uniform error in the minimum distance.

## 2. The phase labels

Assign to each edge a sign $\sigma=\pm1$ for the exponential $e^{i\sigma x}$. Suppressing that exponential and extracting $(-i\sigma)/x$ on the edge, the three matrices at relative degrees $0,1,2$ in $1/x$ are
$$
 P_\sigma=\frac{I+i\sigma J}{2},\qquad
 -\frac X2,\qquad i\sigma E_{21}.
$$
Here $P_\sigma$ projects onto $(1,-i\sigma)^\top/\sqrt2$. The two eigenspaces are orthogonal, $X$ interchanges them, $X^2=I$, and
$$
 \operatorname{tr}(P_\tau i\sigma E_{21})=-\sigma\tau/2 .
$$

Set $P(C)=\prod_{e\in C}d_e^{-1}$. At relative degree zero every edge must have the same sign. Then the phase telescopes and the cycle sum vanishes since
$$
 \sum_C P(C)=0\qquad(k\ge3). \tag{3}
$$
To see this, insert a distinguished vertex $x$ into each edge $(a,b)$ of a cycle on the other vertices. The weight is multiplied by $1/(a-x)+1/(x-b)$, whose sum vanishes. A single $X$ cannot close a trace, proving cancellation at degree one.

At relative degree two there is either one matrix of degree two, or two flips $-X/2$. In the first case the other signs all coincide. In the second the projectors between the flips have one sign and those on the complementary arc the opposite sign, whenever both arcs have projectors. The signs on the flips themselves are arbitrary. Thus the edge signs are constant or have two changes. This includes adjacent flips since their complementary arc has at least one projector.

For a constant edge sign the relative coefficient after including the extra inverse differences is
$$
 -\frac12\sum_e d_e^{-2}+\frac14\sum_e (d_e d_{e+1})^{-1}.
$$
Only adjacent flips contribute to the second sum, with cyclic indexing. After multiplication by $P(C)$ this is $-\tfrac18\sum_{a\in U}\partial_a^2 P(C)$, by differentiating the two incident factors. It sums to zero by (3).

## 3. Two changes and the coefficient formula

Fix the two changes, from minus to plus at $a$ and from plus to minus at $b$. This gives the exponential in (1). Write $D_a$ for the sum of the two inverse oriented differences at $a$, and $D_b$ similarly. The relative coefficient for the cycle is
$$
 \frac14\left(D_aD_b+
 \mathbf1_{\{a,b\ \mathrm{adjacent}\}}(a-b)^{-2}\right). \tag{4}
$$
Here is a count of all allowed terms. For two flips one must select an incident edge at each change, with distinct selections. Removing the flips leaves the two arcs of constant projectors, of opposite signs when both are nonempty. Conversely precisely those distinct selections work, giving trace $1/4$ in each case. For adjacent flips an empty arc is permitted. In $D_aD_b$ a shared edge would contribute its squared reciprocal once. This case instead uses the degree-two matrix on the unique edge of the singleton sign, giving $+1/2$ in place of $1/4$. That accounts for the additional term.

Reverse the minus path from $b$ to $a$. The signs from this reversal in $P(C)$ cancel $\prod_e\sigma_e$, leaving two directed paths from $a$ to $b$ and a common factor $(-i)^k$. For an ordered partition $S,T$ of $U\setminus\{a,b\}$ into their internal vertex sets, sum each path weight over all internal orders. The answer for $S$ is
$$
 F_S(a,b)=\frac{(a-b)^{|S|-1}}{\prod_{v\in S}(a-v)(v-b)}.
$$
Indeed $F_\varnothing=1/(a-b)$ and inserting one new internal vertex $v$ in every possible location multiplies the sum by $1/(a-v)+1/(v-b)$ by cancellation along the path.

With distinct copies of the endpoints for each path, the weighted sum including (4) is
$$
 -\frac14
 (\partial_{a_1}-\partial_{a_2})(\partial_{b_1}-\partial_{b_2})
 [F_S(a_1,b_1)F_T(a_2,b_2)]
 \big|_{a_i=a,\ b_i=b}.
$$
The sign is from the first-edge derivative. Differentiating the same edge twice when a path has no interior gives exactly the extra squared reciprocal in (4).

To sum over all $2^{k-2}$ choices of $S$, divide the derivative by the common product
$$
 F_S F_T=\frac{(a-b)^{k-4}}{\prod_{v\ne a,b}(a-v)(v-b)}.
$$
The product of the two first logarithmic derivative differences averages to
$$
 \sum_{v\ne a,b}
 \left(\frac1{a-b}-\frac1{a-v}\right)
 \left(-\frac1{a-b}+\frac1{v-b}\right)
 =-\frac{k-2}{(a-b)^2},
$$
since the membership signs are independent and symmetric. The mixed logarithmic derivative contributes $(k-4)/(a-b)^2$. The combined factor after multiplication by $-1/4$ is $1/[2(a-b)^2]$. Restoring the number of subsets, $(-i)^k$, $(\pi R)^{-k-2}$ and the prefactor in (2) proves (1).

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with the standard library. The test expands the original matrices in Gaussian integers, before the projection and path simplifications, for several configurations through $k=6$.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
