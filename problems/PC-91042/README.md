# PC-91042 · A three-rotation inequality proves triangular optimality for every t at least one

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091042/) · [Zhang and Cui, proposal #9311](https://github.com/OpenRSI-Foundation/physics-commons/issues/9311) · [Their endpoint arguments and intermediate comparison](https://github.com/DelicateNorman/gaussian-spring-mirrors/blob/e0a724c6edd78d07543a22d3e8c0b304e2d34a50/proof.tex)

**Partial result.** For every $t\ge1$ the unique minimizer up to isometry is triangular. This remains true for any nonzero finite positive linear combination of the prescribed spring laws with $t\ge1$ in each term. The proof gives a pointwise product inequality for three torus arguments over an explicit region of shapes. It does not locate the first transition or settle the reflection question throughout $0<t<1$.

The proposal already establishes triangular optimality for all sufficiently large $t$ by asymptotic convexity. The argument here uses finite distortion estimates. For context see [Osting and Marzuola on spectral optimization](https://arxiv.org/abs/1511.01185), [Luo et al. on two-species lattice energies](https://arxiv.org/abs/2110.08728) and [Glasser and Lamb on lattice entropy integrals](https://arxiv.org/abs/math-ph/0504027). The objective here is the mean logarithm of the full spring symbol.

## 1. Comparison shape and a useful range of distortions

Write $a_0=2/\sqrt3$, $A=\pi t a_0$ and $A_0=181/50$. We only need $A\ge A_0$, which holds when $t\ge1$. Multiply the single Gaussian spring law by $e^A$, adding $A$ to its log integral. For a mixture we can divide out a common positive scalar to obtain a convex combination of these scaled laws. All have weight one on the shortest vectors of the area-one triangular lattice $\Delta$.

In a $60^\circ$ basis the squared lengths on $\Delta$ are $a_0 Q(m,n)$ with $Q=m^2+mn+n^2$. For either the scaled law or a convex combination, the total nonzero bond weight $T$ counting both signs satisfies
$$
 6\le T<6.01.
$$
Indeed the first four shells $Q=1,2,3,4$ have multiplicities $6,0,6,6$, and for $k\ge5$ there are at most $16k$ vectors on shell $k$ since $Q\ge(m^2+n^2)/2$. Sum using $e^{-A_0(k-1)}$.

Write the triangular symbol as $T(1-P)$, so $P$ is the Fourier transform of the normalized nonzero bond weights. It has mean zero. Its second and third moments are at least $6/T^2$ and $12/T^3$, using opposite unit-shell steps and ordered triples of such steps with sum zero. Since $\log(1-P)\le-P-P^2/2-P^3/3$ for $-1\le P<1$, the scaled triangular energy satisfies
$$
 \mathcal F^{\rm sc}(\Delta)\le \log T-3/T^2-4/T^3<1.70.
 \tag{1}
$$

Use the reduced basis $(1,0)/\sqrt y,(x,y)/\sqrt y$, where $0\le x\le1/2$, $x^2+y^2\ge1$. This is obtained as in Section 1 of the proposal by completing a primitive shortest vector and shearing by an integer. Write $s=\sqrt3/(2y)\le1$, the first squared length divided by $a_0$. The second squared length in the same units is $s+\delta$, where
$$
 \delta=3/(4s)+(x^2-1)s\ge0 .
$$
Keeping just the two basis pairs gives a lower bound for a single scaled law,
$$
 A(1-s)+\frac4\pi\int_0^{\pi/2}\operatorname{arsinh}(\rho\sin u)\,du
 \ \ge\ A(1-s)+\frac4\pi(\rho-\rho^3/9),\qquad \rho=e^{-A\delta/2}.
 \tag{2}
$$
Indeed integrating $\log(4\sin^2(\pi v)+4b^2)$ over a period gives $2\operatorname{arsinh} b$ by the mean logarithm formula for a linear polynomial on the unit circle. Use $\operatorname{arsinh} b\ge b-b^3/6$ for $b\ge0$. By concavity of the logarithm, lower bounds valid for each scaled law carry over to their convex combinations.

A competitor with energy at most (1) has $s>1/2$ by the first term of (2). Moreover,
$$
 s>0.61,\qquad s>0.68\ \text{if } x\le1/8 .
 \tag{3}
$$
To check these elementary inequalities, for $s\le0.68$ the right side of (2) increases with $A$. Its derivative is at least $1-s-4/(\pi e A)>0$ by maximizing $\delta e^{-A\delta/2}$. Substitute $A_0$ and the largest allowed $x$, first $1/2$, then $1/8$. For $s$ in a cell $[l,u]$ use $u$ in $1-s$ and $l$ in $\delta$ since it decreases. The rational calculation below bounds (2) above the comparison threshold by more than $0.02$ throughout the two excluded intervals.

Let $B$ be the linear map from the triangular basis to this reduced basis. The eigenvalues of $B^\mathsf T B$ are $e^{\pm\gamma}$ with $\gamma\ge0$. Half the trace, by computing the images of the two orthonormal coordinate vectors, is
$$
 \cosh\gamma=\frac{s+s^{-1}}2+\frac{2s}3(x-1/2)^2.
$$
For $x\le1/8$ use $|x-1/2|\le1/2$ and $s\in[0.68,1]$. Otherwise use $|x-1/2|\le3/8$ and $s\in[0.61,1]$. Convexity in $s$ reduces each maximum to the endpoints. In both cases
$$
 r=\tanh(\gamma/2)<0.294 .
 \tag{4}
$$

## 2. Rotating a triangle of Fourier phases

Let $R$ rotate the triangular lattice by $60^\circ$. Partition its nonzero vectors into groups of six, represented up to sign by $v,Rv,R^2v$. Rotation induces an integer torus automorphism on the frequency variable, permuting the three cosine factors cyclically. At one torus argument write
$$
 w_i=1-\cos(2\pi\ell_i),\qquad a_i=w_i/\sum_jw_j
$$
for these three phases, omitting groups with zero sum. The relation $v+R^2v=Rv$ makes $\sqrt{2w_i}$ the three chord lengths between $1,e^{2\pi i\ell_0},e^{2\pi i\ell_1}$. Nonnegative squared triangle area gives $\sum_i a_i^2\le1/2$.

For any $b_i>0$ with product one put $M=\sum b_i/3$, $N=\sum b_i^{-1}/3$. I claim the cyclic product bound
$$
 \prod_{j=0}^2\left(\sum_{i=0}^2 a_i b_{i+j}\right)\ge M N ,
 \tag{5}
$$
with indices modulo three. Indeed the three factors have form $M+d\cos(\theta+2\pi j/3)$. With $\omega=e^{2\pi i/3}$ the amplitude satisfies
$$
 d=\frac23\left|\sum_i a_i\omega^i\right|\left|\sum_i b_i\omega^i\right|
 \le\sqrt{M^2-N}.
$$
The squared first modulus is $(3\sum a_i^2-1)/2\le1/4$ and the squared second is $9(M^2-N)$ by the product condition. The minimum over phases of the product is $(M-d)(M+d/2)^2$ by the triple-angle formula. This is at least $M(M^2-d^2)\ge MN$, as claimed.

## 3. An orientation-independent estimate

For a group of squared length $a_0 k$ on the triangle, the three squared lengths after deformation, in units $a_0 k$, equal
$$
 \cosh\gamma +\sinh\gamma\cos(\theta+2\pi i/3).
$$
Thus the deformed weights relative to their common triangular value are $e^{-rz}b_i$, with
$$
 z=Ak\sinh\gamma,\qquad b_i=e^{u_i},\qquad
 u_i=-z\cos(\theta+2\pi i/3).
$$
Their $b_i$ product is one. For the three pair differences $d_i=u_i-u_{i+1}$ we have $\sum d_i^2=9z^2/2$ and $\sum d_i^4=(\sum d_i^2)^2/2$ since $\sum d_i=0$. For every integer $m\ge1$,
$$
 \sum_i d_i^{2m}\ge 2(3z/2)^{2m}
$$
by Jensen on the numbers $d_i^2$ with weights proportional to $d_i^2$, applied to the power $m-1$ for $m\ge2$. The zero case is direct. Consequently
$$
 MN=\frac{3+2\sum_i\cosh d_i}{9}
 \ge \frac{5+4\cosh(3z/2)}9 .
 \tag{6}
$$
For $0<r<0.294$, $z\ge z_0(r)=2A_0r/(1-r^2)$, one has
$$
 g(z):=\tfrac13\log((5+4\cosh(3z/2))/9)>rz.
 \tag{7}
$$
The log of a positive exponential sum is convex, so $g(z)/z$ is nondecreasing. For $0<r\le1/20$ use $g(z_0)\ge z_0^2/[3(2+z_0^2)]$ from the quadratic term and $\log(1+u)\ge u/(1+u)$. Here $2A_0>3(2+z_0(1/20)^2)$. On the rest, subdivide in steps of $1/2000$. For each $[l,u]$ check $(5+4\cosh(3z_0(l)/2))/9>\exp(3u z_0(l))$. Monotonicity of $g(z)/z$ proves (7) from these checks.

For every deformed shape with (4) and $\gamma>0$, multiply the contributions of one group at the three cyclic torus arguments. Equations (5)–(7) show their geometric mean strictly exceeds the group's contribution at the original triangular shape whenever this contribution is nonzero. Hölder's inequality allows summing these comparisons, since the geometric mean of three sums dominates the sum of the corresponding geometric means. This also allows summation over the Gaussian terms of any finite positive mixture. The series converge absolutely, and strictness persists by retaining any one positive group. Thus for almost every torus argument the geometric mean of the three deformed symbols exceeds the triangular symbol there. Taking logs and integrating, the three integrals on the left agree by the torus automorphism. This contradicts competitiveness. The only remaining case is $\gamma=0$, an isometry. All logarithms are integrable by the two basis pairs and Gaussian summability.

## 4. Exact scalar checks

Run `python -I -B -X utf8 check.py`. The included standard-library code uses fractions only. For positive exponential arguments it retains terms through degree 22 and bounds any required upper remainder by the first omitted term times $1/(1-x/24)$. It bounds cosh below through degree 18. For (2) it uses $4/\pi>14/11$. The 110 and 180 cells for (3) and 488 cells for (7) cover continuous intervals by monotonicity. No Brillouin-zone quadrature or sampled lattice search enters the certificate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
