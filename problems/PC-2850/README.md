# Late-time windows with incompatible intensity laws in a slow ergodic NLS ensemble

[PC-2850](https://openrsi.foundation/openrsi-physics/commons/p/PC-002850/) · Partial result on the order of limits

## Statement

Spatial ergodicity and slow, order-one intensity variation do not suffice for convergence in one-point law along **all** deterministic late times. I construct analytic data of scale $n$ with intensity uniformly bounded away from zero, and a fixed bounded continuous intensity test whose expectations differ by a constant in two windows of length proportional to $n$. These windows can occur beyond *any* prescribed lower cutoff $T_n$, even with $T_n/n\to\infty$. The first window also violates a bounded tail test of the specific exponential-mixture prediction in the source.

The example is periodic up to a random shift. It is ergodic for real translations and is not mixing. It does not rule out a gas description at typical times, after stronger time averaging, in a limit taking $n\to\infty$ first, or for mixing data. Nor does it test all possible meanings of a bound-state gas.

## Ensemble and the proposed observable

Fix $0<m<1$, let $A(y)=\operatorname{dn}(y;m)$, $P=2K(m)$ (complete elliptic integral with parameter $m$), and let $Z$ be uniform modulo $P$. For integers $n\ge2$ take
$$
 \psi_n(x,0)=A(x/n+Z)\exp\{2\pi i(x/n+Z)/P\}.
$$
All real translations act by shifts of $Z$ through its full circle, so invariant events have probability zero or one. The intensity takes values in $[1-m,1]$. Its log derivative is $O_m(n^{-1})$ and the phase derivative is $2\pi/(nP)$. By Galilean symmetry, a carrier $e^{ikx}$ contributes a translation by $2kt$ and an overall phase $e^{i(kx-k^2t)}$ to the carrier-free solution. Spatial translation and global phase also commute with the flow. Consequently the intensity law at any point is the uniform spatial law over one period of the carrier-free solution. Write $R_n(y,t)$ for its intensity in coordinates $x=ny$ and physical time $t$.

The [primary conjecture paper](https://arxiv.org/pdf/2605.06306) itself interprets a periodic profile with a uniform random shift as an ergodic process following (20). Equation (22) predicts the intensity law of $A(Z)^2 E$, where $E$ is an independent mean-one exponential random variable. In particular its mass above $2$ is at least $\exp(-2/(1-m))$. A continuous test equal to zero on $[0,3/2]$, linear to one on $[3/2,2]$ and one thereafter has expectation at least this large. The initial expectation is zero. See also the related work on [soliton gas statistics](https://arxiv.org/abs/2307.08884) and [elliptic data with noise](https://arxiv.org/abs/2411.06922).

## Recurrence at each fixed scale

I use a classical finite-gap input. The carrier-free solution is $n^{-1}q_n(x/n,t/n^2)$ with $q_n(y,0)=nA(y)$, by cubic NLS scaling. [Biondini, Luo, Oregero and Tovbis](https://www.math.buffalo.edu/~biondini/papers/advmath2023v429p109188.pdf), Theorems 1.2 and 1.3 and the discussion on pp. 7–8, identify the integer-amplitude potentials as finite genus $2n-1$. Their nonreal bands are separated with simple endpoints. The closed real double points have geometric multiplicity two, so use the reduced nonsingular spectral curve. There is no need for a uniform recurrence time as the genus grows.

For clarity the precise consequence needed is that for each fixed $n$ there are arbitrarily large $t_j$ with
$$
 R_n(y,t_j+s)\longrightarrow R_n(y,s)
 \quad\text{uniformly for }0\le y\le P,\quad 0\le s\le s_n, \tag{1}
$$
where $s_n$ is any fixed length of initial evolution on which the envelope is nonzero. The argument uses the finite-gap product, avoiding assumptions that individual phases are independent or that cuts joining conjugate endpoints are disjoint straight segments.

Here are details of that input and the recurrence argument. In the finite-gap AKNS representation, [Gesztesy and Ratnaseelan](https://arxiv.org/pdf/solv-int/9707009), §4, Theorem 4.7, (4.89)–(4.90) and (4.101), the product of the two potentials is a constant minus a second spatial derivative of the logarithm of a theta function with affine argument $D+Uy+Vt$. With the focusing reduction the product is minus the intensity. Time and amplitude rescalings only change constants and vectors in this statement. The logarithmic second derivative is a meromorphic function on the compact Jacobian, since period multipliers have affine logarithms.

To spell out regularity in this use of the formula, on a nonzero patch the degree-$g$ off-diagonal polynomial of the reduced AKNS matrix has full degree $g$ (leading coefficient proportional to the field). Each of its roots lifts at the sheet value determined by the diagonal polynomial. Thus the corresponding divisor contains no opposite-sheet pair. A repeated root at a branch point would force a multiple root of the spectral polynomial, by the diagonal square minus the off-diagonal product. This is excluded on the reduced curve. The divisor is nonspecial by the hyperelliptic criterion, and contains neither infinity. Riemann vanishing then gives a nonzero theta denominator at the evaluation infinity. The argument applies to either component.

The meromorphic identity continues along the evolution. One way to see the continuation explicitly is to use the finite polynomial Lax representation of the same AKNS construction. Its coefficient equations in each variable are analytic ODEs from the two commutators. The field occurs in the leading off-diagonal coefficient and its first spatial derivative is obtained from the spatial commutator, so the NLS time commutator closes on those coefficients. In the focusing convention the reduced traceless polynomial matrix can be taken skew-Hermitian on the real spectral line, with the corresponding factor of $i$ if using a Hermitian convention. This follows also by taking the sheet difference of the unitary real-line monodromy, removing scalar factors and choosing the leading diagonal skew-Hermitian. Evolution preserves the reduction by unitary conjugation. At each real spectral value the matrix norm stays bounded by conjugation, so interpolation at degree plus one distinct real values bounds every coefficient at fixed $n$. Thus these ODEs continue analytically for real arguments. The theta identity, cleared of its denominator, extends from the initial patch by analyticity. Only the times with denominator away from zero are needed in (1).

On the compact initial rectangle in (1) the argument stays off the theta divisor by the preceding nonvanishing test. There are arbitrarily large positive integer translations $t_j$ with $Vt_j\to0$ modulo the full Jacobian lattice, by compactness and differences of a convergent subsequence (using the physical-time vector). Uniform continuity on a compact neighborhood of this initial image proves (1). No rate in $n$ is claimed.

## Two initially separated macroscopic windows

Put $\tau=t/n$, $\varepsilon=1/n$, $\rho=A^2$. The carrier-free complex field in $(y,\tau)$ solves
$$
 i\varepsilon z_\tau+\varepsilon^2 z_{yy}+2|z|^2 z=0,\quad z(y,0)=A(y).
$$
Define $J_n(\tau)=P^{-1}\int_0^P |z(y,\tau)|^4\,dy$. Write $\langle\cdot\rangle$ for this spatial average. Then
$$
 J'_n(0)=0,\qquad
 J''_n(0)=8(1-\varepsilon^2)\langle\rho\,\rho_y^2\rangle . \tag{2}
$$
In particular the curvature is separated from zero uniformly in $n\ge2$. To justify the use of (2) over a common interval despite modulational instability, set $z=a e^{i\phi/\varepsilon}$, $v=\phi_y$, with real $\phi$ initially zero. Solve
$$
 a_\tau=-2v a_y-v_y a+i\varepsilon a_{yy},\qquad
 v_\tau=-2vv_y+2\partial_y |a|^2,\qquad (a,v)|_0=(A,0).
$$
Integrating $\phi_\tau=-v^2+2|a|^2$ recovers the field. At zero, $(|a|^2)_\tau=0$ and
$$
 (|a|^2)_{\tau\tau}=-4(\rho\,\rho_y)_y
       -2\varepsilon^2 (A A'''-A'A'')_y
       =-4(1-\varepsilon^2)(\rho\,\rho_y)_y
$$
by $A''=(2-m)A-2A^3$. Averaging by parts gives (2).

For completeness use the analytic norm $N_s=\sum_k e^{s|k|}(|a_k|+|v_k|)$ at Fourier frequencies $k\in(2\pi/P)\mathbb Z$ and $B_s$ with an extra $|k|$. With a Fourier cutoff on the products,
$$
 \frac{d^+}{d\tau}N_{s(\tau)}
       \le (s'(\tau)+C N_{s(\tau)}) B_{s(\tau)} .
$$
The linear dispersive term is purely imaginary on each coefficient. The other terms obey the convolution inequality by submultiplicativity of the weight. Start at $s_0>0$ inside the analytic strip of $A$ with norm at most $H$ and choose $s'=-2CH$. This bounds $N_s$ by $H$ through a common interval with $s\ge s_0/2$. On smaller positive strips all fixed spatial derivatives are uniformly bounded. Substituting the equations repeatedly also bounds the first three time derivatives on progressively smaller strips, uniformly for $\varepsilon\le1$. Compactness of the coefficients with exponentially small tails gives a solution on the same interval, and reconstruction agrees with the smooth NLS flow by uniqueness. Thus $J'''_n$ is uniformly bounded. Shrink the interval so that $0<|a|^2<5/4$ throughout, using $A^2\ge1-m$ and the uniform derivative bound.

By (2) there are constants $0<c<C$ and $\tau_0>0$ such that $c\tau^2\le J_n(\tau)-J_n(0)\le C\tau^2$ on $[0,\tau_0]$. Choose $b=\tau_0/2$ and $0<d<b$ so small that $Cd^2<cb^2/2$. On $[b,b+d]$ the expectation of the bounded continuous intensity test $f(r)=\min(r^2,4)$ exceeds its expectation anywhere on $[0,d]$ by at least $cb^2/2$. The tail test above vanishes on both.

## Conclusion

Apply (1) with $s_n=n\tau_0$, choosing one return for each $n$ beyond $T_n$ so close that the intensity error is below $1/8$ and the bounded-test separation loses at most half its value. The physical windows start at this return and $nb$ later, both of length $nd$. The separation survives uniform sampling within either window. In particular arbitrarily late observation and a diverging window length alone do not ensure a unique weak limit. This leaves time-density and disorder hypotheses as substantive issues. I found no prior Commons solution on this card. The new comparison combines fixed-genus recurrence at each scale with a uniform nonlinear-time intensity separation.

## Numerical check

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. Direct Fourier differentiation of the unsplit complex equation checks (2), including its zero at $n=1$, and quadrature checks the tail probability. The test makes no numerical assumption about recurrence times.
