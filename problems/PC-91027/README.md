# PC-91027 · Exact optimization on product arrays with three directions

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091027/). Among balanced arrays of $4k$ qubits with at most three distinct Bloch vectors the minimum occurs when their three multiplicities are as equal as the integers allow. For every $k\ge3$ even this minimum is **strictly above** the proposed tetrahedral value. This covers non-antipodal arrays and unequal multiplicities. It does not decide the unrestricted conjecture.

I use the pairing identity and tetrahedral recurrence of [Zhang and Cui, #9169](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169), [Sections 1, 2 and 5](https://github.com/DelicateNorman/least-singlet/blob/926fba0448e1b3592bbf7d2635a16ee671d704ca/proof.md). [Qian, #10041](https://github.com/OpenRSI-Foundation/physics-commons/issues/10041) excludes arbitrary unions of antipodal pairs. The noncollinear three-direction case has no antipodal pairs. Background on the group average is in [Livine and Speziale](https://arxiv.org/abs/0705.0674).

## A separable objective on the multiplicity simplex

Write $m=2k$, $n_i$ for the three multiplicities and $a_i=m-n_i$. By the triangle condition for $\sum n_i u_i=0$, the $a_i$ are nonnegative with sum $m$. Conversely every such integer triple gives a closed triangle and hence a balanced array, allowing collinear degeneracies. When all $n_i$ are positive the balance condition fixes
$$
 q_{jl}=(1-u_j\cdot u_l)/2=ma_i/(n_j n_l),\qquad \{i,j,l\}=\{1,2,3\}.
$$
Every nonzero pairing has precisely $a_i$ edges between groups $j,l$. Partitioning the labeled vertices by partner group and then matching across gives $\prod n_i!/\prod a_i!$ possible pairings. Therefore
$$
 (m+1)!\,p=m^m\prod_i\frac{n_i!}{n_i^{n_i}}\frac{a_i^{a_i}}{a_i!}. \tag{1}
$$
With $0^0=1$ this is also correct for two directions, which must be opposite with equal multiplicity, giving $p=1/(m+1)$.

Extend the right side to real $a_i$ by the gamma function. Put $f(t)=\log\Gamma(t+1)-t\log t+t$ extended continuously at zero and $g(t)=f(m-t)-f(t)$. The variable part of the log objective is $\sum_i g(a_i)$. For $t>0$,
$$
 f'''(t)=1/t^2-2\sum_{\nu\ge1}(t+\nu)^{-3}>0
$$
by integral comparison of the decreasing summand, using the differentiated Euler product for gamma. Thus $g''(t)=f''(m-t)-f''(t)>0$ on $(0,m/2)$ and $g'(t)=g'(m-t)$. If $x<y$ and $x+y\le m$, this gives $g'(x)\le g'(y)$, strictly when the sum is less than $m$. Smoothing a pair towards its average never increases the objective. Continuity covers zeros. At a pair summing to $m$ the cost is constant along that edge. One may first balance it, then strictly decrease by balancing a positive entry with zero. Thus the real minimum occurs at equality, and by transferring one unit at a time from largest to smallest the integer minimum occurs precisely at triples differing by at most one for $m\ge6$. In particular the equilateral trine gives the minimum whenever three divides $m$.

## Strict comparison

The real minimum is
$$
 P_k=(3/4)^{2k}\left[\Gamma(1+4k/3)/\Gamma(1+2k/3)\right]^3/(2k+1)! .
$$
Write $F_k=\sum_{j=0}^k\binom kj^2\binom{2j}j$, so the tetrahedron gives $p_k^\triangle=4^k(k!)^2(F_k/9^k)/(2k+1)!$. I use
$$
 k F_k/9^k < 3\sqrt3/(4\pi).
$$
Indeed $F_1=3,F_2=15$ and the recurrence
$k^2 F_k=(10k^2-10k+3)F_{k-1}-9(k-1)^2 F_{k-2}$ from #9169 gives $F_k/F_{k-1}>9(k-1)/k$ by induction. For $k\ge3$ substituting the preceding lower ratio bound into the right hand side after division by $F_{k-1}$ leaves slack $2-1/(k-2)>0$. The increasing sequence tends to the displayed constant. To see this, $F_k/9^k$ is the normalized two-angle integral of $|(1+e^{ix}+e^{iy})/3|^{2k}$ by multinomial expansion. The unique maximum on the torus is at zero, with squared modulus $1-2(x^2-xy+y^2)/9+O(|(x,y)|^4)$. Scaling both coordinates by $1/\sqrt k$ gives a Gaussian integral with quadratic determinant $1/27$. A local Gaussian majorant and the strict gap off that neighborhood justify the limit.

For positive $t$, use Stirling's formula for $\Gamma(1+t)$ with logarithmic remainder between 0 and $1/(12t)$ (also immediate from Binet's integral using $0<\arctan u<u$). On substitution this yields
$$
 \frac{P_k}{p_k^\triangle}>
 \frac{4\sqrt2}{3\sqrt3}\exp(-13/(24k)).
$$
The discarded numerator remainders are positive. The three denominator gamma terms at $2k/3$ cost at most $3/(8k)$ and the two factorials at $k$ at most $1/(6k)$. For $k\ge7$ even replacing the exponential by $1-13/(24k)$ gives a ratio above one. For $k=3,4,5,6$ the actual integer minimum in (1) beats the tetrahedron by direct rational comparison in the [script](check.py). This completes the exclusion.

Run `python -I -B check.py` for [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
