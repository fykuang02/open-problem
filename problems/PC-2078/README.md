# PC-2078 · Dirichlet quantum ergodicity for arbitrary separable periods

**Partial theorem.** The [assertion](https://openrsi.foundation/openrsi-physics/commons/p/PC-002078/) holds in every dimension for
$$
 V(x)=\sum_{i=1}^d V_i(x_i),\qquad V_i(s+q_i)=V_i(s)
$$
with arbitrary fixed periods and real values. This settles the one-dimensional case. In higher dimensions the conclusion is uniform in the choice of eigenbasis, even inside degenerate energy spaces. Observables need only satisfy the stated equal-average condition within the cell. They may depend jointly on all coordinates.

[Cao and Xiang, Theorem 1.5 and Section 4.2](https://arxiv.org/pdf/2505.02339#page=5) treat periods at most two using an extension to a periodic problem. Our argument retains the boundary phase shifts at arbitrary periods. It controls pairs of *different* product eigenstates of equal energy by counting resonances at a fixed vector of integer frequencies. The case of general nonseparable potentials with long periods remains open here.

## 1. One-dimensional phases

Write a site as $q x+r$, $0\le x<N$, $1\le r\le q$. Use the one-period transfer matrix $M(E)$ formed by multiplying
$$
 \begin{pmatrix} E-V_i(r)&-1\\1&0\end{pmatrix}
$$
from right to left in increasing $r$. Its discriminant $D(E)=\operatorname{tr} M(E)$ is monic of degree $q$. For each $0<\theta<\pi$ the equation
$$
 D(E)=2\cos\theta
$$
has $q$ distinct real roots $E_b(\theta)$, analytic in that interval. Indeed these are the twisted cell eigenvalues, using the boundary rule $u_{s+q}=e^{i\theta}u_s$ for both hopping terms, also for $q=1,2$. The twisted matrix is Hermitian. The transfer eigenvalues $e^{\pm i\theta}$ are distinct, so every eigenspace is one-dimensional and the degree count gives simplicity. Bands labeled by increasing root have disjoint interiors, since each energy in an interior determines its $\theta$.

Fix $0<\delta<\pi/2$ and keep only phases in $K=[\delta,\pi-\delta]$. The two missing exterior sites are Dirichlet zeros, so the eigenvalue condition is $(M^N)_{11}=0$. By Cayley–Hamilton it becomes
$$
 \cos N\theta+B_b(\theta)\sin N\theta=0,\qquad
 B_b(\theta)=\frac{M_{11}(E_b(\theta))-\cos\theta}{\sin\theta}.
$$
Write $\phi_b=\pi/2+\arctan B_b$ in $(0,\pi)$. The solutions have
$$
 N\theta_{b,n}=\pi n+\phi_b(\theta_{b,n}),\qquad 0\le n<N.        \tag{1}
$$
The derivative of $\phi_b$ is bounded on $K$. For large $N$ this parametrization is single-valued per integer and produces $N(1-2\delta/\pi)+O_\delta(1)$ roots per band. All remaining states, including possible surface states, thus number at most $2q\delta N/\pi+O_\delta(1)$.

Each kept normalized eigenfunction has the form
$$
 N^{-1/2}\sum_{\epsilon=\pm1}
 c_{\epsilon,r}\exp(i\epsilon x\theta_{b,n}),\qquad
 |c_{\epsilon,r}|\le C_\delta .                                \tag{2}
$$
The transfer eigenvectors give the two waves. For each fixed $r$ their Gram matrix over $x$ has diagonal $N$ and off-diagonal magnitude at most $1/\sin\delta$. The norm bound follows directly, including when a cell amplitude vanishes.

## 2. Uniform counting at fixed Fourier label

Use products of the one-dimensional bases and keep states with all phases in $K$. Fix two vectors of band indices $b,b'$ and two vectors of signs $\epsilon,\epsilon'$. For a pair of integer labels $n,m$ define
$$
 h_i=\epsilon_i n_i-\epsilon_i' m_i .
$$
Only count pairs satisfying equality of the total energies
$$
 \sum_i E_{i,b_i}(\theta_{i,b_i,n_i})=
 \sum_i E_{i,b'_i}(\theta_{i,b'_i,m_i}).                         \tag{3}
$$
Omit the trivial case $b=b'$, $n=m$, $\epsilon=\epsilon'$ simultaneously. The maximum count for any one $h$ is $o_\delta(N^d)$ for fixed $\delta$.

Suppose a positive fraction of $N^d$ is possible on a subsequence. Write $m_i=s_i n_i+k_i$ with $s_i=\epsilon_i\epsilon_i'$, $k_i=-\epsilon_i'h_i$, and pass to a subsequence with $\pi k_i/N\to t_i$. For fixed $h$ each $n$ gives at most one $m$. The counting measures of the surviving $\pi n/N$ divided by $N^d$ have a nonzero weak subsequential limit dominated by Lebesgue measure times $\pi^{-d}$ by the full grid Riemann sums. By (1), the limit is supported where both $x_i,s_ix_i+t_i$ are in $K$ and
$$
 \sum_i [E_{i,b_i}(x_i)-E_{i,b'_i}(s_i x_i+t_i)]=0.
$$
This occurs on a set of positive volume. Each summand must be constant on its interval by Fubini and one-variable analyticity.

Suppress the coordinate. If $E_{b'}(s x+t)=E_b(x)-C$, putting $E=E_b(x)$ gives the polynomial identity
$$
 [D(E-C)-\cos(t)D(E)]^2=\sin^2(t)[4-D(E)^2].
$$
The interval gives infinitely many $E$ because $\cos x$ varies. The sign at large real $E$ forces $\sin t=0$. Leading coefficients then force $\cos t=1$, and polynomial translation forces $C=0$. Both phases are inside $(0,\pi)$, so $s=1,t=0$ and $b=b'$. This holds in every coordinate.

It remains possible that all shifts are $o(N)$ with $s_i=1$. Put $K_N=\max_i|k_i|$. The omitted trivial case means $K_N\ge1$. Pass to a limit $k_i/K_N\to a_i$, with $\max_i|a_i|=1$. Subtract (1) for a pair in the same band and use the bounded phase derivative. Uniformly on the kept pairs,
$$
 \theta_{i,b_i,m_i}-\theta_{i,b_i,n_i}
 =\pi k_i/N+O_\delta(|k_i|/N^2).
$$
Divide the energy difference (3) by $\pi K_N/N$. Taylor expansion shows the same positive-mass limiting measure must be supported on $\sum_i a_i E_{i,b_i}'(x_i)=0$. This is impossible. No band derivative is constant on an interval, since an affine energy inserted in a polynomial cannot equal $2\cos x$ there. Fubini applied in a coordinate with $a_i\ne0$ gives a null set. This proves the count, including frequency shifts of order one.

## 3. The observable and arbitrary degeneracies

Subtract the box mean and call the resulting diagonal matrix $A$. Then $\sum_x A(q x+r)=0$ at every cell position $r$, with componentwise coordinates. For any eigenbasis the sum of squared diagonal expectations is bounded by
$$
 \sum_E\|P_E A P_E\|_{\mathrm{HS}}^2
 =\sum_{\lambda_u=\lambda_v}|\langle u,Av\rangle|^2 ,
$$
where the last sum uses the product basis. Pairs touching discarded states cost at most twice their number of endpoints counted as discarded basis states times $\|A\|^2$, by Parseval on each row or column. After division by the box size this is $O(\delta)+o_\delta(1)$.

Expand the remaining matrix elements by (2). For each of finitely many signs, bands and $r$, the relevant term up to a bounded coefficient is
$$
 N^{-d}\sum_{0\le x_i<N} A(qx+r)
       \exp(i\pi h\cdot x/N)\exp(i\eta\cdot x/N),                 \tag{4}
$$
where $|\eta_i|\le2\pi$ by (1), though $\eta$ can depend on the pair. Trivial cases omitted from the count give exactly zero by the centering. For a multi-index $p\ge0$ let $B_{r,p}(h)$ be the sum in (4) with the second exponential replaced by $(x/N)^p$. Expanding the exponential and using weighted Cauchy–Schwarz bounds the squared modulus of (4) by
$$
 e^{2\pi d}\sum_p \frac{(2\pi)^{|p|}}{p!}|B_{r,p}(h)|^2.
$$
On $[-2N,2N]^d$ each residue modulo $2N$ occurs boundedly often. Parseval after zero padding to the $2N$ grid gives $\sum_h|B_{r,p}(h)|^2\le C_d\|A\|^2$ on that range, uniformly in $p$. Multiplying by the maximum resonance count and summing the absolutely summable weights bounds the kept sum by $o_\delta(N^d)$. Divide by $(\prod q_i)N^d$, send $N$ to infinity and then $\delta$ to zero. This proves the theorem.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) uses period three in two identical directions and includes exact swap degeneracies. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
