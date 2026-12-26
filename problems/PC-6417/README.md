# PC-6417 · A degree-six cavity bound for Gaussian and binary spin glasses

**Partial theorem, with a rational certificate.** For the [periodic overlap problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006417/) in dimension three,
$$
 \mathbb E\langle R_L^2\rangle=O(L^{-3})
 \quad\text{if}\quad
 \begin{cases}
 \beta\le 0.366 & (J\sim N(0,1)),\\
 \tanh\beta\le 0.344 & (J=\pm1\text{ with equal probabilities}).
 \end{cases}
$$
In both cases the sum of the averaged squared correlations from any site to distance at least $r$ decays exponentially, on any finite simple graph of maximum degree six with free spins and no field. This extends the explicit Gaussian range $\beta\le0.351$ in [Pei, Theorem 1, preprint](https://peabrane.github.io/files/papers/25165041.pdf) for this degree. I use that paper's vertex recursion and retain the whole odd Walsh matrix after its Jensen step. The [positive-temperature result on a hierarchical lattice](https://arxiv.org/abs/2609.38220) concerns a different graph. Neither existence of low-temperature order on the cubic lattice nor the lower critical dimension is decided here.

## Vertex deletion

Delete $u$, condition on the remaining graph's bonds and write $\mu$ for its spin law. Put $s_i=\sigma_{y_i}$ at the $D$ neighbors and $g_i=J_{uy_i}$. For $B$ a set of remaining spins, summing over $\sigma_u$ gives
$$
 \langle\sigma_u\sigma_B\rangle=P(g)/\mu\cosh(\beta g\cdot s),
 \qquad P=\mu[\sigma_B\sinh(\beta g\cdot s)]
       =\sum_{I\ {\rm odd}} m_I p_I(g),
$$
where $\sigma_B$ means the product, $m_I=\mu[\sigma_B\prod_{i\in I}s_i]$ and
$$
 p_I(g)=2^{-D}\sum_{a\in\{\pm1\}^D} W_I(a)e^{\beta g\cdot a},\qquad W_I(a)=\prod_{i\in I}a_i.
$$
The reciprocal squared denominator is bounded by $\mu[\operatorname{sech}^2(\beta g\cdot s)]$ by Jensen. For each fixed $s$, changing signs of the fresh bonds by $s$ conjugates the following matrix by diagonal signs $W_I(s)$,
$$
 K_{IJ}(\beta)=\mathbb E_g[p_I(g)p_J(g)\operatorname{sech}^2(\beta g\cdot\mathbf1)].
$$
Thus $K\preceq\operatorname{diag}(w_I)$ suffices for $\mathbb E_g\langle\sigma_u\sigma_B\rangle^2\le\sum_I w_I m_I^2$. The weights depend only on the degree and parameters.

We need total mass $\le0.999$ at degrees $1$ through $5$. Ignoring the denominator already gives a diagonal by sign symmetry with total mass
$$
 (\mathbb E[\cosh(2\beta g_1)]^D-1)/2.
$$
This suffices at $D\le4$ and at $D=5$ for Gaussians with $\beta\le0.33$, by direct substitution of $e^{2\beta^2}$ or $(1+\tanh^2\beta)/(1-\tanh^2\beta)$. At $D=6$ it gives mass at most 3. An isolated spin gives zero.

## Five neighbors

For Gaussians couple $\beta g$ to Brownian motion $X_t$ at $t=\beta^2$. Write $F(X)$ for any linear combination of the $p_I$ with argument $X$ in the exponential, divided by $\cosh(X\cdot\mathbf1)$. Numerator and denominator are eigenfunctions of $\Delta$ with eigenvalue 5, hence
$$
 \tfrac12\Delta F^2=|\nabla F|^2-2F\tanh(X\cdot\mathbf1)\mathbf1\cdot\nabla F\ge-5F^2.
$$
Gaussian integrability of all derivatives on bounded time intervals justifies differentiating the expectation. Thus for $\ell\le\beta\le b$,
$$
 K(\beta)\preceq [1-5(b^2-\ell^2)]^{-1}K(b)
$$
on the intervals below. The certificate checks diagonal majorants of $K(b)$ with entries according to $|I|$, before inflation.

| $\ell$ | $b$ | 1 | 3 | 5 |
|---|---|---|---|---|
| .33 | .35 | .165 | .005 | .000060 |
| .35 | .36 | .176 | .0053 | .000055 |
| .36 | .366 | .1836 | .0057 | .000052 |

For fair signs write $t=\tanh\beta$, $T=.344$. Cancel $\cosh^5\beta$ to obtain numerator columns $t^{|I|}W_I(g)$ and denominator $d_g(t)$, the even part of $\prod_i(1+t g_i)$. Its three possibilities are $1+10t^2+5t^4$, $1+2t^2-3t^4$ and $(1-t^2)^2$. The last two divided by $t$ decrease up to $T$. In the first case $d_g(t)\ge6.455t$ by replacing $5t^4$ with its tangent at $.29$ and checking the quadratic. Hence
$$
 \frac tT\max_g\frac{d_g(T)}{d_g(t)}
 \le \frac{1+10T^2+5T^4}{6.455T}.
$$
Conjugate the majorant $(.178,.006,.000060)$ at $T$ by the diagonal with entries $(t/T)^{|I|}$ and multiply by the largest squared denominator ratio. The right side squared therefore bounds the inflation of its total mass. The case $t=0$ is immediate.

## Error control for the finite certificate

Run `python -B -I -X utf8 check.py` using the standard library. [Code](check.py) · [Output](check_output.txt) · [Record](log.md). All elimination uses fractions. For Gaussians conditioning on $U=\sum g_i\sim N(0,5)$ gives $K=2^{-10} W M W^\top$ where $v=a+c$, $k=|\sum_i v_i|/2$ and
$$
 M_{ac}=\exp[b^2(|v|^2-4k^2/5)/2]\,
 \mathbb E[\cosh(2kbU/5)\operatorname{sech}^2(bU)].
$$
Here is an absolute error budget for each $M$ entry.

* Apply the trapezoidal rule of step $1/4$ on the line to the displayed integrand including the Gaussian density. On each of the lines $\operatorname{Im}u=\pm1$ its integral in absolute value is bounded by $e^{1/10}\sec^2(b)e^{10b^2}<6$. There are no poles between them. Shifting the Fourier integral to either line bounds each frequency $8\pi j$ by $6e^{-8\pi|j|}$. Poisson summation gives total error $<1.5\cdot10^{-10}$. The terms past $|u|=24$ cost less than $10^{-16}$ by summing the decreasing envelope $e^{-u^2/10+.732|u|}/\sqrt{10\pi}$ as a geometric tail.
* The routine `ex` floors each Taylor recurrence at spacing $10^{-55}$. For $0\le x\le58$ the accumulated rounding error is at most $300e^{58}10^{-55}$, since each lost unit propagates by a sum bounded by $e^x$. The tail is bounded by $2\cdot58^{301}/301!$. Reciprocals for negative arguments keep the absolute error below $10^{-24}$. The cosh numerator is below $3\cdot10^7$, the inverse square uses a cosh at least one, and each integrand is then floored at spacing $10^{-14}$. Together these cost less than $10^{-12}$ after summation and normalization. Replacing $\sqrt{10\pi}$ by $5.6049912164$ costs less than $10^{-11}$ in the expectation (use $3.14159265358979<\pi<3.14159265358980$).
* The outside exponential is below 4. Including the last floors, the error is below $2\cdot10^{-9}$ per entry of $M$ and hence of $K$. The script subtracts 16 times this allowance from every diagonal slack before verifying positive pivots. For signs the matrix is exact.

## Summation

Fix the source $x$ and initially mark $\{x\}$. In a remaining graph with odd marked set $S$, sum the averaged squared product correlations for $S\triangle\{y\}$ over remaining endpoints $y$ at original distance at least $r$. Delete the first mark $u$ in a fixed order. Its own endpoint term costs at most one if eligible. For all other endpoints use the deletion bound, replacing $S$ by $(S\setminus\{u\})\triangle\{y_i:i\in I\}$. Every later mark has lost an incident edge. At depth $j$ no mark is farther than $j$ from $x$. For $r\ge1$ the sum is therefore at most $3(0.999)^{r-1}/(1-0.999)$. Replica independence and the diagonal contribution give the claimed volume bound.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
