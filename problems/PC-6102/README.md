# PC-6102 · A two-excitation correction and a replica test of the longitudinal tail

**Conditional result.** Even when the small-gap density of each droplet is locally flat, *two* shared thermally active flips give a positive term at order $r^{-2\theta}$ in a class of dilute droplet models. I compute the coefficient, distinguish it from the slope of the single-gap density using polynomial spin observables, and give a test with no fitted amplitude. I also exhibit a joint gap law with the same one-droplet marginals and a different exponent. These are mechanism tests. The needed joint gap statistics of the 3D Edwards–Anderson system are unknown.

The longitudinal combination appears in the [zero-field-limit study](https://arxiv.org/pdf/cond-mat/0408088) and in [the field study, Appendix B](https://arxiv.org/pdf/1403.2622). For the droplet argument see [Fisher and Huse](https://doi.org/10.1103/PhysRevB.38.386) and [Moore, Eqs. (13)–(16)](https://arxiv.org/pdf/2103.02973). Moore's kernel has a zero integral. In his single-gap calculation the next term depends on the first nonconstant part of the scaled gap density. Below I keep the pair term of the same nominal order when the gaps refer to individual shared flips. This distinction matters if a measured effective gap has already combined several flips.

## 1. Observables with a fixed state selection

Hold the question's choice of Gibbs ensemble fixed within each sample, including across all replicas. Write $C=\langle S_i S_j\rangle$, $M=m_i m_j$ and $K=C-M$. Then $G_B=\mathbb E(K^2-2MK)$. No spatial positivity is assumed. An exact local check uses the tilt $e^{h S_j}$ of that chosen law, with $h$ dimensionless. Since
$$
 m_i(h)=m_i+\frac{K\tanh h}{1+m_j\tanh h},
 \qquad G_B=\frac12\mathbb E\,\left.\frac{d^2}{dh^2}m_i(h)^2\right|_{h=0},
$$
this probes a local response without repeating state selection in a uniform field. The order of operations is relevant if state weights change.

For even $p=2,4$ and $1\le n\le p-1$ define
$$
 J_n^{(p)}=\mathbb E\left[(2n-1)C^{p-n+1}M^{n-1}
 -4n C^{p-n}M^n+(2n+1)C^{p-n-1}M^{n+1}\right]. \tag{1}
$$
$J_1^{(2)}=G_B$. Each monomial $C^{p-k}M^k$ is directly estimable using $p-k$ replicas with the pair $S_i S_j$ and $2k$ further independent replicas, $k$ for each one-site mean. This uses at most eight replicas and never divides by $C$.

## 2. Assumptions on shared excitations

Let $\lambda=r^{-\theta}$ with $\theta>0$ and absorb fixed temperature and stiffness factors into the scaled gap variables. Use a finite or countable collection of shared Ising flips of nonnegative reduced half-gaps $x_\ell$. At fixed disorder these are independent thermal signs of mean $\tanh x_\ell$. They act on both spins by the same parity. The remaining local factors have independent means $a,b\in[-1,1]$ and are thermally independent of those signs. Thus
$$
 C=ab,\qquad M=C Z,\qquad Z=\prod_\ell\tanh^2 x_\ell. \tag{2}
$$
Randomness or dependence of $a,b$ and the gap set across samples is allowed. Only the moment description (2) is needed. For infinitely many flips one can take the limit of the stated moments. For application as an approximation it suffices that the errors in the expectations of (1) are $o(\lambda^2)$, for example by mean absolute errors $o(\lambda^2)$ in both $C,M$. Such accuracy is a substantive extra assumption.

Define $f_n(x)=1-\tanh^{2n} x$, $f_0=0$. The weighted first, unordered second and unordered third factorial measures $\nu_{p,k}$ use weight $C^p$ and sum over all subsets of $k$ distinct indices, before disorder averaging. Symmetrize the arguments within each subset with total weight one. Assume for the indicated $p$:
$$
 \begin{split}
 \nu_{p,1}(dx)&=(\lambda A_{p,r}-\lambda^2 B_p x)\,dx+o(\lambda^2),\\
 \nu_{p,2}(dx\,dy)&=\lambda^2 D_p\,dx\,dy+o(\lambda^2),\\
 \int f_1^{\otimes3}\,d\nu_{p,3}&=o(\lambda^2).
 \end{split}\tag{3}
$$
Here an error measure is small in total variation integrated against $f_1$ or $f_1^{\otimes2}$, respectively. The leading amplitude $A_{p,r}$ is bounded and may drift with $r$. The common pair density $D_p$ is nonnegative. In particular it contains the combinatorial factor for **unordered** pairs. The coefficient $B_p$ need not be positive unless specified. The conditions allow correlated gaps, provided the joint density is regular enough near the two-gap origin and triple events are smaller. They rule out a concentration along a diagonal on the thermal scale.

For instance, take a fixed finite set of independent gaps $x_\ell=U_\ell/\lambda$ with bounded densities $g_\ell$ of $U_\ell\ge0$ differentiable from the right at zero, and $C$ independent of these gaps. Then
$$
 A_{p,r}=\mathbb E C^p\sum_\ell g_\ell(0),\quad
 B_p=-\mathbb E C^p\sum_\ell g_\ell'(0^+),\quad
 D_p=\mathbb E C^p\sum_{\ell<j}g_\ell(0)g_j(0).
$$
To check (3) use the local expansion for $x<\delta/\lambda$ and exponential decay of $f_1$ beyond that point. A smooth flat density at zero satisfies the hypotheses. A sum over scales $x_\ell=U_\ell/(\lambda w_\ell)$ with identical independent $U_\ell$ and $0<w_\ell\le1$, $\sum w_\ell<\infty$, works too. Replace $g_\ell(0),g_\ell'(0^+)$ by $w_\ell g(0),w_\ell^2g'(0^+)$. The single-density remainders are uniformly bounded by a constant times $\lambda^2 w_\ell^2 x$ before integration, using boundedness away from the expansion region. Product densities are dominated after scaling by a constant times the product of the corresponding weights.

## 3. Expansion including the pair coefficient

Let
$$
 I_n=\mathbb E[C^p(1-Z^n)],\qquad
 a_n=\int_0^\infty f_n(x)\,dx,\qquad
 b_n=\int_0^\infty x f_n(x)\,dx .
$$
All three vanish at $n=0$. The first two terms of inclusion-exclusion for $1-\prod_\ell(1-f_n(x_\ell))$ have a nonnegative remainder bounded by the sum over triples of the products. This follows pointwise from the union bounds for independent Bernoulli variables with the given probabilities. Since $0\le f_n\le n f_1$, (3) gives
$$
 I_n=\lambda A_{p,r}a_n-\lambda^2(B_p b_n+D_p a_n^2)+o(\lambda^2). \tag{4}
$$
This uses no disorder independence. The countable case follows by monotone limits of each nonnegative sum.

With $t=\tanh x$ and harmonic numbers $H_j$ ($H_0=0$),
$$
 a_n-a_{n-1}=\frac1{2n-1},\qquad
 b_n-b_{n-1}=\int_0^1 t^{2n-2}\operatorname{arctanh}(t)\,dt
 =\frac{\log2+H_{n-1}/2}{2n-1}.
$$
For the second identity integrate by parts using primitive $(t^{2n-1}-1)/(2n-1)$, then split $(1-t^{2n-1})/(1-t^2)$ into $1/(1+t)$ plus $t(1-t^{2n-2})/(1-t^2)$.

By (1)–(2), $J_n^{(p)}=(2n-1)(I_n-I_{n-1})-(2n+1)(I_{n+1}-I_n)$. The entire $A_{p,r}$ term cancels for every $n$. The two remaining differences give
$$
 \boxed{\displaystyle
 J_n^{(p)}=\lambda^2
 \left(\frac{B_p}{2n}+\frac{4n D_p}{4n^2-1}\right)+o(\lambda^2).}
 \tag{5}
$$
In particular
$$
 G_B(r)=r^{-2\theta}\left(\frac{B_2}{2}+\frac{4D_2}{3}\right)+o(r^{-2\theta}).
$$
The numerical $1/2$ uses $x$ exactly as the argument of $\tanh$ and a density on the positive half-line. Even if $B_2=0$, a nonzero $D_2$ suffices. With a single excitation and a flat density both coefficients can vanish. An exact amplitude cancellation for a rising density is also possible. If a lower-order nonanalytic correction is present in the first density, (3) must be modified.

## 4. A falsifiable comparison at fixed distance

Write $J_n=J_n^{(4)}$. Solving (5) at $n=1,2$ and testing $n=3$ gives
$$
 \begin{split}
 20J_2-8J_1&=\lambda^2 B_4+o(\lambda^2),\\
 \tfrac{15}4(J_1-2J_2)&=\lambda^2 D_4+o(\lambda^2),\\
 J_1-16J_2+21J_3&=o(\lambda^2).
 \end{split}\tag{6}
$$
In particular $J_2/J_1$ has a limit between $2/5$ and $1/2$ if $B_4,D_4\ge0$ and at least one is nonzero. The flat-density pair mechanism gives $2/5$ and the isolated-slope mechanism $1/2$. The last line divided by $J_1$ then tests the joint ansatz without knowledge of $\theta$. A successful test cannot uniquely identify a microscopic mechanism.

Since $C^2\ge C^4$ and the same flip collection is used, $D_2\ge D_4$ by testing the pair measures with $f_1^{\otimes2}$. Thus if $B_2\ge0$,
$$
 \liminf_{r\to\infty} r^{2\theta}
 \big[G_B-5(J_1-2J_2)\big]\ge0.
$$
This bound does not assume that the weighted gap distributions in the $p=2$ and $p=4$ channels coincide.

## 5. Same marginal gaps, different powers

Take $a=b=1$ and two thermally independent flips. First use independent $U_1,U_2$ uniform on $[0,1]$, with $x_i=U_i/\lambda$. Equation (5) gives $G_B\sim 4\lambda^2/3$. Now take $U_2=U_1$ with unchanged marginal law. The thermal signs are still independent at fixed disorder, but $Z=\tanh^4 x_1$. Consequently
$$
 G_B=\lambda\int_0^{1/\lambda}
 \left(1-4\tanh^4 x+3\tanh^8 x\right)\,dx
 =\lambda(4a_2-3a_4)+o(\lambda)
 =\frac{32}{105}\lambda+o(\lambda).
$$
The pair condition in (3) fails. This example rules out inferring the doubled exponent from gap scale and smooth one-flip marginals alone. It does not represent an alternative solution of the three-dimensional Ising model.

The unresolved step is to establish the law of common low-gap excitations and the accuracy of (2) in the selected EA ensemble. A general pair of spins need not obey (2). For instance $M/C$ can fall outside $[0,1]$. Droplets affecting only one site, correlations within the local background and repeated use of the same effective gap can all matter. Applying (5) to an already combined gap and then adding an independent pair term would double count.

## 6. An inverse criterion using only the selected Ising ensemble

The following equivalence tests the first cancellation without postulating flips, an effective gap variable, or (2)–(3). It also explains the choice of the higher replica probes. Suppose $\mathbb E|K|=O(\lambda)$ for some scale $\lambda\to0$ and extend (1) to all even $p\ge2$ and $1\le n\le p-1$. On the compact square $[-1,1]^2$ define a signed measure by
$$
 \int F\,d\mu_r=\frac{1}{2\lambda}\mathbb E
 \left[K\{F(C,M)-F(-C,-M)\}\right].
$$
This symmetrizes the law before weighting by the signed covariance. Let $\eta_r$ be its first-coordinate marginal. Define a second signed measure via
$$
 \int F\,d\widetilde\mu_r
 =\int\eta_r(dc)\int_0^1 F(c,ct^2)\,dt.
$$
Then all the $J_n^{(p)}$ are $o(\lambda)$ **if and only if**
$\mu_r-\widetilde\mu_r$ converges weakly to zero against every continuous test. The marginal itself need not converge. Thus a universal squared-uniform ratio occurs in the signed, covariance-weighted tests if the full hierarchy cancels. No such conclusion follows from cancellation of the breather alone.

To prove the assertion, fix odd degree $d=p-1$ and set $h_k=\int c^{d-k}m^k\,d\mu_r$ for $0\le k\le d$. Factoring $K=C-M$ in (1) gives exactly
$$
 J_n^{(p)}/\lambda=(2n-1)h_{n-1}-(2n+1)h_n .
$$
Consequently cancellation for that degree is equivalent to $h_k=h_0/(2k+1)+o(1)$ for all its $k$. These are precisely the moments of $\widetilde\mu_r$ up to $o(1)$. Even total degrees vanish for both signed measures by oddness under simultaneous inversion. Both total variations are bounded by $\mathbb E|K|/\lambda$, so polynomial approximation on the compact square proves the claim.

In particular for every fixed $\epsilon>0$, define $W=\{(c,ct^2): |c|\le1,\ 0\le t\le1\}$. Full first-order cancellation implies
$$
 \mathbb E[|K|\ \mathbf 1_{\{\operatorname{dist}((C,M),W)>\epsilon\}}]
 =o(\lambda).
$$
Indeed multiply an inversion-even continuous cutoff that vanishes on $W$ and equals one at distance at least $\epsilon$ by $\operatorname{sgn}(c-m)$. This test is continuous because $W$ includes the diagonal. Its integral against $\widetilde\mu_r$ is zero. This provides a direct falsification test on local thermal moments even when individual excitations cannot be separated. It says nothing about a residual mass right on the diagonal or the second-order coefficient unless further assumptions are supplied.

## Verification

[Code](check.py) and [output](check_output.txt) compare a local tilt to an exact two-spin expectation on a small selected Ising system, check the rational projections, and integrate both independent and coincident gap examples. They do not measure an EA exponent.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
