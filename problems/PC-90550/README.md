# PC-90550 · Microscopic counting bounds and energy shifts for real stable Lévy matrices

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090550/) · [Original proposal #3873](https://github.com/OpenRSI-Foundation/physics-commons/issues/3873). **Partial result.** Use exactly the original normalization $H_{ij}=N^{-1/\alpha}Z_{ij}$, $0<\alpha<1$, with characteristic function $\exp(-|t|^\alpha)$ for the independent symmetric stable variables. For an interval $I$ at distance at least $e>0$ from zero write $Z=\operatorname{Tr}1_I(H)$ and $s=N|I|$. I obtain the following bounds uniformly in $N$:
$$
 \mathbb E Z\le C s,\qquad
 \mathbb E[Z(Z-1)]\le C(s^{2-\alpha}+s^2), \tag{1}
$$
where $C$ depends on $\alpha,e$. They apply on either side of the predicted mobility edge. The second power at small $s$ is strictly greater than one.

At every **nonzero** fixed energy in the question the unfolded processes are tight, and every subsequential limit is simple, stationary and of finite intensity. Furthermore, averaging the observation point over any shifts of at most $N^\gamma$ mean spacings, for $\gamma<(2-\alpha)/4$, can be removed in the limit. Neither identification of the intensity with one nor GOE or Poisson convergence is proved. The argument does not treat zero.

For context see [Aggarwal, Bordenave and Lopatto](https://arxiv.org/pdf/2210.09458), [the central GOE regime](https://arxiv.org/abs/1806.07363), [the counting estimate in Bordenave and Guionnet](https://link.springer.com/content/pdf/10.1007/s00440-012-0473-9.pdf#page=6) and [the extreme spectrum](https://arxiv.org/abs/math/0405090). I do not use the root equation or assume eigenvector localization. The main device is an entrywise dilation with random cutoffs controlling the **discarded absolute row sums**, followed by one-row deletion.

## 1. A truncated scale derivative

For each independent coordinate $X$ use the representation
$$
 X=N^{-1/\alpha}\sqrt{2V}\,g,
 \qquad g\sim N(0,1),\qquad
 \mathbb E e^{-uV}=e^{-u^{\alpha/2}},
$$
with independent scales and Gaussians. Indeed, for $p=\alpha/2$, take $V$ to be the sum of points of a Poisson process on $(0,\infty)$ of intensity $p v^{-1-p}dv/\Gamma(1-p)$. The small points have finite expected sum and the large points are finite in number almost surely. The Poisson Laplace formula and integration by parts give the displayed transform, then Gaussian conditioning gives the required characteristic function. Also $\Pr(V>v)\le C v^{-p}$ by bounding $1-e^{-V/v}$ from below on that event. Consequently
$$
 \mathbb E[(1+g^2)1_{\{|X|\ge t\}}]\le C N^{-1}t^{-\alpha}\quad(t>0) \tag{2}
$$
by conditioning on $g$.

Fix a smooth $0\le\chi\le1$ equal to zero below $1/2$ and one above 1. The cutoff $r=r_{ij}$ will depend on all entries except $X=H_{ij}$, $i\le j$. Define $A_{ij}=A_{ji}=X\chi(|X|/r)$, and let $P=1_I(H)$. For this proof take $I$ positive, using symmetry for negative intervals. Write $Z_i=\operatorname{Tr}1_I(H^{(i)})$ for the minor obtained by deleting row and column $i$. For either $w_i=1$ at all sites or $w_i=Z_i$ at all sites, we claim
$$
 \left|\mathbb E\sum_i w_i\sum_j A_{ij} P_{ij}\right|
 \le C |I| N^{-1}\sum_{i,j}\mathbb E[w_i r_{ij}^{-\alpha}]. \tag{3}
$$

To prove this, let $f(t)=\int_{-\infty}^t1_I(u)\,du$. For $i\ne j$ the derivative of $\operatorname{Tr}f(H)$ in $X$ is $2P_{ij}$, while on the diagonal it is $P_{ii}$. These identities hold almost everywhere by spectral calculus. Fixed endpoint eigenvalues have probability zero by the continuous entry laws and the determinant polynomial. For each ordered pair, $w_i$ is constant as $X$ varies. Subtract from $\operatorname{Tr}f(H)$ its value with $X$ set to zero. The resulting difference is bounded by $2|I|$ by rank interlacing integrated over the interval. Conditional Gaussian integration by parts against $g\chi(|X|/r)$ replaces $X\chi(|X|/r)$ times the derivative by the difference times
$$
 (g^2-1)\chi(u)-u\chi'(u),\qquad u=|X|/r .
$$
Bound this by $C(1+g^2)1_{\{|X|\ge r/2\}}$ and apply (2). This proves (3).

For clarity, integrability of the individual derivative terms also follows directly. With other entries fixed, $X\mapsto\operatorname{Tr}f(H)$ is Lipschitz with total variation at most $2|I|$. At almost every energy $t$ the polynomial $\det(H-t)$ in $X$ has degree at most two and is not identically zero. The eigenvalue count above $t$ can change at its roots by at most their multiplicity, because a kernel of dimension $k$ forces at least order $k$ in the determinant by multilinearity. Integrate this variation in $t\in I$, ignoring the finitely many endpoint spectra of each fixed partition when computing variation. The conditional Gaussian density times $|X|$ is bounded uniformly in its scale, so the absolute derivative integrals are finite. Equivalently one may first integrate on bounded boxes and pass to the limit.

## 2. Choosing the cutoff

For $0<b\le1$ and each ordered pair define
$$
 t_{i,j}=\max\left\{t\in[0,b]:\ \sum_{k\ne j}\min(|H_{ik}|,t)\le b\right\},
 \qquad r_{ij}=\min(t_{i,j},t_{j,i}) .
$$
They are positive and do not depend on the entry being scaled. Put $B=H-A$. Deterministically
$$
 \max_i\sum_j |B_{ij}|\le 2b. \tag{4}
$$
Indeed among the nonzero discarded portions in row $i$ choose a largest original magnitude $|H_{ij}|=m$. Since $m\le r_{ij}\le t_{i,j}$, this term costs at most $b$ and the remaining discarded magnitudes total at most $\sum_{k\ne j}\min(|H_{ik}|,m)\le b$. The empty row costs zero.

For $0<t<b$,
$$
 \Pr(r_{ij}<t)\le 2\exp(-b/t+C_\alpha t^{-\alpha}). \tag{5}
$$
In one row the expected sum of the truncated magnitudes is at most $C_\alpha t^{1-\alpha}$ by integrating (2), where $\alpha<1$ is important. Exponentiate the sum divided by $t$, use independence within the row and $e^u\le1+(e-1)u$ on $[0,1]$, then use Markov's inequality and a union bound. All these estimates also work on any principal minor retaining the original normalization $N^{-1/\alpha}$.

## 3. Counting one and two levels

First use a fixed $b_0<\min(1,e/8)$. Then (5) gives a uniform bound on $\mathbb E r_{ij}^{-\alpha}$. With $w_i=1$ the left expression before expectation in (3) is at least $(e-2b_0)Z$, since $\operatorname{Tr}HP\ge e Z$ and (4) gives $\|B\|\le2b_0$. This proves the first bound of (1), also for every $Z_i$ by the same argument for minors.

Now use $w_i=Z_i$ and any $0<b\le b_0$. Since $Z-1\le Z_i\le Z+1$ and $(HP)_{ii}\ge e P_{ii}$,
$$
 \sum_i Z_i (AP)_{ii}\ge e Z(Z-1)-2b Z(Z+1).
$$
In fact $\sum_i|(BP)_{ii}|\le 2b Z$ by expanding $P$ in orthonormal eigenvectors and bounding each quadratic expression in the absolute matrix entries by (4). Let $X_2=\mathbb E Z(Z-1)$. Absorbing $2b X_2$ and applying (3) gives
$$
 X_2\le C b s+C s\max_{i,j}\mathbb E[Z_i r_{ij}^{-\alpha}]. \tag{6}
$$
It is important that $r_{ij}$ and $Z_i$ need not be independent. We have
$$
 \mathbb E Z_i^2\le C(X_2+s)
$$
by using $Z_i\le 2Z$ when $Z\ge1$ and $Z_i\le1$ otherwise, together with both first-moment bounds. Thus at fixed $b_0$, Cauchy–Schwarz and (5) yield $X_2\le C s+C s\sqrt{X_2+s}$, hence $X_2\le C(s+s^2)$.

For $0<s\le1$ take $b=b_0s^{1-\alpha}$. Choose a small fixed $c>0$ so for $0<t\le cs$ the right side of (5) is at most $2\exp[-b/(2t)]$. This is possible since $t^{1-\alpha}\le c^{1-\alpha}s^{1-\alpha}$. Consequently
$$
 \mathbb E[r_{ij}^{-2\alpha}1_{\{r_{ij}<cs\}}]\le C_m s^m
$$
for every fixed $m>0$, by tail integration (substitute $b/(2t)$, whose lower limit is a constant times $s^{-\alpha}$). On the complement $r_{ij}^{-\alpha}\le (cs)^{-\alpha}$. Combining the first moment of $Z_i$ there with Cauchy–Schwarz and the preliminary second moment on the exceptional event gives
$$
 \mathbb E[Z_i r_{ij}^{-\alpha}]\le C s^{1-\alpha}.
$$
Equation (6) proves (1).

## 4. Removing moving energy centers

Fix $E\ne0$ with $0<\rho=\rho_\alpha(E)<\infty$, and put $x_j=N\rho(\lambda_j-E)$. For any bounded, nonnegative, compactly supported Lipschitz function $f$,
$$
 \sup_{|v|\le N^\gamma}
 \left|\mathbb E e^{-\sum_j f(x_j+v)}
      -\mathbb E e^{-\sum_j f(x_j)}\right|\to0
 \qquad\left(0\le\gamma<\frac{2-\alpha}{4}\right). \tag{7}
$$
The density used here is always the same fixed $\rho$.

Use a new deterministic cutoff $r=N^{-1/2}$ and $A$ as in Section 1. Let $t=v/(N\rho E)$ and transform every entry by $X\mapsto X+tA_{ij}$. Conditional on its scale this is the Gaussian transformation $g\mapsto g'=g(1+t\chi(u))$. The derivative is $1+t(\chi(u)+u\chi'(u))$ and is positive for large $N$. The relative entropy of the transformed Gaussian law with respect to the original is
$$
 \mathbb E_g\left[(g'^2-g^2)/2-\log(dg'/dg)\right].
$$
The linear term vanishes by Gaussian integration by parts. The remainder is bounded by $C t^2\mathbb E_g[(1+g^2)1_{\{|X|\ge r/2\}}]$. Averaging over scales and adding entropies over coordinates bounds the joint relative entropy by $C N t^2 r^{-\alpha}=O(N^{2\gamma-1+\alpha/2})=o(1)$. Thus total variation between the transformed matrix law and the original tends to zero by Pinsker and projection.

The error $B=H-A$ is now a symmetric matrix of centered independent upper entries bounded by $r$. For each integer $m\ge2$, (2) yields $\mathbb E |B_{ij}|^m\le C_m N^{-1}r^{m-\alpha}$. Hence for each fixed integer $k\ge1$,
$$
 \mathbb E\operatorname{Tr}B^{2k}\le C_k N r^{(2-\alpha)k}.
$$
Indeed a surviving closed walk uses $\ell\le k$ distinct unordered edges each at least twice and at most $\ell+1$ vertices. Its entry moment product is bounded by $C_k N^{-\ell}r^{2k-\alpha\ell}$. There are at most $C_k N^{\ell+1}$ labelings, including diagonal steps. Markov with large fixed $k$ gives $N^\gamma\|B\|\to0$ in probability.

The transformed matrix differs from $(1+t)H$ by $-tB$, so its ordered unfolded levels differ uniformly from $(1+t)x_j+v$ by $o_{\Pr}(1)$. On a bounded test window the relevant original coordinates satisfy $|x_j|=O(1+|v|)$ and $|t x_j|=o(1)$ there. By (1) the number of original levels within a fixed enlargement of this shifted window is tight uniformly in $v$. Lipschitz comparison and boundedness of the Laplace functionals give (7).

The first bound of (1) implies local tightness and absence of atoms at deterministic endpoints in any subsequential limit. Partition a bounded unfolded interval into cells of width $h$. The second bound of (1) bounds the probability of two points in some cell by $C(h^{1-\alpha}+h)$. Passing to the limit and then shrinking $h$ proves simplicity. Finally (7) gives stationarity and allows an independent random shift supported in that range to be removed, including uniform averaging over the range. These conclusions leave the limiting process undetermined.

[Checks](check.py) · [Output](check_output.txt) · [Record](log.md). The tests cover the deterministic row and interlacing inequalities and the conditional scale derivative. They do not test a mobility-edge prediction by simulation.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
