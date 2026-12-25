# PC-3088 · A two-way microscopic test for the exponent of the unsmoothed spin width

**Partial result.** At fixed couplings the following is an equivalence, with no monotonicity assumption on the signed second moment. Write $M(x)$ for the cumulative mass built below by finite-range current commutators following [Qian and Yu, #4378](https://github.com/OpenRSI-Foundation/physics-commons/issues/4378). Fix $0<p<2$. Then
$$
 \frac1\chi\sum_x x^2 C(x,t)\asymp t^p
 \quad\Longleftrightarrow\quad
 M(x)\asymp x^{2/p-1}. \tag{1}
$$
The comparison is up to positive constants for every sufficiently large argument. Diffusive width is exactly the case of mass comparable to $x$, whereas width comparable to $t^{2/3}$ is exactly the case of mass comparable to $\sqrt{x}$. This includes oscillating amplitudes with no limiting coefficient. There is a uniform crossover version and a finite-prefix certificate for individual times.

The [earlier proof](https://github.com/QingyunQian/OpenProblemHunter/tree/34159b4307ee0bbd52af39c56f8f79db00b20e23/problems/PC-003088-current-mass) gives a limiting diffusion coefficient for asymptotically linear mass and a separate small-momentum criterion for Gaussian scaling. I use its current-string reduction. Here the object is the **order** of sharp-time growth with a converse and estimates on finite windows. No inverse spectral continuity theorem is needed. This answers a conditional microscopic part. I cannot verify the asymptotic mass assumptions for a genuinely nonintegrable model here, establish that integrability breaking forces a particular exponent, or infer a KPZ profile. See the [spin transport question](https://arxiv.org/abs/2306.11540) and [coupled-chain crossover study](https://arxiv.org/abs/2501.08866).

## 1. Definitions

Use a bounded finite-range translation-invariant spin Hamiltonian with finite cell dimension, the zero-bias tracial state and a centered on-site charge component $q$ of susceptibility $\chi=\langle q^2\rangle>0$. Take its centered current satisfying $\dot q_j=j_{j-1}-j_j$, with tracial squared norm per cell of the uniform current $K>0$. This inner product sums centered overlaps over relative translates. Normalize the translation sum of $j$ to a unit vector. Write $\mu$ for its probability spectral measure for $\mathcal L=[H,\cdot]$ on the line. It is symmetric by traciality. The positive off-diagonal Lanczos coefficients $b_1,b_2,\ldots$ are computed on this vector (zero diagonal). Assume nontermination. Finite termination gives either bounded or ballistic second moment according to absence or presence of a zero atom, by the formula below.

Put
$$
 m_0=1,\quad m_n=\prod_{j=1}^n b_{2j-1}^2/b_{2j}^2,\quad
 \ell_n=(m_n b_{2n+1}^2)^{-1},\quad x_n=\sum_{j<n}\ell_j,\qquad
 M(r)=\sum_{x_n\le r}m_n .
$$
Let
$$
 V(t)=K^{-1}\sum_x x^2 C(x,t),\qquad
 A(t)=\int\frac{t^2}{1+t^2\omega^2}\,d\mu(\omega).
$$
As in #4378, continuity of the charge and the variational principle give
$$
 V(t)=\int\frac{2(1-\cos\omega t)}{\omega^2}\,d\mu,\qquad
 A(t)^{-1}=\inf_{u_0=1}
 \left(\sum_n\frac{|u_{n+1}-u_n|^2}{\ell_n}+t^{-2}\sum_n m_n|u_n|^2\right). \tag{2}
$$
For the first identity take the squared norm of integrated current at momentum $k$, use the density difference and divide by $|1-e^{ik}|^2$, then let $k\to0$. The product trace and finite-time locality justify the second derivative. For the second, minimize $\|\mathcal L f\|^2+t^{-2}\|f\|^2$ at zeroth component one. Odd entries may be zeroed. Put $f_{2n}=(-1)^n\sqrt{m_n}u_n$. Finite sequences suffice since the current has an exponential spectral moment near zero by the connected-commutator factorial estimate in #4378, making polynomials a graph core. In particular all coefficients are thermodynamic at each fixed order.

## 2. Two resistance inequalities and the sharp-time issue

If $x_\infty=\sum\ell_n<\infty$, telescoping to the vanishing tail of a finite test in (2) gives $A(t)\le x_\infty$. Moreover $\sum m_n=\infty$ in that case. Otherwise both independent zero-frequency Jacobi solutions would be square summable at infinity (their even and odd squared amplitudes are respectively $m_n$ and $\ell_n$), contradicting the limit-point property. More directly, $\sum 1/b_{2n+1}=\sum\sqrt{m_n\ell_n}$ and $\sum 1/b_{2n+2}=\sum\sqrt{m_{n+1}\ell_n}$ would both be finite, while $b_j\le C(j+1)$ since the derivation on words of support $O(j)$ has row and column sums $O(j)$ in a tensor-product operator basis. For the row bound use self-adjointness and the same column bound at the output length. Thus neither growth condition in (1) can hold.

For $x_\infty=\infty$, every $r>0$ gives
$$
 \frac1{1/r+M(r)/t^2}\ \le A(t)\ \le 4\max\{r,t^2/M(r)\}. \tag{3}
$$
For the left inequality sample the tent $(1-x/r)_+$ at the mass points. Interpolation cannot increase its Dirichlet integral. For the right inequality either the gradient cost is at least $1/(4r)$ or every mass point through $r$ has $|u_n|\ge1/2$ by Cauchy–Schwarz.

At sharp time the multiplier may vanish repeatedly. The following inequalities bypass this issue for any $B>1$,
$$
 \frac{11}{12B^2}\big[A(Bt)-2A(t)\big]\le V(t)\le5 A(t),\qquad
 \frac14 A(t)\le\frac1t\int_0^t V(v)\,dv\le5A(t). \tag{4}
$$
Indeed for $|\omega t|\le1$ the sharp multiplier is at least $11t^2/12$, while outside this interval the multiplier of $A(Bt)$ is at most twice that of $A(t)$. For the upper estimate use $\min(t^2,4/\omega^2)$. For the average use $1-\operatorname{sinc} u\ge u^2/8$ through $|u|=2$ and at least $1/2$ beyond.

## 3. Equivalence and crossover

More generally let $F$ be continuous increasing and unbounded with inverse $T$, and for $B\ge1$ and large $t$ suppose
$$
 c B^{p_-}\le F(Bt)/F(t)\le C B^{p_+},\qquad 0<p_-\le p_+<2.
$$
Then
$$
 V(t)\asymp F(t)\iff A(t)\asymp F(t)\iff M(r)\asymp T(r)^2/r . \tag{5}
$$
For the first equivalence use the average and upper estimates in (4) in one direction, and choose $B$ a sufficiently large **fixed** constant to make $A(Bt)\ge3A(t)$ in the other. For the second, insert $r=F(t)$ in (3) to obtain sufficiency. For necessity suppose $c_1F\le A\le C_1F$. At $r=8 C_1 F(t)$ the left estimate forces $M(r)\ge (7/8)t^2/(C_1F(t))$. At $r=c_1F(t)/8$ the right estimate forces $M(r)\le 4t^2/(c_1 F(t))$. At either constant multiple of $F(t)$ the inverse $T(r)$ is comparable to $t$ by the scaling hypothesis. Each choice covers every large $r$. This proves (5), giving (1) by taking $F(t)=t^p$.

For a family with uniform local bounds, fixed support sizes, $K$ bounded below and $K/\chi$ bounded above and below, use a scale $t_*\ge1$ and $R=t_*^{4/3}$. The following comparisons are equivalent with uniform constants for all large arguments,
$$
 V(t)\asymp\min(t^{4/3},t_*^{1/3}t),\qquad
 M(r)\asymp\max(\sqrt r,r/\sqrt R). \tag{6}
$$
Indeed the suggested $F$ has uniform scaling indices $1,4/3$ and its inverse gives the displayed mass law. In the averaging step the initial bounded time interval is controlled by $V(v)\le v^2$. This provides a microscopic test for both sides of a putative crossover. In particular a sixth-power time window would correspond to a mass crossover at the eighth inverse power of the perturbation. These are equivalences of inequalities throughout the windows, not assertions that such a window exists.

## 4. Finite prefixes

To bracket $A(t)$ after computing $b_1,\dots,b_{2n}$, start with $r_n=0$ for the lower bound and $r_n=t^2/m_n$ for the upper. For $j=n-1,\ldots,0$ replace
$$
 r_j=\left(m_j/t^2+1/(\ell_j+r_{j+1})\right)^{-1}.
$$
The answers are the two values of $r_0$. This is elimination of the quadratic form (2) from its right end with a pinned last node or with the tail deleted. These operations increase or decrease the minimum, respectively. No convergence hypothesis is required for the brackets. In (4) use a lower bound at $Bt$ and upper at $t$ to certify a sharp lower bound from a single finite prefix.

Run `python -IB check.py`. The exact arithmetic example uses Pauli exchange strengths 3 and 1 on first and second neighbors and $q=Z$. It computes eight thermodynamic coefficients by eliminating the preceding direction using a rational projection, with primitive integer vectors at each stage. The first two match #4378. It compares six- and eight-coefficient brackets and outputs down-rounded lower bounds on the actual signed second moment, in millionths. A zero reported lower bound is inconclusive.
