# A finite odd-sector return with a rigorously growing time interval

[Parity masses and the commutator bound](../../advance/lanczos/README.md) · [Amplitude equivalence](../../advance/inverse.md) · [Exact coefficients](../../further/jacobi_output.txt) · [Check](check.py) · [Results](check_output.txt)

Consider the current $j=(S_0\times S_1)^z$ of the infinite XXX chain in the product trace, $H=\sum_i S_i\cdot S_{i+1}$, $S_i=\sigma_i/2$, $\mathcal L=[H,\cdot]$. Its tracial variance is $m_0=1/8$. The zero-bias derivative of the sharp-wall transfer is
$$
 V(t)=\left\|\int_0^t e^{iv\mathcal L}j\,dv\right\|_2^2 .
$$
The results here concern real time, with no spatial profile hypothesis and no smoothness assumption on the Lanczos coefficients. They establish convergence **to the evolving transfer** on increasing time intervals. They do not establish that the rescaled transfer has a limit.

## 1. Result

Write $J$ for the self-adjoint Jacobi representation starting at $e_0=j/\sqrt{m_0}$, with zero diagonal and positive off-diagonals $b_1,b_2,\ldots$. Let $J_N$ be its first $N$ rows and columns, starting at zero. Use the notation
$$
 w_j=\prod_{i=1}^j (b_{2i-1}/b_{2i})^2,\qquad
 x_n=\sum_{j<n}\frac{1}{b_{2j+1}^2 w_j},\qquad M_n=\sum_{j\le n}w_j .
$$
The empty product is one. Define
$$
 V_N(t)=m_0\langle e_0,F_t(J_N)e_0\rangle,\qquad
 F_t(\lambda)=2(1-\cos(t\lambda))/\lambda^2,\quad F_t(0)=t^2 .
$$
For even $N=2n$ the odd-coordinate vector
$$
 a_n=\sum_{j<n}\frac{(-1)^j}{b_{2j+1}\sqrt{w_j}} e_{2j+1}
$$
satisfies $J_{2n}a_n=e_0$ by direct multiplication. In particular
$$
 V_{2n}(t)=2m_0\big[x_n-\operatorname{Re}\langle a_n,e^{itJ_{2n}}a_n\rangle\big].
                                                                    \tag{1}
$$
At odd size $2n+1$ the alternating null vector has even coordinates $(-1)^j\sqrt{w_j}$ and norm $\sqrt{M_n}$. Consequently
$$
 V_{2n+1}(t)\ge m_0t^2/M_n,\qquad V_{2n}(t)\le 4m_0 x_n .
$$

**Growing-time theorem.** Fix $0<\alpha<1$ and $0<\kappa<\tfrac57(1-\alpha^2)$. For all sufficiently large $N$,
$$
 \sup_{0\le t\le\kappa(\log N)^2}|V(t)-V_N(t)|
 \le \exp[-c_{\alpha,\kappa}N^\alpha(\log N)^2].                  \tag{2}
$$
Thus both parities track the same physical curve up to an explicitly growing time. This also bounds the influence of **any** self-adjoint Jacobi tail sharing the first $N$ coefficients, with no quantitative estimates on later entries. The asymptotic onset in (2) is unspecified. The finite certificate in Section 4 has no such qualification.

## 2. Weighted propagation along the Jacobi chain

For background on propagation in a nonuniform Jacobi chain and the need for a round trip in a return-amplitude estimate, see [Matsuura, Kawamura, Salfi and Iso, arXiv:2608.27399, pp. 2–3](https://arxiv.org/pdf/2608.27399#page=3). We use an inverse hyperbolic sine weight and the XXX product bound below. In particular, no positive uniform lower bound or finite uniform upper bound on all hoppings is required here.

Fix $\eta>0$, let $D_0=0$ and put
$$
 D_k=\sum_{j=1}^k\operatorname{arsinh}(\eta/b_j).
$$
For the full evolution and every finite section containing $e_k$ one has
$$
 |\langle e_k,e^{itJ} e_0\rangle|\le e^{2\eta |t|-D_k}.
$$
Indeed use the diagonal weight with entries $\exp(D_{\min(j,k)})$. Conjugation of $iJ$ by this weight gives a generator whose Hermitian part has off-diagonals of modulus at most $\eta$, with zero diagonal. Its upper bound in quadratic form is $2\eta$. The differential norm estimate follows by integration. On the full domain the weight is a scalar plus a finite diagonal perturbation, and its commutator with $J$ is bounded. Thus the argument is valid without a bound on the entire Jacobi matrix.

Delete just the edge $b_N$ between $N-1$ and $N$. Duhamel's formula for the return to zero has one full propagator from $N$ and one truncated propagator to $N-1$. The other orientation is zero on the truncated side. The difference in return amplitudes is bounded by
$$
 |t|b_N \exp(2\eta |t|-D_N-D_{N-1}).
$$
Since $F_t(\lambda)=2\int_0^t(t-v)\cos(v\lambda)\,dv$, the following bound holds at every finite $N$ and $t\ge0$.
$$
 |V(t)-V_N(t)|\le \frac{m_0}{3}t^3 b_N
                     \exp(2\eta t-D_N-D_{N-1}).                  \tag{3}
$$
The two traversals of the distance to the boundary are essential to the time constant.

To bound the distance set $a=7/10$, $h_j=a j/\log(j+1)$ for $j\ge1$. By the [weighted-block commutator proof, Section 2](../../advance/lanczos/README.md) for every $\epsilon>0$,
$$
 S_k=\sum_{j=1}^k \log(b_j/h_j)\le C_\epsilon+\epsilon k .
$$
This is a one-sided product control. The function $v\mapsto\operatorname{arsinh}((\eta/h_j)e^{-v})$ is convex, with derivative $-d_j$ at zero, $d_j=\eta/\sqrt{\eta^2+h_j^2}$. Its tangent and summation by parts using decreasing $d_j$ give
$$
 D_k\ge \sum_{j\le k}\operatorname{arsinh}(\eta/h_j)-C_\epsilon-\epsilon\sum_{j\le k}d_j
 \ge (1-\epsilon)\sum_{j\le k}\operatorname{arsinh}(\eta/h_j)-C_\epsilon .
$$
The second inequality uses $z/\sqrt{1+z^2}\le\operatorname{arsinh} z$ for $z\ge0$. This bound is uniform in $\eta$. Take $\eta=N^\alpha$, $k=N-1$ or $N$. Retain only indices $j\ge\lceil N^\alpha(\log N)^2\rceil$, on which $\eta/h_j=o(1)$ uniformly. The sum of $\log(j+1)/j$ over this range is $(1-\alpha^2+o(1))(\log N)^2/2$ by integral comparison. Hence
$$
 \liminf_{N\to\infty}\frac{D_{N-1}}{\eta(\log N)^2}
 \ge\frac{1-\alpha^2}{2a}=\frac57(1-\alpha^2).
$$
Use $b_N\le C(N+1)$ by locality in (3) to obtain (2).

## 3. A single finite-matrix test for the amplitude

Fix any $\kappa\in(0,5/7)$, and $t_n=\kappa\log^2(2n)$. The criterion is
$$
 C_n=\frac{2m_0}{t_n^{2/3}}
      \big[x_n-\operatorname{Re}\langle a_n,e^{it_nJ_{2n}}a_n\rangle\big]
       \longrightarrow c\in(0,\infty).
                                                                    \tag{4}
$$
This is equivalent to the existence of a positive finite common limit of $M_{n-1}/x_n^2$ and $M_n/x_n^2$. Its value is then
$$
 A=\frac12\big[4c\,\Gamma(5/3)\Lambda\big]^{-3},
 \qquad \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).
$$
Indeed (2) with sufficiently small $\alpha>0$ implies $C_n-V(t_n)/t_n^{2/3}\to0$. For any $t$ between consecutive sample times, $|\sqrt{V(t)}-\sqrt{V(t_n)}|\le\sqrt{m_0}|t-t_n|$ by the unitary integral. Here $t_{n+1}-t_n=O(\log n/n)$, so convergence in (4) implies convergence for all real times by taking square roots. The reverse implication is immediate. Now apply the [two-sided string theorem](../../advance/inverse.md).

In particular (2) rules out an error from the unobserved tail on the stated time scales. There is no corresponding bound here for the difference between the evolving $C_n$ and its prospective asymptotic value. A finite list of values cannot distinguish all the continuations described in the [prior construction](../../advance/inverse.md).

## 4. A rational certificate at the available depth

There is a separate finite inequality for every $t\ge0$.
$$
 |V(t)-V_N(t)|\le \frac{2m_0 t^{2N+2}}{(2N+2)!}\prod_{j=1}^N b_j^2 .   \tag{5}
$$
For clarity, the monic polynomial $P_N(\lambda)=\det(\lambda I-J_N)$ obeys $P_N(J)e_0=(\prod_{j=1}^N b_j)e_N$ by the recurrence. Its zeros are simple real numbers by self-adjointness and cyclicity of $e_0$ in the finite section. Interpolate $F_t$ and its first derivative there by a polynomial of degree at most $2N-1$. Repeated Rolle interpolation bounds the absolute error by $\sup |F_t^{(2N)}| P_N^2/(2N)!$. Differentiating the integral in Section 2 bounds the supremum by $2 t^{2N+2}/[(2N+1)(2N+2)]$. The two return laws agree on polynomials through degree $2N-1$ because an outward and return path crossing the omitted edge takes at least $2N$ steps. Integrating the error gives (5).

The [script](check.py) uses the first twelve exact squared coefficients. It works in the basis $(\prod_{j=1}^k b_j)e_k$, so both the finite matrix and the diagonal metric are rational. For the first $K=64$ cosine terms under the integral the additional error is at most
$$
 \frac{2m_0t^{2K+2}}{(2K+2)!}(4\max_{j<N} b_j^2)^K
$$
by the finite row norm bound and Taylor's theorem through the next odd order. All endpoints in the [table](check_output.txt) are rounded outwards. In particular
$$
 0.3862417838\le V(3)\le0.3862419179,\qquad
 0.4747914514\le V(4)\le0.4750287977 .
$$
These are finite-time enclosures in the infinite chain. They are not estimates of $c$. Run the check with Python 3, keeping assertions enabled.
