# An exponential matched-suffix estimate for Born-weighted histories with a fixed propagator

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-12621](https://openrsi.foundation/openrsi-physics/commons/p/PC-012621/).

## Experiment and a finite test

Run two independent histories with the same initial state and fixed unitary $U$. Use their Born probabilities. Condition on their Hamming distance $d$ in an arbitrary early prefix, on agreement in the next $m$ labels, and on a prescribed common final sector $f$. The matched string is random, not fixed. Denote the final normalized overlap magnitude by $Z$. Ignore empty conditioning events.

After the first matched label, the two vectors belong to the same sector $s$. Work from arbitrary unit vectors $x,y$ there. Write $K_{js}=\Pi_j U|_{\mathcal H_s}$, and $K_w$ for path products starting in $s$. Put

$$
 q=\max_s\sum_j\|\wedge^2 K_{js}\|^2,\qquad
 b_h=\min_{s,x,y}\sum_{|w|=h}\|K_w x\|^2\|K_w y\|^2 .
$$

Use unit vectors in these minima. Let $a_f$ be the corresponding minimum with a fixed length $p\ge1$ and last outcome $f$. The test is $b_h>q^h$, $a_f>0$, and positive one-step survival $b_1>0$. All are finite polynomial optimization or singular-value conditions. For $m\ge p$ there are $m$ remaining steps including the final one. Writing $m=lh+r+p$ with $0\le r<h$ gives

$$
 E[1-Z^2\mid d,\text{ match},f]
 \le \frac{q^m}{b_h^l b_1^r a_f}.
$$

Indeed for each word the numerator after multiplication by the product Born weight is exactly $\|\wedge^2 K_w(x\wedge y)\|^2$, by the two-vector Gram determinant. Summing even without restricting the final label bounds it by $q^m$. The denominator is bounded below by applying the successive tests to normalized vectors at each block start. Multiply by the original prefix weights and sum. There is no reciprocal probability of the early shell in the result. For $p=1$ and equal-dimensional invertible blocks, $a_f>0$ automatically. The law of $Z$ is within the displayed amount of the point mass at one in Wasserstein-1. The distance between the laws on any two populated shells is at most twice this amount. This does not bound their total variation.

## A dimension-flexible weak-coupling construction

Let $D_0=D_1=n\ge2$, $0<a<1/8$ and choose distinct positive $s_i$ increasing with $s_1=a/4$ and $a/2\le s_2<\cdots<s_n\le a$ (for $n=2$ take $s_2=a$). Set $S=\operatorname{diag}(s_i)$, $C=\sqrt{I-S^2}$ and

$$
 U=\begin{pmatrix}R&0\\0&R\end{pmatrix}
 \begin{pmatrix}C&-S\\S&C\end{pmatrix},
 \quad A=RC,\quad B=RS .
$$

Here $R$ is a sufficiently small generic real rotation of the identity. Staying gives $A$ and switching gives $\pm B$. Take the time step to be one and the Hermitian logarithm continuous near the identity. The intersector block of the Hamiltonian is $O(a)$ by the convergent log series compared with $\operatorname{diag}(R,R)$. The eigenvalues $\lambda_i$ of $A$ are positive, real and distinct near $R=I$ by simplicity. Write $\ell$ for a real unit left eigenvector for $\lambda_1$ (the largest), and $v_i$ for right eigenvectors.

The exterior bound is $q=(1-s_1^2)(1-s_2^2)+s_n^2s_{n-1}^2$. At the identity $\lambda_1^4-q=(1-s_1^2)(s_2^2-s_1^2)-s_n^2s_{n-1}^2>a^2/8$. Choose the rotation close enough to retain this last strict bound. We can also require $\ell B v_i\ne0$ for every $i$. Indeed $B=A D'$ where $D'=C^{-1}S$ has distinct diagonal entries. For $i=1$ nonvanishing holds already at the identity. For $i>1$ rotate the $(1,i)$ plane. Since $\ell v_i=0$, we have $\ell D'v_i=(D'_{ii}-D'_{11})\ell_i(v_i)_i$ in that plane, nonzero for small nonzero rotations. Thus the finitely many real analytic nonvanishing conditions hold simultaneously on a dense open subset of a small neighborhood.

Take $h_0=2n-1$. The rows $\ell B A^j$ for $0\le j<h_0$ have every $n$ rows independent. In the right eigenbasis this follows from the nonzero factors $\ell B v_i$ and the generalized Vandermonde determinant on distinct positive eigenvalues: a linear dependence would give a real polynomial with at most $n$ nonzero terms and $n$ distinct positive roots, contrary to Descartes' rule. Independence persists over the complex numbers. For any two unit vectors at most $2n-2$ rows vanish on at least one. There is consequently a strictly positive minimum

$$
 b_*=\min_{x,y}\sum_{j=0}^{h_0-1}
 |\lambda_1^{h_0-1-j}\ell BA^j x|^2
 |\lambda_1^{h_0-1-j}\ell BA^j y|^2 .
$$

The rows here are exactly the left projections of the one-switch words. Following them by $v$ stays proves $b_{h_0+v}\ge b_*\lambda_1^{4v}$. For $m\ge h_0+1$ take $v=m-1-h_0$, reserve one last step for the chosen final label, and get

$$
 E[1-Z^2\mid d,\text{ match},f]
 \le \frac{\lambda_1^{4(h_0+1)}}{s_1^4 b_*}
       (q/\lambda_1^4)^m
 \le \frac{\lambda_1^{4(h_0+1)}}{s_1^4 b_*}\exp(-a^2m/8).
$$

Also $b_h>q^h$ for some finite $h$ by the same estimate. The strict finite tests persist under arbitrary sufficiently small unitary perturbations, without the equal-block symmetry, with possibly changed rates. The explicit exponent above is for the displayed family. The growing prefactor and the need to reach the finite test length matter for comparisons at large $D$.

## Prior work and scope

Denis Titov [#8768](https://github.com/OpenRSI-Foundation/physics-commons/issues/8768) computes arbitrary finite shell laws and obtains qualitative long-history results for uniformly counted histories. I address the distinct product Born experiment by an exterior-power transfer estimate and an explicit construction that controls postselection on every populated early shell.

[Strasberg et al.](https://arxiv.org/abs/2601.19703) discuss the history question. [Maassen and Kümmerer](https://arxiv.org/abs/quant-ph/0505084) give background on trajectory purification. Here paths are reweighted by a second history having the same outcomes.

The condition is sufficient. Weak mixing between sectors by itself does not imply the test. I do not prove chaotic level statistics of the example, a result for all chaotic Hamiltonians, or a rate for uniform history counting.

## Verification

The example checks a weak-coupling instance, the rank test and the finite-word identity relating the conditional overlap defect to the exterior square. Run `python -B -X utf8 check.py` with Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
