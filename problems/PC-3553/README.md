# PC-3553 · A logarithm-free upper bound with exponential tails for macroscopic flips

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003553/) · [Chatterjee, Theorem 4 and Corollary 2](https://arxiv.org/pdf/2301.04112) · [Pei, two-dimensional preprint](https://peabrane.github.io/files/macroscopic-flips.html) · [Review of the gauge argument, Ch. 6](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf)

**Partial result.** For all three stated boundary conventions and fixed $d\ge2$,
$$
 \Pr(F_L>u)\le C_d\exp[-c_d(Lu^2)^d]\qquad(0<u\le4).
$$
Consequently $\mathbb E F_L^p=O_{d,p}(L^{-p/2})$ for every fixed $p>0$. Conversely if $m$ is the number of bonds,
$$
 \Pr(F_L\ge 2a)\ge \exp[-m(\sqrt{2/\pi}\,a+a^2/2)]\qquad(a>0).
$$
This gives an order $L^{-d}$ lower bound for the mean and every fixed interior quantile. The powers do not match.

The upper bound removes a logarithm from the quoted all-dimensional estimate. In two dimensions Pei's separate preprint claims a stronger little-oh in probability. If that result is used, uniform integrability from the tail above yields the same little-oh in every fixed positive moment norm. The argument here is independent of that claim. I combine Chatterjee's gauge idea with a bounded Gaussian perturbation and a high-order overlap bound.

## 1. A stationary bond perturbation with bounded jumps

For $0<h\le1$ place bins $[ih,(i+1)h)$ on the line, $i\in\mathbb Z$. Pair consecutive bins, choosing uniformly between the two possible alternating matchings. Given a standard normal value $J$, resample $J'$ from its normal law conditional on the matched pair containing it. Then $|J'-J|\le2h$. The conditional expectation operator $P$ is the average of two orthogonal projections, hence a positive self-adjoint contraction. It fixes the Gaussian law and commutes with reflection.

On odd functions its operator norm is at most $1-ch^2$ for an absolute $c>0$. Here are details. Write $w_j$ for the Gaussian mass of bin $j\ge0$ and $m_j$ for the mean of an odd $f$ there. Put $m_{-1}=0$ for the following half-line estimates only. The energy $\langle f,(I-P)f\rangle$ dominates the summed within-bin variances weighted by bin mass, and also
$$
 c_1\sum_{j\ge0}w_j(m_j-m_{j-1})^2.
$$
Indeed each adjacent pair occurs with probability one half. Between two bins the variance coefficient before this half is the product of masses divided by their sum, at least half the smaller mass. At zero the actual two means are $-m_0,m_0$. For $W_j=\sum_{i\ge j}w_i$, one has $W_j\le Cw_j/h$. In fact the mass of bin $j+\ell$ is at most $w_j e^{-(\ell h)^2/2}$ by shifting the Gaussian density on the positive half-line. Therefore
$$
 \sum_{j\ge0} w_j m_j^2
 =\sum_{j\ge0} W_j(m_j^2-m_{j-1}^2)
 \le \frac{C}{h}
 \left(\sum_{j\ge0}w_j(m_j-m_{j-1})^2\right)^{1/2}
 \left(\sum_{j\ge0} w_j m_j^2\right)^{1/2}.
$$
Cauchy-Schwarz and $w_j\le w_{j-1}$ for $j\ge1$ justify the inequality and absolute convergence. Including the negative half and the within-bin variances proves the norm claim.

## 2. Overlap concentration using separated sites

Independently couple every bond by this kernel. Denote the two ground states by $\sigma,\sigma'$ and put $X_i=\sigma_i\sigma'_i$ at the $n$ unfixed sites. Ties other than global inversion have probability zero. In the free or periodic model choose any orientation, since we only use even products and absolute overlap.

For a set $A$ of an even number of unfixed sites, $f_A(J)=\prod_{i\in A}\sigma_i$ changes sign under a gauge flip of incident couplings at exactly the unfixed vertices in $A$. In the orthogonal decomposition of functions of the bonds into even and odd parts in each coordinate, a nonzero component of $f_A$ must therefore have its set of odd edges with odd degree precisely at $A$ among the unfixed sites. This follows by applying the incident reflection to each component. Boundary vertices are unrestricted. The product kernel preserves these components. On one with $k$ odd edges its norm is at most $(1-ch^2)^k$.

If sites in $A$ have graph distance at least $r$ from one another and from any pinned sites, with $r\ge6$, then $k\ge c_2r|A|$. Indeed each such vertex has a path of odd edges to another odd-degree vertex by the handshaking lemma in its component. Its first $\lfloor r/3\rfloor$ steps lie in disjoint balls about the chosen vertices. Thus
$$
 0\le\mathbb E\prod_{i\in A}X_i
 =\langle f_A,P^{\otimes m}f_A\rangle\le \rho^{|A|},
 \qquad \rho=e^{-c_3 h^2 r}.
$$

Take $r=\lceil C_0/h^2\rceil$ for a large enough constant that $r\ge6$ and $\rho\le1/16$. For any separated class $S$ of size $s$, expanding the even terms gives
$$
 \mathbb E\cosh\!\left(\lambda\sum_{i\in S}X_i\right)
 \le(\cosh\lambda+\rho\sinh\lambda)^s
 \le e^{s(\lambda^2/2+\rho\lambda)}\qquad(\lambda>0).
$$
With $\lambda=1/8$ the probability of absolute class sum above $s/4$ is at most $2 e^{-s/64}$.

When $L h^2$ exceeds a sufficiently large dimensional constant, discard the sites within distance less than $r$ of the pinned boundary, at most $n/16$ sites. Color the remaining sites into $q\le C_d r^d$ separated classes by greedy coloring of the distance graph. Classes smaller than $n/(16q)$ together contain at most $n/16$ sites. If the total absolute overlap $|\sum_i X_i|$ exceeds $n/2$, large classes violating their $s/4$ bound must together contain at least $n/8$ sites. By bounding the expected total size of violating large classes and applying Markov,
$$
 \Pr\!\left(\left|\sum_i X_i\right|>n/2\right)
 \le16\exp[-n/(1024q)]\le C_d\exp[-c_d(Lh^2)^d].
$$
For smaller $Lh^2$ enlarge the prefactor. This avoids a union-bound loss depending on the number of colors.

On the complementary event, the disagreement set is macroscopic. Its energy excess at $J$ is at most $2\sum_{e\in\partial A}|J'_e-J_e|$ by minimality at $J'$. Thus $F_L\le4h$. Set $h=u/4$ to obtain the upper tail. Integrate up to $u=4$. For the remainder use $F_L\le2\max_e|J_e|$ and Cauchy-Schwarz with the exponentially small probability at four. This proves the moment estimates.

## 3. A translated ground-state region for the lower bound

Identify each spin assignment with its bond-product vector $s$ and let $G(J)=\max_s J\cdot s$. Up to null sets the regions $C_s$ of maximizers partition the disorder space. For any other assignment $s'$,
$$
 s\cdot(s-s')=2\#\{e:s_e\ne s'_e\}.
$$
Translate $C_s$ by $a s$. Throughout the translated region $s$ is the maximizer and every nontrivial cut costs at least $2a$ per changed bond. Conversely, enforcing this property for **all** cuts permits subtraction of $a s$ while retaining the maximizer. These translated regions are disjoint up to null sets. Their total Gaussian mass is exactly
$$
 e^{-ma^2/2}\mathbb E e^{-aG(J)}
 \ge \exp[-ma^2/2-a m\sqrt{2/\pi}],
$$
by change of variables, Jensen and $G\le\sum_e |J_e|$. The macroscopic test only asks for a subset of the cuts, proving the lower bound. Bonds with two pinned endpoints may be included as constant coordinates. No inference about the sharp macroscopic scale follows from the all-cut identity alone.

Run `python -I -B -X utf8 check.py` for a finite-bin operator check and exhaustive translated-region tests on small free and pinned graphs.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
