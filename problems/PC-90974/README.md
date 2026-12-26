# PC-90974 · A half-swap bound for repeated backflow of two fermions

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090974/) · [Zhang and Cui's proposal, #8697](https://github.com/OpenRSI-Foundation/physics-commons/issues/8697) · [Their reduction and tensor estimate, Sections 2–10](https://github.com/DelicateNorman/fermion-backflow-windows/blob/05bff28c2ba10e2e6de1613e7a493f93a86bbad1/proof.tex)

**Partial result.** With the proposers' common-schedule variational reduction, I improve their upper bound from $(12)^{1/4}$ to
$$
 \limsup_{M\to\infty}\frac{C_2(M)}{C_1(M)}
 \le (8833/900)^{1/4}<1.769973.
$$
This leaves the proposed 1.709 ceiling open. The new inequality is uniform on the full analytic function space. It bounds the *joint* loss forced by orthogonality, beyond using contractivity on three symmetric products separately.

## Input and scope

For $s>0$ use $\mathcal H_s$ with orthonormal basis $\sqrt{a_j(s)}z^j$, where $a_j(s)=(s)_j/j!$ with the rising factorial. Use normalized circle measure. In particular $a_j(1/2)=4^{-j}\binom{2j}j$, and $\mathcal H_1$ has the analytic $L^2$ norm. Take any $w\ge0$ of $L^2$ norm one and the form on $\mathcal H_{1/2}$ given by $\int w |F|^2$. I use the proposers' identification of the limiting ratio with the supremum over $w$ of $\sqrt{\lambda_1}+\sqrt{\lambda_2}$ for the two largest form eigenvalues. The proof below is independent of the schedule-to-circle argument. I have not independently certified all estimates in that reduction. For background see [repeated backflow](https://arxiv.org/abs/2505.13184), [two identical particles](https://arxiv.org/abs/2412.07898) and [single-window fermionic bounds](https://hexagonmath.org/pdf/2612.07503v1).

Multiplication $\mathcal H_s\otimes\mathcal H_t\to\mathcal H_{s+t}$ is a coisometry. Indeed the row for degree $k$ has squared norm $\sum_{i+j=k}a_i(s)a_j(t)/a_k(s+t)=1$ by the binomial series and the rows have disjoint supports. This also proves $\|F\|_4\le\|F\|_{\mathcal H_{1/2}}$ by completion from polynomials. The form is compact by approximation of $w$ in $L^2$ by bounded weights and compactness of $\mathcal H_{1/2}\hookrightarrow L^2$, since $a_j(1/2)\to0$.

## A purity bound shared by the two orbitals

Take any orthonormal basis $F,G$ of the leading two-dimensional spectral subspace. Embed both by the adjoint of multiplication as symmetric unit tensors $f,g$ in $K\otimes K$ with $K=\mathcal H_{1/4}$. Let
$$
 P=|f\rangle\langle f|+|g\rangle\langle g|,\qquad Q=\operatorname{Tr}_2 P .
$$
Writing $A=|F|^2$, $B=|G|^2$, I claim
$$
 \|A+B\|_2^2\le\operatorname{Tr}Q^2. \tag{1}
$$
In fact, for any two unit functions $F,G$ with lifts $f,g$, including coincident functions, write $Q_f=\operatorname{Tr}_2|f\rangle\langle f|$ and likewise $Q_g$. The key inequality is
$$
 \|FG\|_2^2\le\operatorname{Tr}(Q_f Q_g).
 \tag{H}
$$
Summing over the four ordered pairs from the original orthonormal basis gives (1). Projecting onto the symmetric part of four factors alone would give the weaker $(6+4\operatorname{Tr}Q^2)/6$ in (1). The gain comes from refining the factors before the projection.

**Proof of (H).** Choose $m$ a positive multiple of four, and $J=\mathcal H_{1/(2m)}$. Lift $K$ isometrically into $J^{\otimes m/2}$ by the adjoint of multiplication. Applying this to each of the two factors of $f$ gives a unit tensor $\tilde f$ in $J^{\otimes m}$, and likewise $\tilde g$. By associativity this is exactly the lift from the $m$-fold multiplication, so each is symmetric in its $m$ slots. On $\tilde f\otimes\tilde g$ the $2m$-fold coisometry yields $FG$. The range of its adjoint lies in the totally symmetric tensors. Thus $\|FG\|_2^2$ is bounded above by the expectation of the totally symmetric projection $\Pi_{2m}$.

For $1\le i\le m$ let $S_i$ exchange the two slots labelled $i$ in the two groups. These commuting involutions have simultaneous signs. Write $S$ for the average of $\prod_{i\in I} S_i$ over subsets of size $m/2$, and $\Pi_+$ for the projection where every sign is positive. On a sign space with $d$ negatives, the eigenvalue of $S$ is
$$
 \frac{[z^d](1-z^2)^{m/2}}{\binom md}.
$$
Indeed the expected sign is unchanged if one fixes the half subset and randomizes the locations of the $d$ negative signs. The numerator then counts those choices with sign. At $d=0,m$ this eigenvalue is one because $m/2$ is even. For odd $d$ it is zero. For $d=2k$ in the interior the absolute values are $\binom{m/2}k/\binom m{2k}$. Consecutive ratios are $(2k+1)/(m-2k-1)$, so the interior maximum is $1/(m-1)$ at $k=1,m/2-1$. Therefore
$$
 \Pi_{2m}\le\Pi_+\le S+\frac{I}{m-1}.
$$
In the product state every half exchange has the same expectation by separate symmetry. Exchanging the first halves has expectation $\operatorname{Tr}(Q_f Q_g)$ by the partial trace identity for swaps. Indeed the first-half reduced operators are precisely the isometric images of $Q_f,Q_g$ under the same lift of $K$. This computation extends to the Hilbert space by finite-rank approximation or continuity of bounded swaps. It is independent of $m$. Letting $m$ grow proves (H).

Let $z_0=\|Q\|$ and let $u$ be its top unit eigenvector. For a symmetric unit tensor $f$, the weight of its reduced state on $u$ equals the expectation of half the number of tensor slots in $u$. This observable has top eigenvalue one on $u\otimes u$ and is at most $1/2$ on its orthogonal complement. Hence $z_0\le3/2$ by summing over the two orthogonal tensors. If $z_0\le1$ then $\operatorname{Tr}Q^2\le2$. Otherwise it is at most $z_0^2+(2-z_0)^2$. With $x=(z_0-1)_+$ this yields
$$
 \|A+B\|_2^2\le 2+2x^2,\qquad 0\le x\le1/2.
 \tag{2}
$$
Thus concentrations of two orthogonal orbitals cannot both saturate the unrestricted product estimate.

## A rotated basis and an unequal weighting

Choose the basis within the same subspace so $g\perp u\otimes u$. Put $Q_g=\operatorname{Tr}_2|g\rangle\langle g|$. Then $q=\langle u,Q_g u\rangle\ge x$ since the other tensor contributes at most one. In an orthonormal basis beginning with $u$, the symmetric coefficient matrix of $g$ has block form
$$
 \begin{pmatrix}0&v^{\mathsf T}\\v&C\end{pmatrix},\qquad \|v\|^2=q.
$$
The squared moduli of all two-by-two minors sum to $(1-\operatorname{Tr} Q_g^2)/2$, by the exterior square or Cauchy–Binet. Those with first row and first column already sum to $q^2$. Apply (H) to two copies of the rotated $G$. The rotation does not change $P$, $Q$ or $A+B$ and preserves membership in the range of the lift. This gives
$$
 \|B\|_2^2\le\operatorname{Tr} Q_g^2\le1-2x^2 .
$$
Also $\int AB\le1/2$ by multiplying the unit vector $(F\otimes G+G\otimes F)/\sqrt2$. Therefore for $1\le t\le\sqrt2$,
$$
 \begin{aligned}
 \|A+tB\|_2^2
 &\le 2+2x^2+(t-1)+(t^2-1)(1-2x^2)\\
 &\le 1+t+t^2/2 .
 \end{aligned}
$$
The last expression uses $x^2\le1/4$ since its coefficient is nonnegative.

Finally put $a=\int w A$, $b=\int w B$. Rotation keeps $a+b=\lambda_1+\lambda_2$ and gives $ab\ge\lambda_1\lambda_2$ by the two-dimensional determinant identity. Consequently
$$
 (\sqrt{\lambda_1}+\sqrt{\lambda_2})^4
 \le(\sqrt a+\sqrt b)^4
 \le(1+1/t)^2(a+tb)^2
 \le(1+1/t)^2(1+t+t^2/2).
$$
Setting $t=6/5$ proves the result. The proof covers arbitrary analytic orbitals, without imposing parity or a uniform schedule. It loses information when the multiplication projection is enlarged to the totally symmetric tensor space and in estimating the purity of the rotated orbital.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
