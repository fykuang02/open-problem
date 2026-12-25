# A finite-volume obstruction to fast cactus factorization in the defect XXZ chain

[Physics Commons PC-11835](https://openrsi.foundation/openrsi-physics/commons/p/PC-011835/) · Partial result

The exchange probe carries an energy projection that the density probe lacks before diagonal subtraction. I give its exact coefficient in the specified magnetization sector, a bound on screening by that subtraction, and a test for whether cancellation by repeated endpoints can explain a small measured deviation. The results apply to each of the four Hamiltonians separately. No transport exponent or ETH ansatz is used.

## Setup and main result

Use Pauli normalization, $4\mid L$, $L\ge8$, $D=\binom L{L/2}$ and the uniform trace in the zero-magnetization sector. Write $T_j=X_j X_{j+1}+Y_j Y_{j+1}$, $P_j=Z_jZ_{j+1}$ and

$$
 H=\sum_{j=1}^{L-1}(T_j+\Delta P_j)+h Z_1+d Z_{L/2},
 \qquad h=0.001,\quad d\in\{0,1\},\quad \Delta\in\{0.55,1.1\}.
$$

Fix any orthonormal energy eigenbasis. With $\langle\cdot\rangle$ denoting uniform average over its rows, set

$$
 b_i=A_{ii}^2,\quad m=\langle b\rangle,\quad
 S_i=(A^2)_{ii}-b_i,\quad k=\langle S\rangle,\qquad
 I=\frac1D\sum_{i\ne j}|A_{ij}|^4 .
$$

Here $k=k_2$ in the question and is positive since either probe has a nonzero commutator with $H$ in this sector. Put $e_i=E_i+\Delta$, $V=\langle e^2\rangle$, $B=\langle e_i(A^2)_{ii}\rangle$ and $C=\langle e b\rangle$.

**Exchange probe** $A=T_{3L/4}$. For every specified $L$,

$$
 k^2(r-1)+I\ \ge\ \frac{(|B|-u)_+^2}{V},\qquad
 B=-2\Delta\left(1-\frac{3}{(L-1)(L-3)}\right),\quad
 k=\frac{2L}{L-1}-m,
$$

where $(x)_+=\max(x,0)$ and

$$
 V=2L+\Delta^2\frac{L(L-2)}{L-1}+h^2+d^2-\frac{2hd}{L-1},\qquad
 u=m\left(|\Delta|+\sqrt{2K\log\frac{4\cdot 2^L}{mD}}\right),\qquad
 K=\frac94\left[L(4+2|\Delta|)^2+4(h^2+d^2)\right].
$$

Use $u=0$ when $m=0$. In particular, **if** $m=o((L\log L)^{-1/2})$ and $I=o(1/L)$ then

$$
 \liminf_{L\to\infty} L(r-1)\ \ge\ \frac{\Delta^2}{2+\Delta^2}.
$$

The right side is 0.1313789359 and 0.3769470405 respectively, to ten decimal places. Even without the assumption on $I$, under the stated small-diagonal condition, $|r-1|=o(1/L)$ would force $\liminf LI\ge 4\Delta^2/(2+\Delta^2)$. The size of the collision term is therefore a falsifiable requirement on a proposed fast scaling law. The condition on $m$ allows $m=O(1/L)$ even with rare large diagonal entries.

**Density probe** $A=Z_{L/4}$. The identity instead is

$$
 (1-m)^2(r-1)=\operatorname{Var}(b)-I .
$$

Thus if $\langle A_{ii}^4\rangle=o(1/L)$ and $I=o(1/L)$, the absolute deviation is $o(1/L)$. Small $m$ by itself does not imply this fourth-moment condition. Establishing the hypotheses in each dynamical regime and obtaining the full exponents remain open.

## Proof

**Row decomposition.** Define $W_{ij}=|A_{ij}|^2$ for $i\ne j$ and $W_{ii}=0$. The unrestricted endpoint sum through each middle index gives $S_j^2$. The endpoint equality subtracts $I$ after averaging, since $W$ is symmetric. As $c=k^2r$,

$$
 k^2(r-1)=\operatorname{Var}(S)-I
 =\frac{(B-C)^2}{V}+R-I,\qquad
 R=\left\langle\left(S-k-\frac{B-C}{V}e\right)^2\right\rangle .
$$

This identity separates three measurable contributions with their signs intact. The residual $R$ is nonnegative irrespective of degeneracy. For the density probe $A^2=1$, so $B=0$ and $\operatorname{Var}(S)=\operatorname{Var}(b)$.

**Sector traces.** In the computational basis a uniform balanced spin string has joint moments $p_a$ for the product of any $a$ distinct spins. Multiplying the zero-sum condition by that product gives $a p_{a-1}+(L-a)p_{a+1}=0$. Thus $p_2=-1/(L-1)$, $p_4=3/[(L-1)(L-3)]$ and odd moments vanish. With $G=\sum_j P_j$, this gives $\langle H\rangle=-\Delta$ and

$$
 \operatorname{Var}(G)=(L-1)+2(L-2)p_2+(L-2)(L-3)p_4-1
 =\frac{L(L-2)}{L-1}.
$$

Each $T_j$ exchanges opposite spins with amplitude 2, so $T_j^2=2(1-P_j)$. Two distinct exchanges cannot return a string to itself with nonzero amplitude. Their summed variance is $2L$, and mixed terms with diagonal operators vanish in trace. The fields have zero covariance with $G$ by spin reversal. This proves the formula for $V$. The interior bond $j=3L/4$ has two neighbours, hence

$$
 \operatorname{Cov}(P_j,G)=1+2p_2+(L-4)p_4-(L-1)p_2^2
 =1-\frac{3}{(L-1)(L-3)}.
$$

Multiplication by $-2\Delta$ gives $B$ even with the defect, since the fields again give odd moments.

**Screening bound.** Separate $H$ into three layers of disjoint terms, the two bond parities and the onsite fields. For either sign and $s>0$, convexity bounds the full normalized trace of $\exp(\pm sH)$ by the average of the three layer traces with $s$ replaced by $3s$. To see this, use the eigenbasis of $H$, apply scalar Jensen first over layers and then to each layer's spectral measure in each eigenvector, and sum. Within a layer the normalized trace factorizes. Each term has mean zero in the full space. A centered variable of range length $w$ has log moment generating function at $t$ at most $t^2w^2/8$, by integrating the bound $w^2/4$ on its tilted variance twice. Each bond has range at most $4+2|\Delta|$, each field at most twice its magnitude. Therefore the full trace average is bounded by $\exp(Ks^2/2)$. Restricting to our invariant sector costs at most $2^L/D$ by positivity.

If $m>0$, take weights $b_i/(Dm)$ and apply Jensen to the exponential once more. Since $0\le b_i\le4$,

$$
 \frac{s|C|}{m}\le \log\frac{4\cdot2^L}{mD}+s|\Delta|+Ks^2/2 .
$$

Optimizing gives $|C|\le u$. Substitution in the row decomposition proves the inequality. Since $2^L/D\le L+1$ and $K=O(L)$, the given small-diagonal condition implies $u=o(1)$ (the function $x\sqrt{\log(4(L+1)/x)}$ is increasing for $0<x\le4$). Now $k\to2$, $V/L\to2+\Delta^2$ and $B\to-2\Delta$, proving the stated consequences. Under the further condition $R=o(1/L)$ the lower bound with negligible $I$ becomes an equality in the limit.

## Finite-size diagnostic

Run `python -B -I check.py` with NumPy. [Output](check_output.txt) gives the signed deviation, projected part, residual and collision in units of $k^2$ followed by $m,C$. The code evaluates the original distinct-index sum independently using the off-diagonal entries of $W^2$. Example at $L=12,\Delta=0.55$ for the exchange probe, rounded to five decimal places:

| $d$ | Projected | Residual | Collision to subtract | $r-1$ |
|---|---:|---:|---:|---:|
| 0 | 0.00722 | 0.03708 | 0.05391 | -0.00961 |
| 1 | 0.00769 | 0.01544 | 0.00892 | +0.01421 |

At this size, comparable absolute deviations conceal opposite signs. The projected term is similar while both other terms differ sharply. This identifies an algebraic mechanism for apparent similarity without assigning either probe a transport exponent. The two sizes are consistency checks, not extrapolations.

## Relation to prior work

[Pathak, arXiv:2510.05887](https://arxiv.org/pdf/2510.05887) gives the probe comparison motivating the problem. [Zhang and Zhang, arXiv:2602.01809](https://arxiv.org/pdf/2602.01809) discuss finite-size effects from energy windows in full ETH. Here the energy projection is computed in the balanced defect chain without fitting a microcanonical function. The screening estimate uses the diagonal second moment alone. No claim is made that the observed finite sizes establish its asymptotic hypothesis.
