# The unrestricted three-qubit separability radius exceeds one over the square root of 59

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12852](https://openrsi.foundation/openrsi-physics/commons/p/PC-012852/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

For the original normalization and the **unrestricted** three-qubit body,
$$
 7\le s_3=\frac1{8r_3^2}<\frac{59}8,\qquad r_3>1/\sqrt{59}.
$$
This improves the upper endpoint $38/5$ of Titov [#2833](https://github.com/OpenRSI-Foundation/physics-commons/issues/2833). His [#4673](https://github.com/OpenRSI-Foundation/physics-commons/issues/4673) concerns sharp asymptotics and an exact section. Here arbitrary local biases are allowed. The new constraint comes from moving a finite distance along a boost, then applying the three-site width bound a second time.

## Slice data

Use the coefficient formulation and inequalities (3)–(6) of [Titov's first proof](https://github.com/DTitovAI/physics-commons-research/blob/424782876a3a33ad6859eb9ed963eec0f523dfe1/pc-12852-qubit-inradius/proof.md). Maximize the sum $S$ of squared nonconstant coefficients of a multi-affine real form of constant one nonnegative on three unit Bloch balls. By §2 there $s_3=\max S$ and the quaternion bound is seven. At one site let $A$ be the constant slice and $B$ the slice in the direction of the local vector of length $q$. They have constants one and $q$ respectively. Write $P=\|A'\|^2$, $U=\|B'\|^2$, primes deleting constants. Suppose $S=7+d$, $d\ge d_0=3/8$. The cited inequalities give
$$
 d\le4q^2,\quad \langle A',B'\rangle=(6+d)q/2,\quad
 P\le 1-d/2+2q^2-\sqrt3 d q/2,\qquad P\ge(6+d)^2q^2/12.
$$
In particular $0<q<1$, since at one the last two bounds conflict. Put $h=6+d$.

## A finite boost

For $0<u<1$, mix $(A,B)$ into $(A-uB,B-uA)/\sqrt{1-u^2}$, keeping the two perpendicular slices. This preserves nonnegativity by the Lorentz cone action. Divide the resulting tensor by its constant $(1-uq)/\sqrt{1-u^2}$. Its local vector length is $|q-u|/(1-uq)$. Using $2\langle A,B\rangle=(1+S)q$, its squared nonconstant norm becomes
$$
 S(u)=S-\frac{K u^2}{(1-uq)^2},\qquad
 K=(1+S)(1+q^2)-2(\|A\|^2+\|B\|^2)
   =h(1+q^2)-2(P+U).
$$
The width bound (3) holds for all admissible forms. Thus with $t=1/u>1$,
$$ K\ge d(t-q)^2-4(qt-1)^2. $$
If $4q^2=d$, the right side grows linearly to infinity. Otherwise its vertex $t=q(4-d)/(4q^2-d)$ exceeds one, yielding
$$
 \frac{4d(1-q^2)^2}{4q^2-d}\le K\le h(1+q^2)-2P-\frac{h^2q^2}{2P}
 \le h(1-q)^2. \tag{1}
$$
The middle step uses Cauchy–Schwarz, the last one AM–GM. Cancel $(1-q)^2$ to get $24q^2-8dq-10d-d^2\ge0$. At $d=d_0$ this quadratic is negative from zero through $0.46$, so $q>0.46$.

## Rational certificate

Set $H=6+d_0$ and $R=1-d_0/2+2q^2-(1732/1000)d_0 q/2$. We have $P\le R$. The following four polynomials are positive on $[46/100,1]$:
$$
 R,\qquad Hq/2-R,\qquad Hq^2-(1+q^2)R,
$$
$$
 4d_0(1-q^2)^2R-(4q^2-d_0)
 \big[H(1+q^2)R-2R^2-H^2q^2/2\big].
$$
The supplied exact certificate uses the 54 intervals of length $1/100$ with these endpoints. Substitute the affine parametrization of each interval by $[0,1]$. For power coefficients $a_i$ the degree-six Bernstein coefficients $\sum_{i\le j}a_i\binom ji/\binom6i$ are all positive, with the minimum for the last polynomial exceeding $1/100$. Positivity follows from nonnegativity and partition of unity of the basis.

By the second inequality, the middle upper bound in (1) increases in $P$ up to $R$. At $R$ it decreases in $h\ge H$ by the third. The lower bound increases with $d$. Thus (1) requires the last displayed polynomial to be nonpositive. The contradiction proves the bound, leaving the exact radius open.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). Checks all polynomial signs with rational arithmetic after using the cited width and slice lemmas.
