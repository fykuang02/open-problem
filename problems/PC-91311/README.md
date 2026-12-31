# A vacuum prefix estimate gives optimal local W-state verification from five billion qubits

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91311](https://openrsi.foundation/openrsi-physics/commons/p/PC-091311/) · [Work summary](log.md) · [Local check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This work awaits review.

## Claim and prior inputs

For **every integer $n\ge5\,000\,000\,000$** the finite-round LOCC optimum in PC-91311 equals $s_n/(1+s_n)$, $s_n=\sqrt{2n/(n-1)}$, using the existing protocol of [#14902](https://github.com/OpenRSI-Foundation/physics-commons/issues/14902). Its explicit bound was $10^{14}$. Together with [Yu, #13275](https://github.com/OpenRSI-Foundation/physics-commons/issues/13275) and #14902 this leaves $43\le n<5\,000\,000\,000$ unresolved here. See [Li et al.](https://arxiv.org/abs/2004.06873) for the verification setting.

I use the prior [sector criterion](https://github.com/JD-AI-Research-Labs/physics-commons-pc91311/blob/84138e105948a5ae7493ddd835ead4427fd7b359/sectors.md), [finite protocol and potentials](https://github.com/JD-AI-Research-Labs/physics-commons-pc91311/blob/84138e105948a5ae7493ddd835ead4427fd7b359/large.md), and the algebraic one-step expansion of its [threshold proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc91311/blob/84138e105948a5ae7493ddd835ead4427fd7b359/threshold.md). In particular the preparation routine and its certified limiting bounds are external inputs. I have not rerun that lottery search. The change is to use an average over prefixes **before** bounding coefficients, enabling much larger complex radii. A separate one-variable estimate controls the auxiliary mixing cost.

Use the notation of those files. Write $\kappa=\sqrt{\binom n2}$ and $a=1/(29\lceil\kappa/29\rceil)\le1.42/n$. The preparation fits since $41\lceil\kappa/29\rceil<n$. Ignore pre-entry burns in the error difference as their pass contribution is represented exactly by a pure $U$ term.

## Prefix lemma

Take $|T|\le t=1.4$ and $|U|\le u$, where $u=0.7$ or $0$. At the beginning of any specified dust step, let
$$
 P=\prod_{\rm finished}(1+Ty_i+Uy_i^2)
$$
on histories reaching that step. Include the selected launch site if already finished. Expectations below use **unconditional** vacuum probabilities, giving zero weight to absent histories. Then
$$
 \mathbb E|P|\le \exp((t^2+2u)n/(2\kappa))<M,\qquad
 M=11\ (u=0.7),\quad M=4.1\ (u=0).
$$
Indeed for fixed complex $z$ track the product of $|1+zy_i|^2$ at finished sites and $1+|z|^2d_i$ at fresh sites of mass $d_i$. A diagonal gamble preserves the conditional expectation by linearity in mass. At a finishing measurement $\mathbb E y_i=0$, $\mathbb E y_i^2=d_i$, so it also preserves that expectation. A burn decreases it on the vacuum path. Dropping stopped paths cannot increase the expectation. Thus at any such stopping line the expected product is at most $(1+|z|^2/\kappa)^n$. Factor each quadratic as $(1+z y)(1+w y)$ with $z+w=T,zw=U$. Apply Cauchy–Schwarz and $|z|^2+|w|^2\le t^2+2u$.

On a flight let $s$ be the sum of the current launch block and pair it with the history obtained by reversing that launch sign. The two probabilities agree. For the two prefix products $P_+,P_-$,
$$
 \frac{|P_+-P_-|}{2|s|}\le5\frac{|P_+|+|P_-|}{2}.
$$
For $|s|\ge1/5$ this is immediate. Otherwise the current block has same-sign coordinates of total absolute sum $|s|$. Its factors differ from one by quantities totaling at most $0.308$ in absolute value. Either product on that block has modulus at least $1-0.308$. Telescoping the sign changes bounds half the difference by $t |s|e^{0.308}$. Multiplication by the common earlier prefix proves the inequality.

## Local error constants

Here are details for extending the one-step estimate to these radii. In the notation of #14902, $K=W-D$, $C=T O$ and $F=R+sC+s^2B$. At a real base point $0\le D\le1$, $1\le K\le5$, $0\le Y\le K$, $|s|\le\sqrt5$. At rest replacing $Y$ by $Y_*=K-D+a$ also respects $Y_*\le K$ since $D\ge a$ before a step. Use polydisks of radius $1/4$ in $D,W$ with $Y$ fixed.

| $u$ | bound on $R$ and $A$ | bound on $C$ | bound on $B$ | local $L$ | signed $J$ |
|---|---:|---:|---:|---:|---:|
| 0.7 | 36 | 23 | 5 | 2800 | 320 |
| 0 | 13 | 6 | 2 | 850 | 101 |

To check the first three columns put $d=5/4$, $g=2.5$ for $u=0.7$ and $g=1$ otherwise. On each disk $|D|\le d$, $1/2\le|K|\le 11/2$, $|Y/W|\le4/3$ and $|W-vD|\ge1/2$ for real $0\le v\le1$. Thus $|\log(W/(W-vD))|\le2dv$. Use
$$
 D/K-\log(W/K)=(D^2/K)\int_0^1 (1-v)/(W-vD)\,dv
$$
and $|e^{vUD}|\le g$. In the prior expression $R=A+Y A_D$ the derivative is at fixed $K$. Its explicit formula is
$$
 A_D=\frac{D}{KW}(1+KT^2)+U e^{UD}-2(e^{UD}-1)/W .
$$
The bounds on $R,C,B$ therefore follow from
$$
 d^2(2+t^2)+\tfrac43d(2+t^2)+udg(1+2d)+5ug+\tfrac83(g-1),\qquad
 t[(1+5.5u)2d+ud+\tfrac43(1+ud)],\qquad 2+u(2d+4/3).
$$
Denote the first three table columns after $u$ by $R_0,C_0,B_0$. A derivative in a unit max-norm direction costs a factor four by Cauchy, and the remainder at shift at most $a\le10^{-4}$ after the linear term costs at most $17a^2$ times the disk bound.

In flight let $c=a/s$. The exact expansion in the threshold proof leaves
$$
 ac(TR_W+UC+C_W+TB)+E,\qquad |E|\le La^2.
$$
The bracket depends only on sign-invariant quantities, with modulus at most $4tR_0+uC_0+4C_0+tB_0<J$. To verify the remainder, put $r=2.24$, $\eta=0.01$. Use $|s|\le r$, $|c|\le\sqrt a\le\eta$, $sc=a$, $\mathbb E|1+Ty+Uy^2|\le1+t\sqrt a+ua\le1.01$ (here $a\le1.42/(5\cdot10^9)$). Each continuation has $|s+y|\le\sqrt5$ from the bound on the updated $K$. The Taylor remainders contribute at most $17(1.01)(R_0+r C_0+5B_0)a^2$. In the linearized expression given there the remaining three groups cost respectively, in units of $a^2$,
$$
 12uR_0,\qquad 8 C_0(t+\eta u),\qquad
 2u B_0+4 B_0[1+2(1+(r+\eta)t+0.001)].
$$
Indeed in the $R$ group use $|c(c-s)|\le2a$, in the $C$ group $sc^2=ac$, and in the $B$ group $s^2c^2=a^2$. Their sum including Taylor errors is below $L$.

At rest the lower move is the first-order Taylor approximation to $A(D,K)$ from $D-a$ at fixed $K$. For the upper move expand $(1+aU)(R'+aB')+aT C'$ at $Y_*$ as in #14902. The linear terms reduce to $-a^2\dot B$ where the dot holds $W$ fixed. The remainder plus this term in units of $a^2$ costs at most
$$
 17(1.001)R_0+4B_0+4uR_0+4.1(B_0+t C_0)+uB_0<L.
$$
Here $4.1$ bounds the first differences divided by $a$ relative to the disk bounds by the same series. Average the two moves using affinity in $Y$. The sink terminal value is exact.

## Final bounds

Weight each local error by its prefix. The paired signed term costs at most $5J M a^2$ in expectation since $ac=a^2/s$. The regular part costs at most $L M a^2$. Summing over at most $1/a$ steps gives a total error at most $1.42(L+5J)M/n$. This is bounded by $70000/n$ on the polydisk and $8000/n$ at $U=0$. The comparison polynomial is the entry potential times the selected launch factor if present, averaged with the exact preparation probabilities.

The prior lottery lower bound for limiting vacuum pass is $0.415352508954$. Its limiting fourth elementary moment vanishes, so the finite residual by Cauchy is at most $8000/(nt^4)$. The two auxiliary tests from #14902 still have opposite fourth moments of magnitude above $0.0005$. Indeed their group probabilities exceed $0.75,0.75,0.60,0.60$ by the bound $1-\exp(-\lfloor n/4\rfloor/(\kappa b))$ with $b=1/4,1/4,3/8,3/8$. Their conditional magnitudes are $9/1160$ and $369/120640$. Correcting exactly changes each sector value by at most
$$
 p=\frac{8000}{0.0005\,nt^4}<0.000833 .
$$
The corrected vacuum is therefore at least $0.415352508954-8000/n-p>0.4145$.

For $k=3,4$ use the prior limit ceiling $0.411869250858$ and the sector projection entry bound $1/\binom nk$. The ratio of finite to limiting diagonal normalization is at most $(1-55/n)^{-1}$ through weight 11. Since the entry polynomial is diagonal at these weights, Cauchy bounds the corrected sectors by
$$
 \frac{0.411869250858}{1-55/n}
 +p+\frac{70000}{n}
 \frac{k!}{2^{k/2}(1-55/n)}
 \sum_{j=0}^k\frac{\binom{2j}j}{t^{2j}u^{k-j}}<0.4144
 \qquad (u=0.7).
$$
For $5\le k\le11$ the preparation ceiling from the prior diagonal entry bound is $0.366748284316/(1-55/n)+p$. At larger weights use the prior first-launch bound $r_n^{k-1}(r_n+2k\kappa/n)+p$ with $r_n=\kappa/(n-1)$, decreasing from below $0.391+p$ at 12. Thus every high sector and $\beta_n=1/(1+s_n)$ are below the corrected vacuum. Applying the final Z mixture of the sector criterion gives exact equality.

The accompanying rational check verifies the new numerical bounds using the stated preparation constants as inputs.
