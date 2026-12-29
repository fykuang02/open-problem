# Exact angle and power tests

[audit_phase.py](audit_phase.py) independently checks the angle counts for the five stripe files in [robust.csv](results/robust.csv) and the 32 × 32 BCS control. It computes signs in a real algebraic extension, without rounding a trigonometric function.

Write $a=\sqrt2$, $b=\sqrt{2+a}$. Use the ordered basis $1,a,b,ab$. For $x+y a$, if the summands have opposite signs, the sign is that of $x(x^2-2y^2)$. If the signs agree or one is zero, the sign is that of $x+y$. For $P+Qb$ in which $P,Q$ lie in the first extension, again handle matching signs directly. With opposite signs use

$$
 \operatorname{sgn}(P+Qb)=\operatorname{sgn}(P)\operatorname{sgn}(P^2-(2+a)Q^2).
$$

The latter comparison is in the first extension. Products use only $a^2=2$ and $b^2=2+a$. Each $2\cos(j\pi/8)$ has integer coordinates because $2\cos(3\pi/8)=(a-1)b$. Sine is the complementary cosine. The spin and charge numerators $U=4VZ$, $W=2VC$ of [the main certificate](CERTIFICATE.md) therefore have integral real and imaginary coordinates. Each coordinate of the initial transform, including partial sums, is bounded in magnitude by $4V$. Subsequent operations use Python integers.

Set $A+iB=\overline W U^2$ for an individual record. The code counts positive and negative $A$, and tests **both** $A+B>0$ and $A-B>0$ for strict mismatch below $45^\circ$. Zero modes and boundary angles fail the strict comparison. The fraction of uncentered charge-mode power in the passing subset is its sum of $|W|^2$ divided by the full sum. The fitted $R$ is $(\sum A)^2/[(\sum |U|^4)(\sum |W|^2)]$. All denominators are checked positive. The script proves lower and upper comparisons for these two ratios at scale $10^{15}$.

## Robustness of the angular count

For the 32 × 32 NN-GPEPS archive, exactly 8,153 of 8,192 records pass the angle test. This subset carries a fraction $p>0.997944860608907$ of charge power at this mode. For any nonnegative quantity and any subset with unweighted share $s$, the share after applying positive weights in $[361,961]$ is at least

$$
 f(s)=\frac{361s}{361s+961(1-s)}.
$$

Indeed the minimum uses the low endpoint inside the subset and the high endpoint outside. The function is strictly increasing. Using $s=8153/8192$ gives the weight fraction $94943/96152>0.987426$ as a lower bound. Using $s=p$ gives a weighted power fraction strictly above $360258094679815427/362233083634655800>0.994547$. Both bounds allow the weights to be chosen after observing every record. Neither extends to unseen configurations.

## Fixed coefficient

In the same units, $32V^2(C-\tfrac32 Z^2)=16VW-3U^2$. For a threshold $m/10^9$ define

$$
 g_i=(10^9-m)(16V)^2 |W_i|^2 -10^9 |16VW_i-3U_i^2|^2.
$$

Choose $h_i=961$ for negative $g_i$ and $361$ otherwise. Then $\sum h_i g_i$ is the worst margin. The code checks strict positivity and also that subtracting $\sum h_i (16V)^2|W_i|^2$ gives a negative value. The same weight choice thus disproves the next larger threshold. For the 32 × 32 NN-GPEPS file the minimum over all weights obeys

$$
 0.842753682 < \min_h R_{3/2}(h) < 0.842753683.
$$

These inequalities concern a fixed predictor chosen after exploring the archives. They do not involve estimating a new slope on test records.
