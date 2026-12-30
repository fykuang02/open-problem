# Continuing the frozen upper-bound certificate

**Conditional increment, separate from the lower bound.** This calculation uses the exact variant B of [Liu #13389](https://github.com/OpenRSI-Foundation/physics-commons/issues/13389), especially his [proof and certificate notation](https://github.com/theodoretliu/ising-3d-upper-bound/blob/75124e66e3569183441daa9021b497d4439df027/proof-upper.md). We assume the checks at his reference point, including the margin over all $2^{22}$ shell words. The [separate numerical replay](replay.md) recovers the reference margin from all 271,632 orbit representatives and checks the spectral polynomial and integral enclosures. The reduction of these finite checks to an infinite-volume conclusion and the full set of reference hypotheses are still assumed here.

Put
$$
 r_0=626/401,\quad K_0=\tfrac12\log r_0,\quad
 r=r_0-29/10^{14},\quad K=\tfrac12\log r .
$$
The claimed consequence is
$$
 \beta_c\le K<0.222694471896671786737 .
$$
The improvement in the exact upper bound exceeds $9.2883386\times10^{-14}$. It is small. The point of the argument is to continue a certificate while keeping its most expensive spectral and class cancellations fixed.

## 1. Fixed inputs and checks

We use [Liu's pinned data](https://github.com/theodoretliu/ising-3d-upper-bound/tree/75124e66e3569183441daa9021b497d4439df027/submission). All labels, sums and equation numbers in this note refer to that work unless defined here. Variant B takes the exact class coefficients with zero rounding charges. Its margin in (9.1) is at least $m=3/40000$. From [the reported checks](https://github.com/theodoretliu/ising-3d-upper-bound/blob/75124e66e3569183441daa9021b497d4439df027/check_output.txt) use $0<J^*<1/90$ and $|S_i|<1/10$ for each of the eight coefficients. Use also positivity of the spectral polynomial and $P(0)>0$. The two scripts [acquire.py](acquire.py) and [coeff.py](coeff.py) hash-check the compressed and plain files respectively. The code reads only numerical text.

At $r$ use the same $\phi,\alpha,\gamma,\kappa$ and the same three ctab arrays. [cone.py](cone.py) verifies checks 10–12 anew. In (6.26), all powers have exponents at most 11, so each factor in the sum can use a common denominator with that power. In (6.27), write $r=p/q$ and encode each $r^j$ by $p^{j+3}q^{17-j}$, denominator $p^3 q^{17}$. The exponent is the count in (6.23), with the additional $-AB-BS/2$ when the insertion is present. All indices lie between $-3$ and 17. Multiply the insertion by $2^n 10^4$ and ctab by $2^{40}$. For the common-spin assignments use ten-bit indices as in §11.7, applying the matrices $100\mathcal T_\ell$ individually to the free slots. Cross multiplication checks all 3,072 quadratic inequalities. The computed required increases in ctab are zero. Thus (7.1) holds at $K$ with the new local table values and old $P,S_i,J_0$. The spectral weights $w_A,\chi_0$ in (5.9) and the diagonal weights in (3.2) use only the fixed coefficients and geometry.

## 2. Error terms

Below $a_u=(u^2+1)/(u^2-1)$ and $\epsilon=(r_0-r)/(2r)>K_0-K$. We keep $h(c),\widehat w_H,\varphi,R$ of §8 at $r_0$, and in (9.1) replace just the conditional law, the value of $a$, the block denominators and the local deficit tables with their versions at $r$. In the new margin one may use the exact $\sum_i S_i m_i(b)$ instead of the old lower interval sum. At $r_0$ that substitution only raises the old margin.

For the following bounds the norm of an H or E row is the sum of the absolute values of its coefficients. Write $H_2,E_2$ for the sums of the squared row norms. Let $R_1=\sum_R|\lambda|$, $P_1=\sum_y|p(y)|$ with orbit multiplicities, and $T_1=2\sum_T|t|$. At $r_0$ the sum of absolute class coefficients is at most
$$
 W=H_2+R_1(1+6|c_1|+20|c_3|+6|c_5|)+E_2[1+(1+2a_{r_0})^3].
$$
This follows by expansion before combining like terms, since each E set has at most three sites in its zero layer. The window function with coefficients $\varphi$ has sup norm at most $W$ as these class coefficients are divided over their copies.

The fixed inner window has 41 bonds. For any fixed local observable $Y$, differentiating the conditional expectation in the coupling gives a covariance with their bond sum, bounded in absolute value by $41\|Y\|_\infty$ by Cauchy–Schwarz. The ordinary terms of the margin therefore cost at most
$$
 41\epsilon(P_1+T_1+W+2/90)+2(a_r-a_{r_0})/90 .
$$
This includes the nearest-neighbour term multiplying $J^*$. All group averages preserve the bounds.

For each of the three block families $N$ in (3.3), bound the absolute Gram entry by the maximum squared row norm over its matrices. If $I'$ has $s$ sites and $d$ incident bonds, Jensen gives $V'(b')\ge 2^s u^{d/2}$ throughout the interval in $u$. Its log derivative with respect to coupling has absolute value at most $2d\le82$. In the code, divide the Gram bound by $2^s r_0^{\lfloor d/2\rfloor}$ and multiply by $(r_0/r)^{21}$, obtaining $G_N$. The conditional law and the denominator together cost at most $123\epsilon\sum_N G_N$.

For the eight tables use $3/2\le u\le8/5$. Expand each entry into monomials constant times $u^j/(u^2-1)^l$. Each derivative in coupling is bounded by the absolute value of the monomial times $2|j|+8l$. In (6.18), each of the five three-factor transfer ratios has norm at most $33/10$ before multiplying, with denominator power one, and each $U$ costs at most $(8/5)^2$. Summing the absolute terms gives at most
$$
 \big[1024(33/10)^5+1\big]\,(8/5)^4/2 < 1500000 .
$$
Here $|j|\le19,\ l\le5$ and the derivative bound is $80\cdot1500000$. For all seven other tables use 2,000 for the absolute expansion and 100,000 for the derivative. In (6.19) the leading sum has 16 terms with two three-factor ratios and two $U$ factors. In (6.13)–(6.15) use $2u/(u^2-1)\le 12/5$, $\|\mathrm{sh}\|\le(8/5)^2$ and $\|\phi_B\|\le(12/5)(8/5)^2$. The largest bound is $(12/5)^2(8/5)^{11}$ for (6.15), with $|j|\le13,\ l\le2$. In (6.28) all ctab entries have magnitude below one, and each $\Omega$ costs at most $2(13/5+1)$. These give the stated bounds. With the conditional law variation the total cost is at most
$$
 \frac{\epsilon}{10}
 \left[121\cdot1500000+7(41\cdot2000+100000)\right].
$$

Finally the frozen coefficients of the R and E lines in (8.1) need two extra charges. Replacing the spin conditional mean by its old six-neighbour function costs at most $6\epsilon R_1$ by the derivative of the hyperbolic tangent. In (5.10), $|S_{AB}|\le3$ throughout the file. Replace the powers $(2a_r)^k$ by $(2a_{r_0})^k$, bounding the absolute error after expansion by
$$
 6(a_r-a_{r_0})(1+2a_r)^2 E_2 .
$$
The H lines are unchanged. Hence (8.2) remains valid, with the new conditional expectations of the old $\varphi$, and the last two charges added to $R$. In particular the frozen pair coefficients are the ones present in the still unchanged spectral polynomial. No recheck of polynomial nonnegativity at a displaced polynomial has been assumed.

## 3. Conclusion

Subtract the displayed costs from $m$. The exact check gives remaining margin at least $1726193\cdot10^{-12}$. Averaging against the shell distribution at $K$ and following (9.2) and §10 of Liu verbatim with that smaller margin gives positive spontaneous magnetization. The endpoint comparison uses $K_0-K\ge (r_0-r)/(2r_0)$ and the odd expansion of $\operatorname{arctanh}((r-1)/(r+1))$ through degree 47 with geometric tail.

~~~text
python -I -B acquire.py
python -I -B continuation.py
~~~

No numerical or asymptotic critical estimates enter the argument. The inherited assumptions in §1 are essential.
