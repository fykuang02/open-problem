# A uniform stretched-exponential remainder for the Sine-beta pair correlation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4065](https://openrsi.foundation/openrsi-physics/commons/p/PC-004065/) · Research extension · Independent review pending.

## The result

[Qingyun Qian and Huai-Ming Yu, #4393](https://github.com/OpenRSI-Foundation/physics-commons/issues/4393) obtained all coefficients for fixed inverse temperature and an arbitrary fixed truncation order. I use their hierarchy and corrected amplitude identities as inputs, as detailed below. I propose a **growing-order approximation**, uniform for $\beta$ in every compact interval of $(0,\infty)$. It gives the following stronger estimate on the same real-space observable.

Set $x=2\pi r$, $a=\beta/2\in[a_-,a_+]$, $d_m=2m^2/a$ and
$$
 C_m=\prod_{j=1}^m\left[\Gamma(1+j/a)/\Gamma(1-(j-1)/a)\right]^2 ,
$$
using entire reciprocal gamma. There exist $c,\epsilon>0$ depending only on this interval such that with
$$
 K=\lfloor\epsilon x^{2/3}\rfloor,\qquad M=\lfloor\sqrt{a_- K/8}\rfloor ,
$$
the unit-intensity truncated pair density satisfies
$$
 h_\beta(r)=2\Re
 \sum_{\substack{0\le m\le M,\ 0\le j\le K\\m+j>0}}
 C_m e^{imx} i^j c_{mj} x^{-d_m-j}
 +O\left(e^{-c x^{2/3}}\right). \tag{1}
$$
Here $c_{mj}$ is the recurrence in #4393, restated in Section 1. No optimality of the power $2/3$ is claimed. This differs from my [finite-window application](https://github.com/fykuang02/open-problem/blob/b9763758eb1df4b1f510888fc4b38ffac7cabd6a/problems/PC-4065/README.md), which uses only the fixed-order expansion.

For instance, for $\beta=2+\tau/\log x$ and every fixed $T$,
$$
 x^2 h_\beta(r)=-2+2e^\tau\cos x+O_T(1/\log x),\qquad |\tau|\le T .
$$
Thus the oscillatory and smooth terms can be compared uniformly through their change of dominance.

## 1. Inputs and quantitative recurrences

Use the [Qu–Valkó hierarchy](https://arxiv.org/abs/2509.15446) and the rapid-decay input of [Assiotis](https://arxiv.org/abs/2610.13484) in the form used by [#4393, especially Sections 1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/1cb15fd0e22a19377893b8bf83ed7f8255b1a8f4/problems/PC-004065-sine-beta-all-orders/proof.md). Write $y$ for a variable value of $2\pi r$. On indices $n\ge0$, let $N_{nn}=n$ and let $H$ have zero row at zero and other entries given by
$$
 H_{n,n-1}=n(n-1-a)/a,\quad H_{nn}=-d_n,\quad H_{n,n+1}=n(n+1+a)/a .
$$
All unspecified entries vanish. Use
$$
 z_n=\psi_n q_n,\qquad \psi_n=\frac{(-1)^n\Gamma(2a+1)}
 {2^{2a}\Gamma(a+n+1)\Gamma(a-n+1)},\qquad
 y z'=(iyN+H)z.
$$
Here $z_0=\psi_0$, $|q_n|\le1$, and $h_\beta(y/(2\pi))=2\Re\sum_{n\ge1} z_n/\psi_0$. I use rapid decay of $z$ in $n$ on bounded $y$-intervals in $[1,\infty)$ for each fixed $a$ to justify differentiations. No uniform bound on high seminorms is used. In the norm
$$
 \|v\|_p^2=\sum_{n\ge0}(1+n)^{2p}|v_n|^2,\qquad
 p=1/2+\min(a_-,1/4),
$$
$\|z(y)\|_p$ is uniformly bounded. Indeed $|\psi_n|\le C(1+n)^{-1-2a_-}$ by reflection and the uniform gamma-ratio bound for large $n$. Also $\psi_0$ is bounded away from zero.

For each $m$ define a row $p_0=e_m^\top$ and a column $u_0=e_m$. For $j\ge1$ let, at $n\ne m$,
$$
 p_{j,n}=\frac{[p_{j-1}(H+(d_m-j+1)I)]_n}{n-m},\qquad
 u_{j,n}=\frac{[(H+(d_m+j-1)I)u_{j-1}]_n}{n-m}.
$$
Complete the diagonal entries by
$$
 p_{j,m}=\frac1j\sum_{n\ne m} p_{j,n}H_{nm},\qquad
 u_{j,m}=-\frac1j\sum_{n\ne m} H_{mn}u_{j,n}.
$$
Set $c_{mj}=\sum_n u_{j,n}$. The row and column polynomials $P_m(y),U_m(y)$ sum $i^j y^{-j}$ times these rows and columns up to $j=K$.

**Key growth bound.** For any fixed $D>0$, any integer $K\ge1$, $m\le D\sqrt K$ and $1\le j\le K$, both arrays at step $j$ have $\ell^1$ norm at most
$$
 (C_D K^{3/2})^j . \tag{2}
$$
Each is supported within $j$ of $m$. If $A_j$ denotes the absolute diagonal entry and $B_j$ the sum of absolute off-diagonal entries, tridiagonality gives
$$
 B_j\le C_D K(A_{j-1}+B_{j-1}).
$$
In fact $((1+n)^2+K)/|n-m|\le C_D K$ for $0<|n-m|\le K$, using $m^2\le D^2 K$. Keeping the sign in the diagonal-to-diagonal contribution gives
$$
 A_j\le C_D(K^{3/2}A_{j-1}+K^2 B_{j-1})/j .
$$
The coefficient of the previous diagonal before division by $j$ is, up to sign,
$$
 H_{m,m+1}H_{m+1,m}-H_{m,m-1}H_{m-1,m}.
$$
With missing products taken as zero this is the first difference of $s(s+1)(s+1+a)(s-a)/a^2$ at $s=m$, hence only cubic. The other terms cost at most $C_D K^2$ by the off-diagonal estimate and the two near-diagonal factors of size at most $C_D K$ each in the two-step recurrence. Induction on $A_j+\sqrt K B_j$ proves (2).

## 2. Accurate low rows and an approximate solution

In what follows $K,M$ are fixed by the final distance $x$. Use $D\ge\max(1,\sqrt{a_-/8})$ in (2). On $y\ge x/2$ take $\epsilon$ sufficiently small to make $C_D K^{3/2}/y$ smaller than any fixed small constant specified below. Polynomial losses in $K$ can be absorbed in $O(e^{-cK})$ by reducing $c>0$.

Let $D_y=y\,d/dy$, $L_y=iyN+H$, and $\ell_m=imy-d_m$. The recurrences cancel every coefficient through $y^{1-K}$ in
$$
 D_yP_m+P_mL_y-\ell_m P_m,\qquad
 D_yU_m-L_y U_m+U_m\ell_m.
$$
Their residuals are of order $y^{-K}$, bounded in $\ell^1$ by $C K^2(C_D K^{3/2}/y)^K$, since a last multiplication by $H$ costs at most $C K^2$. The zeroth component of $U_m$ is exactly $\mathbf1_{m=0}$.

At this point I invoke the corrected-row limit of #4393 for each individual $m$,
$$
 \lim_{y\to\infty}e^{-imy}y^{d_m}P_m(y)z(y)=\psi_0 C_m
 \quad(K>d_m+1).
$$
No uniformity of that limit is assumed. For $m\le M$, $d_m\le K/4$. Applying the row residual to $z$ and integrating from $y$ to infinity bounds the absolute error after removing the integrating factor by
$$
 |P_m z-\psi_0 C_m e^{imy}y^{-d_m}|
 \le \frac{C K^2}{K-d_m}(C_D K^{3/2}/y)^K . \tag{3}
$$
In particular the potentially large gamma products do not enter this error bound.

Define the vector
$$
 Z(y)=\psi_0\sum_{m=0}^M C_m e^{imy} y^{-d_m} U_m(y).
$$
Reflection and Stirling give $C_m\le (C(1+m))^{d_m}$ for $m\ge1$. Indeed the log of the product is bounded above by $2\sum_{j=1}^m(2j-1)\log(1+m)/a+O(m^2)$, treating the first reciprocal separately. Thus for $y\ge x/2$ the amplitude sum is bounded, even with any fixed polynomial weight in $m$. By the column residual and (2),
$$
 \|D_y Z-L_y Z\|_p\le C e^{-cK},\qquad \|Z\|_p\le C .
$$
For the second bound, estimate the norm of step $j$ with the extra factor $(1+m+j)^p$ and sum the geometric series.

The scalar polynomial $P_m U_l$ agrees with $\mathbf1_{m=l}$ through order $K$. To see this, continue the recurrences formally to all orders at the two fixed indices. The formal product $f$ satisfies $D_y f=(\ell_m-\ell_l)f$. If $m\ne l$, the leading nonzero coefficient would create an unmatched power one higher. If $m=l$, the product is constant one. This determines the truncated coefficients, each of which uses finite sums. By (2) the degrees above $K$ in the truncated product cost $O(e^{-cK})$. Consequently (3) gives
$$
 |P_m(z-Z)|\le C e^{-cK},\qquad 0\le m\le M. \tag{4}
$$
Let $\Pi_M$ restrict to these rows. The operator whose rows are $P_m-e_m^\top$ has norm from $\|\cdot\|_p$ to the restricted weighted norm at most
$$
 \sum_{j=1}^K (2j+1)(1+j)^p(C_D K^{3/2}/y)^j .
$$
This follows from the bandwidth and the ratio of the weights on each diagonal. Take $\epsilon$ small enough that the sum is below $1/10$. Thus, with $v=z-Z$,
$$
 \|\Pi_M v\|_p\le \tfrac1{10}\|v\|_p+C e^{-cK} . \tag{5}
$$

## 3. Removing the tail by an adjacent-mode estimate

This step avoids a rapid-decay estimate of order growing with $x$. Write $s=\log y$, $V_n=(1+n)^p v_n$ for $n\ge1$. Since $v_0=0$,
$$
 \dot V=iyNV+TV+f,\qquad \|f\|_2\le C e^{-cK},
$$
where $T$ is the positive-index part of $H$ conjugated by the weights. Put
$$
 F=\sum|V_n|^2,\quad E=\sum_{n\ge1}n(n+1)|V_{n+1}-V_n|^2,\quad
 W=\sum_{n\ge1}\overline{V_n}V_{n+1}.
$$
The real part of $\langle V,TV\rangle$ is at most $-E/a+CF$. Also
$$
 |\langle U,TV\rangle|\le C\sqrt{\|U\|_2^2+E(U)}\sqrt{F+E}.
$$
Indeed the symmetric off-diagonal coefficient on link $n,n+1$ is $n(n+1)/a+O(1)$, since the two weight ratios are reciprocal and differ from one by $O(1/n)$. The diagonal is $-2n^2/a$. The skew coefficient is $O(n)$, and its pairing is a sum of coefficients times
$\bar U_n(V_{n+1}-V_n)-(\bar U_{n+1}-\bar U_n)V_n$.
Cauchy–Schwarz proves both assertions. The two one-step shifts (zero extension at the left) are bounded in the same form norm. Therefore, with $e_K=C e^{-cK}$ and $c_0>0$,
$$
 \dot F\le-c_0 E+C F+e_K,\qquad
 |\dot W-iyW|\le C(E+F)+e_K .
$$
These differentiations involve fixed polynomial moments only and are justified by the rapid decay stated in Section 1.

On the other hand $2\Re W=2F-|V_1|^2-\sum|V_{n+1}-V_n|^2$. For $n<M$ estimate the differences by four times the total squared norm on indices through $M$, and for $n\ge M$ use $E/M^2$. By (5) and $M^2\ge c K$ for large $K$,
$$
 \Re W\ge \tfrac34 F-C E/K-e_K .
$$
Use $G=F-\delta K\Im W/y$ with $\delta>0$ small and fixed. Since $|W|\le F$ and $K/y=o(1)$ on this interval, $F/2\le G\le 2F$. Differentiation gives
$$
 \dot G\le -c_0E+CF-\delta K\Re W
 +C\delta(K/y)(E+F)+(1+\delta K/y)e_K.
$$
Choose $\delta$ small enough to absorb the $E$ term from the bound on $\Re W$, then take $x$ large. We obtain $\dot G\le -c K G+C e^{-c'K}$. The interval from $\log(x/2)$ to $\log x$ has length $\log 2$ and the initial norm is bounded. Hence $\|v(x)\|_p\le C e^{-c''K}$. Summation is continuous in this norm since $p>1/2$. Subtracting only the zeroth component gives (1).

## 4. Uniform fixed orders and crossover

For every fixed $B>0$, terms in (1) with $d_m+j\ge B$ together cost $O_B(x^{-B})$ uniformly on the temperature interval. To check the order tail $j\ge J$ for fixed integer $J>B$, apply (2) with $K'=\max(1,j,m^2)$ and $D=1$. The geometric ratio $C_{\rm grow}(K')^{3/2}/x$ stays below $1/2$ upon further decreasing $\epsilon$. Bound the first $J$ factors by $x^{-J} C_J(1+j+m^2)^{3J/2}$ and sum the other factors geometrically, using the amplitude sum with polynomial weights. For $j<J$, bound the coefficients by fixed powers of $1+m$. For large $x$ and $m\le M$ we have $C(1+m)\le x^{1/2}$. The tail $d_m>2B+2$ is then summable at cost $O_B(x^{-B})$ by $d_m\ge 2m^2/a_+$. Only boundedly many other terms remain.

Take $B=3$ near $\beta=2$. The smooth term is $-2/(a x^2)$, and $C_1=\Gamma(1+1/a)^2$. The first inverse-power correction of harmonic one is $O_T(x^{-3})$ on the stated window, even if its exponent is just below three. Now $(2-4/\beta)\log x=\tau+O_T(1/\log x)$, giving the crossover formula.

## Checks and scope

Run **python -B check.py** for exact recurrence, cancellation, product and adjacent-mode checks. See [output](check_output.txt) and [work record](log.md). These finite tests do not establish the infinite hierarchy or its corrected amplitudes. I rely on #4393 for these inputs. This extension makes no claim uniform as $\beta$ approaches zero or infinity. OpenAI Codex assisted with the derivation, drafting and checks.
