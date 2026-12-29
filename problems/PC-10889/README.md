# A second-order impurity expansion from translated Jacobi densities

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-10889](https://openrsi.foundation/openrsi-physics/commons/p/PC-010889/) · Research extension · Pending independent assessment

## Statement and comparison

Take the circular Jacobi ensemble in the coordinate $x=n\theta$ near the impurity. Write

$$
\delta=a+ib,\quad r=2a,\quad k=\beta/2,\quad
\gamma=r+\beta,\qquad h=\beta/\gamma.
$$

Assume $a>0$, $\beta>0$, $\gamma>1$, $b\in\mathbb R$. For the limiting intensity of the Hua–Pickrell process set

$$
K_\sigma=\frac{|\Gamma(1+\delta)|^2}{2\pi\Gamma(1+r)}
 e^{-\sigma\pi b}k^r\frac{\Gamma(1+k)}{\Gamma(1+r+k)},
\qquad
I=\frac{\beta(\gamma^2+4b^2)}{4(\gamma-1)(2\gamma+\beta)} .
$$

For any $0<\eta<\min(1,(\gamma-1)/2,\sqrt\gamma-1)$, as signed $x$ tends to zero with $\sigma=\operatorname{sgn}(x)$, the expansion is

$$
\frac{\rho(x)}{K_\sigma |x|^r}\,e^{-hbx}
 =1-\frac{h(1-h)}{2}I x^2+O(|x|^{2+\eta/3}).
\tag{1}
$$

[Qingyun Qian, #7147](https://github.com/OpenRSI-Foundation/physics-commons/issues/7147), in particular the supplementary origin calculation, already gives a general representation, the leading coefficient and the relative slope $hb$ in this range. The contribution here is the curvature and a uniform estimate for taking the scaling limit. In the case $r=\beta=2$ and $b=0$, the centered quadratic coefficient is $-1/30$. The argument does not address attractive impurities or the borderline $\gamma=1$, where a score moment used below breaks down. See also [Li and Valkó](https://arxiv.org/abs/2108.11039) for the point process limit, [Qu and Valkó](https://arxiv.org/abs/2509.15446) for the intensity problem and [Forrester, Li and Trinh](https://arxiv.org/abs/2008.13124) for results including even $\beta$. No priority claim for cases accessible from explicit formulas is intended.

## 1. The pinned density

Use normalized product Lebesgue measure on angles in $(0,2\pi)$. For $m$ labeled angles let $q_{m,g,b}$ be the normalized product of the absolute circular Vandermonde to power $\beta$ and one-body weights

$$
w_{g,b}(\theta)=(2\sin(\theta/2))^g e^{b(\theta-\pi)} .
$$

For $m=n-1$, write $q=q_{m,\gamma,b}$ and $q_x(\theta)=q(\theta-x\mathbf 1/n)$, with arguments taken modulo $2\pi$. Let $K$ count angles in the arc swept from zero to $x/n$, on the right of zero for positive $x$ and just below $2\pi$ for negative $x$. Direct pinning in $q_{n,r,b}$ gives the density per unit $x$

$$
\begin{aligned}
\rho_n(x)={}&K_\sigma |x|^r
\frac{\Gamma(1+r+nk)}{(nk)^r\Gamma(1+nk)}
\left(\frac{\sin(x/(2n))}{x/(2n)}\right)^r
e^{b(1+hm)x/n} \\
&{}\times \int q^{1-h}q_x^h \exp(-2\pi h b\sigma K).
\end{aligned}
\tag{2}
$$

Indeed the two root powers in the integral are $(1-h)\gamma=r$ and $h\gamma=\beta$. The common shift preserves the pair factors and adds $-bmx/n+2\pi b\sigma K$ to the log one-body exponential in $q_x$. The normalization is the quotient in section 5 of #7147's origin calculation, from the [Morris integral, Forrester and Warnaar, (1.17)–(1.18)](https://arxiv.org/abs/0710.3981). We now control both the jump and the translation uniformly in $n\ge 2$.

## 2. Inverse distances and the score

For $q_{m,g,b}$ with $1\le m\le n$, $g\ge\gamma$, put

$$
Y=\sum_i\csc^2(\theta_i/2),\qquad
X=\sum_i\cot(\theta_i/2),\qquad U=gX/2+mb .
$$

Differentiation along simultaneous positive rotation gives the log derivative $U$ and its derivative $-gY/4$. Therefore $\mathbb EU=0$, $\mathbb EU^2=g\mathbb EY/4$. Separately integrate each coordinate derivative against its cotangent and sum. The identity
$(\cot u-\cot v)\cot(u-v)=-1-\cot u\cot v$
gives

$$
0=-\mathbb EY/2+g(\mathbb EY-m)/2+b\mathbb EX
-\frac{\beta}{2}\left[\binom m2+
\frac{\mathbb EX^2-\mathbb EY+m}{2}\right].
$$

All integrations hold at fixed size. Endpoint traces vanish by $g>1$ and collision traces by $\beta>0$. For integrability of the separated derivatives, a cotangent times its one-body factor is bounded, the square is integrable and the remaining pair singularity has order $\beta-1>-1$. Substituting the two rotation identities gives

$$
\mathbb EY=\frac{m(g+\beta m/2)(1+4b^2/g^2)}
{(g-1)(1+\beta/(2g))}\le C n^2.
\tag{3}
$$

We need a little more than bounded first moments. On the ordered chamber the negative log-density has Hessian bounded below by $\mathrm{diag}(g\csc^2(\theta_i/2)/4)$, since every pair term is convex. Apply the [Brascamp–Lieb variance inequality](https://arxiv.org/abs/1106.0709) to $F=Y^{(1+\eta)/2}$. Since $\sum_i \csc^2(\theta_i/2)\cot^2(\theta_i/2)\le Y^2$,

$$
\operatorname{Var} F\le \frac{(1+\eta)^2}{g}\mathbb EY^{1+\eta}.
$$

For details of the boundary approximation, continue $-\log(2\sin(t/2))$ by its quadratic Taylor polynomials outside $[\epsilon,2\pi-\epsilon]$ in all one-body and positive ordered pair arguments. The resulting smoothness is $C^2$, the convexity modulus of the total potential is at least $g/4$, and the potential diverges off the chamber as $\epsilon\downarrow0$. A fixed interior tangent with this quadratic lower bound supplies Gaussian domination. First use a bounded smooth truncation of $F$ constant at large values, extended by the same constant outside the coordinate box. Its gradient is bounded. Pass to the chamber limit, then remove the truncation with derivatives bounded by one. The moment $\mathbb EY^{1+\eta}$ is finite at fixed size since $g>1+2\eta$. Symmetry transfers the inequality to labeled variables.

Absorb the variance bound using $(1+\eta)^2<\gamma$ and apply Jensen to $\mathbb EF$. For $g=\gamma$, integrating the rotation derivative against $U|U|^{2\eta}$ further gives
$\mathbb E|U|^{2+2\eta}=(1+2\eta)\gamma\,\mathbb E(Y|U|^{2\eta})/4$
with vanishing traces by the same restriction on $\eta$. Hölder's inequality yields

$$
\sup_{g\ge\gamma,\,m\le n}\mathbb E(Y/n^2)^{1+\eta}\le C,\qquad
\sup_{m\le n,\,g=\gamma}\mathbb E|U/n|^{2+2\eta}\le C.
\tag{4}
$$

Here and below the constants are uniform in $n$, for fixed $\gamma,\beta,b,\eta$.

## 3. Cut crossings including an exponential cost

For $g\ge\gamma$ the chance of any angle in a left endpoint interval of length $|x|/n$ is at most $p=C|x|^{2+2\eta}$ by (4), since this forces $Y\ge4n^2/|x|^2$. In fact the chance of at least $j$ angles is bounded by $p^j$.

To see this, condition on the smallest angle $u$. Relative to the ordered $(m-1,g+\beta,b)$ law the remaining density is proportional to

$$
\prod_i \mathbf1_{\theta_i>u}
 \left(\frac{\sin((\theta_i-u)/2)}{\sin(\theta_i/2)}\right)^\beta ,
$$

where each factor is defined as zero below $u$. The ratio above $u$ increases since it equals $\cos(u/2)-\cot(\theta_i/2)\sin(u/2)$. The reference law is positively associated by the FKG inequality. Indeed ordered tuples form a sublattice, one-body factors cancel in the lattice inequality, and for each pair the mixed log derivative is $\beta\csc^2((\theta_j-\theta_i)/2)/4>0$. For crossed pairs the rectangle between their coordinates remains ordered, so integration of this derivative gives the inequality. Finite ordered grids followed by Riemann limits suffice for these bounded monotone weights and count events at each fixed $u$. Thus the increasing tilt can only reduce probabilities of decreasing count events such as having at least $j-1$ further points below the endpoint cutoff. Induction gives the bound, uniformly as $g$ increases. Reflection handles the other endpoint with $b$ negated.

The shifted density $q_x$ sees the opposite endpoint interval. Since $q^{1-h}q_x^h\le(1-h)q+h q_x$, the geometric series in $p e^{2\pi h|b|}$ bounds the error from deleting the jump multiplier in (2) by $O(|x|^{2+2\eta})$.

## 4. Translation with a uniform remainder

Let $f=\sqrt q$, $T_x f(\theta)=f(\theta-x\mathbf1/n)$, $S=Y/n^2$, $Z=U/n$ for $g=\gamma$. The generator of this translation gives $f'=-Zf/2$ in $L^2$. Along almost every rotation orbit the square root is absolutely continuous through its zeros, and (3) gives square integrability of the derivative. In particular

$$
\|f'\|_2^2=I_n/4,\qquad I_n=\frac{\gamma}{4n^2}\mathbb EY\longrightarrow I .
$$

Along the same shift, $|S'|\le S^{3/2}$ and $|Z'|=\gamma S/4$. Cut off $f'$ smoothly by factors $\chi(S/M)\chi(Z/M)$ with $\chi=1$ on $[-1,1]$ and zero outside $[-2,2]$. By (4), $\mathbb E[Z^2;S>M]\le C M^{-\eta}$ by Hölder, and $\mathbb E[Z^2;|Z|>M]\le C M^{-2\eta}$. The $L^2$ error is at most $CM^{-\eta/2}$. The derivative of the cutoff expression has norm at most $CM^2$ by the product rule on its support, which stays away from the endpoint walls. Hence

$$
\|T_x f'-f'\|_2\le C(M^{-\eta/2}+|x|M^2).
$$

Choosing $M=|x|^{-1/3}$ and integrating gives
$\|T_x f-f-x f'\|_2\le C|x|^{1+\eta/6}$.

For $t=T_x f/f$ almost everywhere under $q$, write $d=t-1$. Then $\|d+x Z/2\|_{L^2(q)}\le C |x|^{1+\eta/6}$. The function
$W(t)=1-h+ht^2-t^{2h}$
is bounded in absolute value by $C_h d^2$ on $t\ge0$, and is $2h(1-h)d^2+O_h(|d|^3)$ near one. On $|d|>|x|^{1/2}$ either $|d|\le |xZ|$, requiring $|Z|>|x|^{-1/2}$, or $|d|\le2|d+xZ/2|$. Thus the expected $d^2$ on this tail is $O(|x|^{2+\eta/3})$ by (4). On its complement the cubic error costs $O(|x|^{5/2})$. Also $\mathbb E_q d^2=x^2 I_n/4+O(|x|^{2+\eta/6})$. For the sharper remainder in (1) use the exact Hilbert space identity

$$
\|T_x f-f\|_2^2=x^2\|f'\|_2^2
-\tfrac12\int_0^{|x|}\int_0^{|x|}
\|T_s f'-T_t f'\|_2^2\,ds\,dt .
$$

It follows by squaring the integrated derivative and using translation invariance. The double integral is $O(|x|^{2+\eta/3})$. Consequently

$$
\int q^{1-h}q_x^h=1-\mathbb E_q W(t)
=1-h(1-h)I_n x^2/2+O(|x|^{2+\eta/3}) .
$$

## 5. Taking the process limit

The finite ensemble in (2) has root power $r$, potentially below one. For this law the argument of section 3 still applies after conditioning on the first angle because the comparison law then has root power $r+\beta=\gamma$. The first crossing probability can simply be bounded by one. Each endpoint count in a sufficiently small fixed scaled interval thus has tail bounded by $p^{j-1}$, ensuring uniform integrability. Point process convergence therefore gives convergence of the intensities against compactly supported continuous test functions in this neighborhood. Apply (2) with the uniform bounds to nonnegative test functions on either side of zero. The gamma quotient and sinc factor tend to one, and the exponential tends to $e^{hbx}$. This proves (1) as bounds on densities almost everywhere, hence pointwise using the continuous version off zero in #7147. No exchange of derivatives of the limiting intensity with the ensemble limit is needed.

## Reproduction

Run `python -B check.py`. The mpmath check uses an independent determinantal Gram matrix at $r=\beta=2$, both signs of the jump and both sides of the impurity. This checks the finite curvature and the shift convention only. See [output](check_output.txt) and the [research record](log.md). Proof development, verification and drafting used OpenAI Codex.
