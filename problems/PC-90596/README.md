# A strong-drive uncertainty bound uniform in the spatial weight after a fixed time

**PC-90596, partial result for both milestones.** Fix any positive mass, friction and temperature and any smooth nonconstant periodic potential. There are constants $f_0,t_0<\infty$ depending on these data alone such that the conjecture holds **strictly** whenever the physical force has magnitude at least $f_0$, for every observation time at least $t_0$ and every smooth weight with nonzero mean. Both signs are allowed. In particular the long-time inequality is strict in this regime. The constants do not require a norm or oscillation bound on the weight, which may depend on force and observation time.

This is the [Fischer–Chun–Seifert comparison](https://arxiv.org/abs/1912.01469). Compare [Dechant](https://arxiv.org/abs/2202.10696) and [fluctuation-response relations](https://arxiv.org/abs/2608.20013). For the velocity corrector approach in tilted periodic potentials see [Latorre, Pavliotis and Kramer](https://arxiv.org/abs/1208.2150). For Commons comparisons see [#4977](https://github.com/OpenRSI-Foundation/physics-commons/issues/4977), [#5105](https://github.com/OpenRSI-Foundation/physics-commons/issues/5105), [#5428](https://github.com/OpenRSI-Foundation/physics-commons/issues/5428) and [#5864](https://github.com/OpenRSI-Foundation/physics-commons/issues/5864). These address small drive, small potential or high friction with bounded drive. I use the endpoint optimization idea of [#5428](https://github.com/QingyunQian/OpenProblemHunter/blob/32f4a5214626b5b7139c0bdbf3277c71114fc707/problems/PC-090596-advance/proof.md). The estimates here concern diverging drive at fixed inertia and fixed potential. A signed density expansion, two corrected velocity modes and a bound on the finite-time intercept are needed to keep the time threshold fixed.

## 1. Normalization and quantitative claim

Use time $t=\gamma\tau/m$, drive $F=mf/\gamma^2$, potential $U=m(V-\overline V)/\gamma^2$, temperature $\theta=mT/\gamma^2$ and velocity $F+z=mv/\gamma$. An overbar means uniform angular average, $u=U'$, $A=\overline{U^2}>0$. The generator and velocity mean are
$$
 L=F\partial_x+L_0,\qquad L_0=z\partial_x+O-u\partial_z,\qquad
 O=\theta\partial_{zz}-z\partial_z,\qquad j=F+\nu z,
$$
where $\nu$ is stationary expectation. Set $\epsilon=1/F$, and $Y_t=\int_0^t(F+z_s)\,ds$ (unwrapped displacement). Rescale the weight to have angular mean one. This is possible since the zero-mean part is a periodic derivative and contributes only a stationary endpoint difference. The measured current is then $Y_t+\Delta h$, $\Delta h=h(x_t)-h(x_0)$, with periodic $h$ chosen to have $\overline h=0$. Its mean is $jt$, while total mean entropy production is $Fjt/\theta$.

With $B(t)=t-1+e^{-t}$, the needed variance lower bound is $2\theta(j/F)B(t)$. I will prove, uniformly for $t\ge1$ as $|F|\to\infty$,
$$
 \begin{aligned}
 j/F&=1-A\epsilon^4+O(|\epsilon|^6),\\
 \frac{\operatorname{Var}(Y_t)}{2\theta}
    &=(1+7A\epsilon^4)B(t)+O(\epsilon^4+t|\epsilon|^5),\\
 \operatorname{Var}(Y_t+\Delta h)&\ge\operatorname{Var}(Y_t)-C\epsilon^4. \tag{1}
 \end{aligned}
$$
In particular the slope gain over the required bound in variance units divided by $2\theta$ is $8A\epsilon^4+O(|\epsilon|^5)$. All implicit constants can depend on $\theta,U$.

## 2. Uniform mixing and angular tests

Write $P_t=e^{tL}$. The centered velocity has an OU representation with an extra convolution of $-u$ of magnitude at most $\|u\|_\infty$. Thus every fixed polynomial weight $V_m(z)=1+|z|^{2m}$, integer $m\ge1$, has $P_1 V_m\le a V_m+b$ with $a<1$ independent of $F$. Over the unit interval all positive moments of the Girsanov density relative to free motion and of the inverse under the driven motion are bounded uniformly, since the drift difference is bounded in the noisy coordinate. The free endpoint is a wrapped nondegenerate Gaussian with angular translation by $F$, with covariance independent of $F$. Starting in $|z|\le R$, its density on $|z'|\le1$ has a uniform positive lower bound. Cauchy–Schwarz then bounds the driven probability of any event containing at least half the volume of this last strip below by a positive constant depending on $R$. Hence the one-step TV distance between any two starts in $|z|\le R$ is at most $1-\delta_R$ with $\delta_R>0$.

For clarity, this yields geometric mixing in weighted TV uniformly in $F$. As in [the weighted Harris argument](https://arxiv.org/abs/0810.2777), take weight $1+\beta V_m$ for small $\beta>0$. For two distinct starts write $s$ for the sum of their $V_m$ values. The weighted variation norm of the difference of their transition laws is bounded by $2+\beta(as+2b)$, a strict uniform contraction relative to $2+\beta s$ when $s>S>2b/(1-a)$. On $s\le S$ one may replace 2 in the numerator by $2(1-\delta_R)$, choosing $R$ for this set and then $\beta$ small. Integrating against a coupling of the positive and negative parts gives contraction for every zero-mass signed measure. Existence follows by the Feller property, drift and tightness of Cesàro averages. The unique invariant law of this step is stationary in continuous time by commutation, with moments of every order bounded uniformly. Intermediate times cost a bounded factor. In particular for $\nu g=0$ and $|g|\le C V_m$,
$$
 |P_sg|\le C' e^{-c s} V_m. \tag{2}
$$

Put $H=\|h\|_{L^{7/4}(dx/(2\pi))}$ and $h_c=h-\nu h$. Stationary angular $L^{3/2}$ norms of $h,h_c$ are at most $C H$: on the last unit interval apply Hölder and Girsanov, since the free angular density is bounded above uniformly in the starting point. Similarly $|P_1 h_c|\le CH$, so (2) holds for $P_s h_c$ with prefactor $C'H$ when $s\ge1$. When integrated against any fixed polynomial times the free product law $\lambda_0$ (uniform angle, independent $N(0,\theta)$ velocity), $|P_s h_c|$ costs at most $C H$ for $0\le s\le1$. In fact
$$
 \int (1+|z|^k)|P_s h_c|^{5/4}\,d(\lambda_0+\nu)\le C_k H^{5/4}
 \quad(s\ge0). \tag{3}
$$
For $\nu$ use Jensen, stationarity and Hölder with the angular $3/2$ bound. For $\lambda_0$ at short times use Jensen then Hölder under free motion from $\lambda_0$, whose terminal angle is uniform and whose likelihood and initial velocity have all fixed moments. For longer times use (2) after unit smoothing.

Finally, for $t\ge1$ replace just the last unit of the stationary trajectory by free motion, calling that law $R$. Its conditional terminal angle density given the past through $t-1$ is bounded below uniformly, by the wrapped free Gaussian. Therefore, using $\overline h=0$ and Jensen in the terminal angle,
$$
 H^{7/4}\le C\,\mathbb E_R|\Delta h|^{7/4}
 \le C'(\mathbb E_\nu|\Delta h|^2)^{7/8}. \tag{4}
$$
Indeed integration against uniform terminal angle bounds the $7/4$ power of the norm of $h$ by $2^{7/4}$ times that of $h$ minus any constant, by centering. The last inequality uses the bounded eighth moment of the likelihood of $R$.

## 3. A signed stationary expansion

In the rest of the proof a polynomial error of order $k$ is bounded by $C|\epsilon|^k V_m$ for some fixed $m$. All formal coefficients below are polynomials in $z$ with smooth periodic coefficients. Write
$$
 R_0=L_0^\dagger=-z\partial_x+O+u(\partial_z-z/\theta),
 \qquad L^\dagger=-F\partial_x+R_0
$$
for the adjoints in $\lambda_0$. Let $\partial_x^{-1}$ denote the zero-mean periodic primitive of a zero-mean function. Build $p_0=1$ and
$$
 q_n=\partial_x^{-1} R_0 p_{n-1},\qquad
 p_n=q_n+b_n(z),\qquad O b_n=-\overline{R_0q_n},
$$
choosing $b_n$ with zero Gaussian mean. The equation is solvable on polynomials by the Hermite eigenbasis, because $\lambda_0 R_0q_n=0$. This enforces $\overline{R_0 p_n}=0$, the solvability condition at the next step. In particular $p_1=-zU/\theta$ and
$$
 q_2=z^2 U/\theta+zW/\theta-(1-z^2/\theta)(U^2-A)/(2\theta),
 \qquad W=\partial_x^{-1}U.
$$

With $p=\sum_{n=0}^{15}\epsilon^n p_n$, $L^\dagger p=\epsilon^{15}R_0 p_{15}$. For each fixed $m$,
$$
 \int V_m\,d|\nu-p\lambda_0|\le C_m|\epsilon|^{15}. \tag{5}
$$
Indeed $(p\lambda_0)P_s\to\nu$ in that norm by (2), and integration of its derivative gives the integral from zero to infinity of $(L^\dagger p\,\lambda_0)P_s$, exponentially bounded because its initial mass is zero. This identity can first be tested on compactly supported smooth functions, differentiating the backward semigroup and integrating by parts. The stochastic flow has finite-time bounded spatial derivatives of each positive order by smooth bounded derivatives of the drift and additive noise. Polynomial growth and Gaussian tails justify the same integrations below. Weighted variation follows by the signed-measure identity. No positivity is posited for $p$.

In particular in pairings against any fixed polynomial times $P_s h_c$, uniformly in $s$, replacing $\nu$ by $p\lambda_0$ costs at most $C|\epsilon|^3 H$. Indeed (3) also holds with $(1+|p|)\lambda_0$ in place of $\lambda_0$ after changing $k,C_k$. Apply Hölder with exponents $5/4,5$ against the absolute difference measure in (5). This estimate is used on bounded time ranges below. For unbounded time integrals from 1 onward (2) gives the stronger exponentially decreasing error.

## 4. The displacement corrector and the slope

With $X=\partial_x^{-1}W$ set
$$
 \begin{aligned}
 r_1&=U,\qquad r_2=-zU,\qquad r_3=z^2U-zW-(U^2-A)/2,\\
 r_4&=\partial_x^{-1}(-A-L_0r_3)+6Az,\qquad
 r_5=\partial_x^{-1}(-L_0r_4),\\
 \chi&=z+\sum_{j'=1}^5\epsilon^{j'}r_{j'} .
 \end{aligned}
$$
Indeed $\overline{L_0r_3}=-A$ since $\overline{uW}=-A$. For $r_4$,
$$
 \partial_z r_4=-3z^2U+6zW-X+\tfrac32(U^2-A)+6A .
$$
Thus $\overline{-u\partial_z r_4}=6Az$ cancels $O(6Az)$, making $r_5$ well-defined. Substitution gives
$$
 L\chi=-z-A\epsilon^3+\epsilon^5 L_0r_5=-z_c+\epsilon^5 g,
 \qquad z_c=z-\nu z,\qquad g=L_0r_5-\nu L_0r_5.
$$
Taking stationary means in the first equality proves the claim about $j$. By stationarity of $\chi^2$,
$$
 \nu(z_c\chi)=\theta\nu(\partial_z\chi)^2+O(|\epsilon|^5)
              =\theta(1+7A\epsilon^4)+O(|\epsilon|^5), \tag{6}
$$
where the expectation acts on the square. To see the coefficient, $\partial_z r_2=-U$, $\partial_z r_3=2zU-W$. Pair these with $p_2,p_1$, respectively, in $\lambda_0$, giving $-A,-2A$. The mean of $\partial_z r_4$ is $6A$ under $\lambda_0$, and the square of $\partial_z r_2$ contributes $A$. Lower orders integrate to zero by parity or centering. Hence $2(-A-2A+6A)+A=7A$.

## 5. Angular endpoint correlations

I claim, for all $t\ge0$,
$$
 \left|\int_0^t\nu(h_c P_s z_c)\,ds\right|+
 \left|\int_0^t\nu(z_c P_s h_c)\,ds\right|\le C\epsilon^2 H . \tag{7}
$$
In the first integral use $z_c=-L\chi+\epsilon^5g$. The integral of the remainder is $O(|\epsilon|^5 H)$ by (2) and Hölder. The boundary terms are $\nu(h_c\chi)$ and $\nu(h_c P_t\chi)$. The first is $O(\epsilon^2 H)$ by (5), since the order-one-in-$\epsilon$ term $U+zp_1$ has zero Gaussian mean at each angle. For the second,
$$
 (L+1)(\chi-\epsilon^2 W)
$$
is a polynomial error of order two. Integrating with exponential kernel gives $P_t\chi=e^{-t}\chi+O(\epsilon^2 V_m)$ uniformly by the OU moment bound. This finishes the first estimate.

For the second integral write $\langle f,g\rangle=\lambda_0(fg)$ and take
$$
 b_1=(1-z^2/\theta)U,\qquad
 b_2=\partial_x^{-1}(R_0 b_1+z p_1),\qquad
 b=z+\epsilon b_1+\epsilon^2 b_2 .
$$
Here the symbols $b_1,b_2$ in this section are new angular functions, independent of the scalar normalizations in Section 3. The primitive exists by centering and $\overline{uU}=0$. Since $\partial_x b_1=R_0 z+z$,
$$
 L^\dagger b+z_c p=O(\epsilon^2 V_m),\qquad
 (L^\dagger+1)(b+\epsilon^2 W)=O(\epsilon^2 V_m),
$$
the latter using $b_1-zp_1=U$. By (5) and its pairing estimate replace $\nu(z_c P_s h_c)$ by $\langle z_c p,P_s h_c\rangle$ inside the integral, at total cost $O(|\epsilon|^3 H)$. Replace $z_cp$ by $-L^\dagger b$ at cost $O(\epsilon^2 H)$ using (3) for $s\le1$ and (2) for larger times. The boundary pairings are $\langle b,h_c\rangle$ and $\langle b,P_t h_c\rangle$. The first is $O(\epsilon^2 H)$ since $b_1$ has Gaussian mean zero. The second satisfies the same bound by integrating the second adjoint identity with exponential kernel, using (3) uniformly. This proves (7).

By stationarity, (7) controls $|\operatorname{Cov}(Y_t,\Delta h)|$. For $t\ge1$, (4) bounds this by $C\epsilon^2\|\Delta h\|_2$. Completing the square gives the last inequality in (1).

## 6. Keeping the finite-time intercept

Write $K(s)=\nu(z_c P_s\chi)$, $R=\chi-z$ and $C(s)=\nu(z_c P_s z_c)$. Then
$$
 \begin{aligned}
 K'&=-C(s)+\epsilon^5\nu(z_c P_s g),\\
 K'+K&=\nu(z_c P_s R)+\epsilon^5\nu(z_c P_s g).
 \end{aligned}
$$
The last term is bounded by $C'|\epsilon|^5 e^{-cs}$ by (2). Integrating the first equation against $t-s$ and solving the second gives
$$
 \frac12\operatorname{Var}(Y_t)=B(t)K(0)
 -\int_0^t(1-e^{s-t})\nu(z_c P_s R)\,ds
 +O((1+t)|\epsilon|^5). \tag{8}
$$
It remains to save **four** powers on the integral.

Put
$$
 D_1=\epsilon^2 W-2\epsilon^3 zW+
 \epsilon^4\partial_x^{-1}\big(r_3-L_0(-2zW)-2A\big),
 \qquad D_2=\epsilon^3 X-3\epsilon^4 zX .
$$
Direct differentiation, using $\overline{L_0(-2zW)}=-2A$, gives
$$
 R=L D_1+2A\epsilon^3+O(\epsilon^4 V_m),\qquad
 D_1=L D_2+O(\epsilon^4 V_m).
$$
The first error contributes $O(\epsilon^4)$ in (8) by (2), since pairing with $z_c$ discards the mean. The constant term vanishes. Integrate $LD_1$ by parts in time. The upper endpoint vanishes and the lower costs $O(\epsilon^4)$: $\nu(z_c W)=O(\epsilon^2)$ by $\overline{UW}=0$ and (5), and $\nu(z_c zW)=O(|\epsilon|)$. Only an integral of $\nu(z_cP_s D_1)$ against $e^{s-t}$ remains. Replace $D_1$ by $L D_2$ and integrate by parts again. The error, both boundary terms and the remaining exponential integral are $O(\epsilon^4)$, because
$$
 \sup_{s\ge0}|\nu(z_cP_s X)|=O(|\epsilon|).
$$
Indeed $X$ is bounded and centered under uniform angle. Replace it by $X-\nu X$ and use (5). In $\lambda_0$, $p z_c=b+O(|\epsilon| V_m)$, and the uniform boundary estimate for $b$ in Section 5 applies to $h=X$. This proves the desired bound. Equations (6) and (8) prove (1).

Finally $B(t)\ge t/2$ for $t\ge2$. Choose $|F|$ large enough to absorb the $t|\epsilon|^5$ error into half the gain, then a fixed time large enough to absorb the remaining $C\epsilon^4$. This proves the stated result. For each fixed large drive the long-time limit exists by (2), the covariance integral and the bounded endpoint term for each fixed weight.

Run `python -I -B check.py` with SymPy for exact polynomial and Fourier coefficient checks on two potentials. These diagnostics do not determine numerical thresholds. The proof leaves smaller observation times at strong drive, and the intermediate parameters outside the other known regimes, unsettled.
