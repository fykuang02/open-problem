# The exit scale of a coupled marginal quantum Hall flow

**Partial solution of [PC-6681](https://openrsi.foundation/openrsi-physics/commons/p/PC-006681/).** I solve the singular small-detuning exit problem for a specific proposed two-coupling flow, including its nonzero quadratic feedback. Under the hypotheses below the logarithm of the localization length grows as a power $4/(3+2B)$ of the inverse detuning. The coefficient is explicit. Vanishing linear beta functions alone do not determine the power.

## 1. Physical input and scope

[Zirnbauer's fixed point proposal](https://arxiv.org/pdf/1805.12555) and [the perturbation analysis, §§4.2–4.3 and conclusion](https://arxiv.org/pdf/2106.01291) motivate marginal scaling but leave issues of operator identification. [Recent multifractality work](https://arxiv.org/pdf/2606.21679) concerns other fixed-point data. My additional input is the phenomenological flow of [Dresselhaus, Sbierski and Gruzberg, §§II, V, Eqs. (14)–(16)](https://arxiv.org/pdf/2101.01716#page=6). With $x=-\Delta_-$, $y=|\Delta_+|$, and $\ell=\log(L/L_0)$ it reads
$$
 \dot x=-x^3+A y^2,\qquad \dot y=y(Bx^2+y^2),\qquad A,B>0. \tag{1}
$$
Take a small fixed $x_0>0$ and $y_0=\epsilon\sim c_E|\delta E|$, $c_E>0$. The CC1 test below treats this matching as an assumption. Define $\ell_c$ as the first exit from a small fixed neighborhood of the origin. We use $\log(\xi/L_0)=\ell_c+O(1)$, so any further flow time to the final length criterion must stay bounded. For (1) one can instead stop at $y=1$, as the paper does.

Put $K=3+2B$, $w_0=A\epsilon^2/x_0^3$, and
$$
 I_K=\frac{(K/3)^{2/K}}K\,
    {\rm Beta}\left(\frac{2}{K},\frac23-\frac{2}{K}\right).
$$
Then for (1),
$$
 \ell_c\sim I_K x_0^{-2}w_0^{-2/K}. \tag{2}
$$
In particular $y^2$ in $\dot x$ changes the true asymptotic even when $A$ is arbitrarily small and fixed. Indeed at $A=0$ one obtains $x^2=x_0^2/(1+2x_0^2\ell)$ and
$$
 y^{-2}=(1+2x_0^2\ell)^{-B}
 \left[\epsilon^{-2}
 -\frac{(1+2x_0^2\ell)^{1+B}-1}{x_0^2(1+B)}\right].
$$
Thus the no-feedback exponent in $\ell_c$ is $2/(1+B)$, as follows from the solution in Appendix B of the same paper. The crossover is singular in $A$.

## 2. Proof including perturbations of the proposed flow

Allow remainders in $\dot x$ and $\dot y/y$ bounded, respectively, by
$$
 O(x^4+xy^2+y^4),\qquad O(x^3+y^2).
$$
Here this notation allows the $y^2$ term in (1) to be included in the second remainder. Assume smooth, locally unique flow and smooth coefficient functions of $x,y^2$ near the origin. Set $w=Ay^2/x^3$ and $dh=x^2d\ell$. The equations become
$$
 (\log x)'=-1+w+P(x,w),\qquad
 (\log w)'=K-3w+Q(x,w),                    \tag{3}
$$
where the prime denotes $d/dh$. On each bounded positive $w$ interval including zero, $P,Q=O(x)$ with continuous extension at $x=0$. For (1) one has $P=0$, $Q=2xw/A$. In fact (3) with these bounds and continuity is all we require in the positive sector.

Let $X$ be the solution on $w=0$ starting at $x_0$, and define
$$
 C_x=x_0\exp\int_0^\infty P(X(h),0)\,dh,\qquad
 C_w=\exp\int_0^\infty Q(X(h),0)\,dh .
$$
Both are finite positive constants because $X$ decreases at least exponentially in $h$ for small $x_0$. We claim that (2) holds with $x_0^{-2} w_0^{-2/K}$ replaced by $C_x^{-2}(C_w w_0)^{-2/K}$. In (1) these constants are $x_0,1$.

Fix $W>K/3$ and $1<w_+<K/3$. Choose an exit section $x=x_e$ with $x_0<x_e$ sufficiently small. The vector field at $w=W$ points inward, so $w$ stays bounded until exit. The orbit approaches the region $w>w_+$ and stays there since $K-3w+Q$ is bounded below by a positive number for $0<w\le w_+$. There $x$ grows at a positive logarithmic rate. For the exact flow (1), at this exit the value $y^2=w x_e^3/A$ is bounded below by a fixed positive constant and can be kept below one by choosing $x_e$ small. Since $\dot y\ge y^3$, the rest of the time to $y=1$ is bounded. While $y\le1$, $x$ is bounded above by $\max(x_0,A^{1/3})$. The same leading time applies to other fixed nested sufficiently small exit neighborhoods containing the incoming axis segment, by comparison of their exit sections.

Put
$$
 H=K^{-1}\log(1/(C_w w_0)),\qquad u=h-H.
$$
The limiting transition in the translated variable is
$$
 w_*(u)=\frac{e^{Ku}}{1+(3/K)e^{Ku}},\qquad
 \frac{x(H+u)}{C_x e^{-H}}\longrightarrow
 e^{-u}(1+(3/K)e^{Ku})^{1/3}.                    \tag{4}
$$
Here are details controlling both tails of the transition. Fix a small $\eta<\min(1/4,K/12)$ and stop first at $w=\eta$. Before that time $h_\eta$, $x\le x_0 e^{-h/2}$ and $(\log w)'\ge K/2$. Hence $\int_0^{h_\eta}w\,dh\le 2\eta/K$. Integrating (3) gives $h_\eta=H+O_\eta(1)$, and $h_\eta\to\infty$. Continuous dependence on each fixed $h$ interval and the integrable exponential envelope show that the integrals of $P,Q$ through $h_\eta$ tend to their axis integrals. For any fixed bounded extension beyond $h_\eta$, the same holds since $x(h_\eta)=O_\eta(e^{-H})$ and the logarithmic rates are bounded. In particular exit tends to $+\infty$ in $u$.

To see the exact logistic normalization, let $q(h)=\int_0^h Q\,dh$. Direct solution of the second equation in (3) gives
$$
 w(h)=\frac{w_0 e^{Kh+q(h)}}{1+3w_0\int_0^h e^{Kv+q(v)}\,dv}.
$$
At $h=H+u$ the numerator tends to $e^{Ku}$, uniformly for bounded $u$. The integral with its prefactor tends to $3e^{Ku}/K$ by the same convergence and the boundedness of $q$ on that interval and all earlier times. The logarithm of the denominator is $3\int_0^h w\,dv$. Integrating the first equation gives (4).

Finally $\ell_c=\int x^{-2}dh$. Before $h_\eta$ the rescaled integrand $(C_x e^{-H}/x)^2$ is at most $C e^{2u}$. At a fixed sufficiently large $u_+$, (4) ensures $w>w_+$, so from then until exit the same integrand is at most $C\exp[-c(u-u_+)]$. Both bounds are uniform. Dominated convergence yields
$$
 \lim C_x^2 e^{-2H}\ell_c
 =\int_{\mathbb R} e^{2u}(1+(3/K)e^{Ku})^{-2/3}\,du=I_K .
$$
The last equality uses $v=(3/K)e^{Ku}$. This proves the claim. It also identifies the balance $Ay^2\asymp x^3$ at $x\asymp\epsilon^{2/K}$, well before the final strong-detuning regime.

## 3. Finite-window test

Define a window exponent by $[\ell_c(y)-\ell_c(3y)]/\log3$ at fixed $x_0$. Equation (2) implies a divergent window exponent, with asymptotic ratio $10^{4/K}$ under shifting the window down by a decade. For the illustrative CC1 parameters of [§V and Fig. 6](https://arxiv.org/pdf/2101.01716#page=7) I also integrate the full equations to $y=1$.

| $A$ | $B$ | $x_0$ | $[y,3y]$ | secant |
|---|---|---|---|---|
| 2 | 40 | 0.10 | [0.01, 0.03] | 2.56818 |
| 2 | 40 | 0.10 | [0.001, 0.003] | 3.00489 |
| 2 | 40 | 0.10 | [0.0001, 0.0003] | 3.36133 |
| 2 | 40 | 0.08 | [0.01, 0.03] | 3.83793 |

Thus a finite slope near 2.6 is possible. The numerical comparison uses the paper's illustrative parameters and a specified secant, with no refit of network data. It cannot identify the microscopic conversion of energy to $y$, the value of $B$ or the allowed operators. In particular a normal form without the $Ay^2$ feedback or with a lower-weight term in $\dot y/y$ requires a separate analysis. Neither marginality nor the level alone establishes (1). The result is a conditional asymptotic for the proposed flow.

Run `python -I -B check.py` with SciPy and NumPy. [Output](output.txt) includes two integrators, comparison to the zero-feedback exact solution, and the ratio to (2) down to $\epsilon=10^{-56}$. These are floating-point checks. No official checker is listed.
