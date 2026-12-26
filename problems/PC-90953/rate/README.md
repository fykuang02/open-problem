# PC-90953 · A stretched exponential rate for the kinetic adaptive biasing potential

For the [unregularized equations (22)–(23)](https://openrsi.foundation/openrsi-physics/commons/p/PC-090953/) with $1\le m<d$, $\alpha,\beta>0$ finite and smooth potential on the torus, I obtain the following quantitative bound for **every admissible global solution**:
$$
 H(f_t\mid f_*)+\alpha H(r_t\mid r_*)\ \le\ C\exp(-c t^{1/5})\qquad(t\ge1).
 \tag{15}
$$
Here $f$ is the kinetic density, $r$ its collective marginal, and stars denote the tempered equilibrium. Constants may depend on $d,m,\alpha,\beta,U$ and the free energy at time one. This makes no claim about well-posedness or optimality of the exponent.

**Relation to earlier work.** [Zhang and Cui, #9098](https://github.com/OpenRSI-Foundation/physics-commons/issues/9098) also prove qualitative convergence using bias-free derivatives and compensated integrability. Their [proof](https://github.com/DelicateNorman/pc-90953/blob/055b2a706a4a59d201ab4a0c25ad7753f6ae3061/submission/proof.md) leaves a rate open. Our earlier [qualitative argument](../completion/theorem.md) overlaps substantially. The contribution here is a quantitative argument based on reflection over a selected time interval and a splitting of the moment errors according to the current free energy. No uniform Fisher bound on the collective marginal is required.

We use the [first part](../README.md), equations (2)–(3), and the [completion](../completion/theorem.md), specifically (4), (6), (11) and (14). The proof below does not need to assume convergence, even without a rate. The inputs apply to the stipulated solution class and are recalled where used.

## 1. Dissipation and the size of each source

Fix $T\ge2$ and write
$$
 \mathcal E(t)=H(f_t\mid f_*)+\alpha H(r_t\mid r_*),\qquad
 Y=\mathcal E(T),\quad Y'=\mathcal E(T+4),\qquad
 \delta^2=\int_T^{T+4}D(s)\,ds\le\beta(Y-Y').
$$
The last inequality and monotonicity follow from (2). In this note primes on $Y$ index the next window. Write $x=(y,z)$ with $y$ the collective coordinate. Put $h(s,y)=r(s,y)H(f_s(\cdot\mid y)\mid f_*(\cdot\mid y))$, using the conditional laws of $(z,v)$. By (11) with start $s-1/2$, followed by (14),
$$
 \int_{T+1}^{T+3}\int h(s,y)\,dy\,ds\le C\delta^2 .
 \tag{16}
$$
Indeed the pointwise bound for the inner integral is a constant times $D(s)+D(s-1/2)+\int_{s-1/2}^sD$, by squaring (11) and applying Cauchy–Schwarz. It holds for almost every $s$ and uses no estimate on derivatives of the bias.

Select $a\in[T+1,T+3/2]$ with $D(a)+D(a+1)\le4\delta^2$, possible by averaging, and put $b=a+1$. The interval has a fixed length independent of the solution. Use the moments $j,P,g$ of (4), the free energy of the unbiased fibre $A(y)=-\beta^{-1}\log\int e^{-\beta U(y,z)}dz$, and
$$
 E=P-rI_m/\beta,\qquad q=g-r\nabla A,\qquad
 d_0(s,y)=\int f_s|W_s|^2\,dz\,dv,\quad W_s=\nabla_v\log(f_s/M).
$$
The Maxwellian $M$ has covariance $\beta^{-1}I_d$. With any fixed Euclidean matrix norm the following estimates hold almost everywhere:
$$
 |j|\le C\sqrt{r d_0},\qquad |q|\le C\sqrt{r h},\qquad
 |E|\le C(\sqrt{r d_0}+d_0). \tag{17}
$$
The first is integration by parts in velocity. The second follows by the conditional Pinsker inequality and boundedness of $\nabla U$, since the conditional equilibrium average of $\nabla_y U$ equals $\nabla A$. For the last, pair $v_y$ with $(W_s)_{v_y}$ under $f_s$. Integration by parts and Cauchy–Schwarz give $|E|^2\le C d_0\operatorname{tr}P\le C d_0(r+|E|)$, which implies (17). Velocity cutoffs are justified by the moment and finite dissipation bounds, as in (3).

Choose $K>2\max r_*$. At every time $s\in[a,b]$,
$$
 \int_{\{r>K\}}r\,dy\le C H(r(s)\mid r_*)\le CY,
$$
since $\Phi(u)=u\log u-u+1$ dominates a positive multiple of $u$ for $u>2$, and $H(r\mid r_*)=\int r_*\Phi(r/r_*)$. Thus each of $j,E,q$ on this cylinder is a sum of two terms:
$$
 \|F_{\rm good}\|_2\le C\delta,\qquad
 \|F_{\rm bad}\|_1\le C\delta\sqrt Y . \tag{18}
$$
Indeed split the square-root terms in (17) at $r=K$, using Cauchy–Schwarz on the high side and (16). Assign the entire $d_0$ term to the second bound since $\delta^2\le\sqrt\beta\,\delta\sqrt Y$. Pointwise majorants can be split proportionally to obtain actual signed components. The same estimates hold for the endpoint currents $j(a),j(b)$ in space alone by the choice of endpoints.

## 2. A periodic estimate without an uncontrolled cutoff error

Let $u=r/r_*$, $w=1/r_*$ and $\kappa=(1+\alpha)/\beta$. The equilibrium relation $\kappa\nabla\log r_*=-\nabla A$ and (4) yield
$$
 \partial_s u=-w\operatorname{div}j,\qquad
 \kappa\nabla_y u=-w(\partial_s j+\operatorname{div} E+j+q).
 \tag{19}
$$
All spatial divergences here are in $y$. This step removes the entire leading potential term, including its varying coefficient.

Translate $[a,b]$ to $[0,1]$. Extend $u$ evenly at both ends and periodically with period 2. In the differentiated terms of (19), extend $j$ oddly and $E$ evenly. In the **undifferentiated** terms extend both $j$ and $q$ evenly. The first equation then holds across the seams. In the second equation the distributional time derivative of the odd current contributes $2j(a)\delta_0-2j(b)\delta_1$ in addition to the reflected interior derivative. Subtract these jumps inside the parentheses. Endpoint traces against smooth spatial tests follow by weak continuity of the phase law and the uniform velocity second moment. This justifies the reflected identities even if one only starts with the weak moment equations.

On the resulting space-time torus, use the product rule on $w$ in (19). Each component of the space-time gradient of $u$ is a sum of undifferentiated sources, first derivatives of sources, and seam measures with no further derivatives. All bulk sources satisfy (18), as do the spatial coefficients of the seam measures. The smooth functions $w,\nabla w$ are bounded. Write $\bar u$ for the unweighted torus mean. Inverting the gradient by $\Delta^{-1}\operatorname{div}$ on nonconstant modes gives a decomposition
$$
 u-\bar u=G+B,\qquad
 \|G\|_2\le C\delta,\qquad
 |\{|B|>\ell\}|\le C\delta\sqrt Y/\ell\quad(\ell>0).
 \tag{20}
$$

Here are the operator details for (20).

* The first- and second-order multipliers of $\Delta^{-1}$ are bounded on $L^2$ by Parseval. A good seam coefficient $J(y)$ times a time delta is also mapped to $L^2$ by the **first** derivative of $\Delta^{-1}$. In spatial frequency $l$ the square norm costs at most a constant times $|\widehat J(l)|^2\sum_{k:(k,l)\ne0}(k^2+|l|^2)^{-1}$, uniformly bounded after division by $|\widehat J(l)|^2$ when nonzero.
* The periodic first-derivative kernel is integrable, so the bad seam measures and bad zero-order sources give $L^1$ bounds. The second derivatives are weak type $(1,1)$. To see both claims, localize the Euclidean fundamental solution near the origin with a smooth cutoff. The difference from the periodic Green function is smooth, since its Laplacian is smooth and mean zero. The first derivative has a locally integrable singularity. For the second derivative apply the Euclidean Calderón–Zygmund bound to finitely many copies of a fundamental box around the output box. Away from the singularity the omitted pieces and derivatives of the cutoff have bounded kernels on those boxes. The Euclidean bound follows from the bounded Fourier multiplier and the standard size and derivative estimates, as in [the proof of (9)](../completion/theorem.md).
* To use the weak bound at $L^1$ input, keep the good part as an $L^2$ function and define $B=u-\bar u-G$. Mollify the entire identity first. The bad pieces of the mollified sources have the same mass bounds, hence the weak estimate by a finite union bound. Pass to the almost everywhere limit of the mollifications of $B\in L^1$ at fixed $T$. This avoids assuming individual singular integrals are integrable at the endpoint.

## 3. Entropy cost of the exceptional set

Use normalized measure on the time circle. The scalar $\bar u$ is bounded above and below by positive constants since $\int r_*u=1$ and $r_*$ is smooth positive. We have
$$
 \int r_*\Phi(u)\ \le\ \int r_*\bar u\Phi(u/\bar u)
$$
because the difference (right minus left) equals $\bar u-1-\log\bar u\ge0$. Let $z_0=|u-\bar u|$. The right integrand is bounded by $C z_0^2$ for all $z_0$ and by $C z_0\log(2+z_0)$ for $z_0\ge1$. On $z_0\le2|G|$ the integral is $O(\delta^2)$. On its complement the tail measure of $z_0$ is bounded by
$$
 C\min\{\delta\sqrt Y/\ell,\ \ell^{-1-1/m}\}
 \quad\text{at level }\ell .
$$
The first bound uses (20) and $z_0\le2|B|$ there. The second uses the uniform space-time integrability (6) from the positive-pressure tensor. For $0<\eta=\delta\sqrt Y\le1$, integrate the tail against $C\ell$ below one and $C\log(2+\ell)$ above one. Up to $\eta^{-m}$ the first bound costs at most $C\eta\log^2(e+1/\eta)$, and the second bound controls the remaining integral by $C_m\eta\log(e+1/\eta)$. For $\eta>1$ the same final bound follows from the uniform entropy bound. Reflection preserves averages. These estimates and (16) imply
$$
 Y'\le\int_a^b\mathcal E(s)\,ds
 \le C\{\delta^2+\delta\sqrt Y\log^2(e+1/(\delta\sqrt Y))\}
 \le C'\delta\sqrt Y\log^2(e+1/\delta). \tag{21}
$$
The last inequality uses $\delta\le\sqrt{\beta Y}$. At $\delta=0$ the zero-source identity (20) forces $u$ constant, hence one, and (16) gives $Y'=0$.

## 4. Iteration

Take $Y_k=\mathcal E(2+4k)$ and the corresponding $\delta_k$. Fix any integer $n\ge1$. If some $\delta_k\le e^{-n^{1/5}}$ for $0\le k<n$, (21), monotonicity and $x\log^2(e+1/x)\le C\sqrt x$ on $(0,1]$ give $Y_n\le C e^{-n^{1/5}/2}$. Otherwise every logarithm on the right in (21) is at most $C n^{1/5}$ for the first $n$ steps. Consequently
$$
 Y_{k+1}\le C n^{2/5}\sqrt{Y_k(Y_k-Y_{k+1})}
 \le \tfrac12 Y_k+C' n^{4/5}(Y_k-Y_{k+1}).
$$
Rearranging gives $Y_k-Y_{k+1}\ge c n^{-4/5}Y_k$ with a fixed $0<c<1$. Iterating $n$ times proves the same stretched exponential bound. Monotonicity between grid times gives (15).

[Work log](log.md) · [Check](check.py) · [Output](check_output.txt). Run `python -B -I -X utf8 check.py` with SymPy. The checks concern algebra and scalar estimates. They do not replace the analytic arguments for the moment equations, singular integrals or entropy.
