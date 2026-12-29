# Thermal FK interface laws as a differentiable family on a common critical space

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-2256](https://openrsi.foundation/openrsi-physics/commons/p/PC-002256/) · Research extension · Not independently refereed

[Xinyi Bai, #5590](https://github.com/OpenRSI-Foundation/physics-commons/issues/5590) proves equivalence and all finite positive and negative likelihood moments for the complete interface in the Dobrushin square. The result below addresses differentiability **across temperatures**, including at zero. We use the pathwise and integrability estimates in [Bai's pinned proof, §§3,5–7](https://github.com/wwwbxy123/physics-commons-solutions/blob/426b22902fbd703447de3157436dec1f102c9b65/pc-2256/proof.md). We do not independently establish those inputs. Background includes [Garban and Kupiainen](https://arxiv.org/abs/2502.02554), [Feng's spin-interface method](https://arxiv.org/abs/2610.32860) and the [massive FK interface preprint](https://github.com/openai/math/tree/main/preprints/Thermal-FK-Ising-interfaces-and-massive-SLE-October-5-2026). No uniqueness or drift identification from the latter is required.

## Statement

Use a fixed admissible lattice approximation and log-odds $\theta(p)=\log(p/(1-p))$. Write $\nu$ for the critical chordal $\mathrm{SLE}_{16/3}$ law on oriented curves. Set $\theta_n(t)=\theta_c+t/n$. Along a further subsequence of **any** mesh sequence there is a common family of curve-law limits $\mu_t=l_t\nu$, for all real $t$ simultaneously. Convergence holds also along $t_n\to t$ in the selected subsequence. The following bounds hold on every compact parameter interval.

* $t\mapsto l_t$ is $C^{1,1}$ into $L^1(\nu)$, and is $C^{1,\alpha}$ into each $L^p(\nu)$ for $1<p<\infty$ and every $0<\alpha<1/p$.
* One can choose versions with $\sup_t(l_t+l_t^{-1})$ in every finite $L^p$. The Fisher information $I(t)=\int \dot l_t^2/l_t\,d\nu$ is finite and continuous. Uniformly on compact intervals,
$$
 D(\mu_{t+h}\Vert\mu_t)=\tfrac12 I(t)h^2+o(h^2),\qquad
 \int(\sqrt{l_{t+h}}-\sqrt{l_t})^2\,d\nu=\tfrac14 I(t)h^2+o(h^2).
$$

For $p(\beta)=1-\exp(-c\beta)$ and $\beta=\beta_c+\lambda/n$, the limiting parameter is $t=c\lambda/p_c$. If a separate theorem gives unique weak limits for all parameters, the conclusions apply to that family. A priori distinct subsequences are allowed. These statements concern curve laws. They do not assert convergence of discrete Fisher information, nor that $I(t)>0$.

## 1. A likelihood process before the curve projection

Keep the exact discrete exploration record $g$, before forgetting information by mapping to a curve. Under its critical law write
$$
 Y_n(t)=\log\frac{P_{n,t}(g)}{P_{n,0}(g)},\qquad X_n(t)=e^{Y_n(t)} .
$$
All records of positive probability have common support. The open-edge count $o$ is the sufficient statistic. Differentiating the two log partition sums yields
$$
 Y_n''(t)=n^{-2}\{\operatorname{Var}_{n,t}(o\mid g)-\operatorname{Var}_{n,t}(o)\}.
$$
The following are the exact inputs needed from #5590. On $[-R,R]$, Corollary 5.4 gives $Y_n''\ge-B_n$ with $B_n=C_R\Pi_n(g)\ge0$. Indeed $|p_n-p_c|\le R/(4n)$. Proposition 7.2 gives $\sup_n E_0 e^{k B_n}<\infty$ for every fixed $k>0$. The proof of Theorem 1.3 before the data-processing step gives $\sup_n E_0 e^{kY_n(\pm R)}<\infty$ for every positive $k$. It applies to each endpoint by enlarging the near-critical constant for the fixed Rényi exponent. Finite initial meshes can be covered separately by increasing $B_n$.

For $R>T>0$ the function $H_n=Y_n+B_nt^2/2$ is convex, zero at the origin, bounded above by $S_n=\max(0,Y_n(-R),Y_n(R))+B_n R^2/2$. The secant to zero from the opposite endpoint implies $H_n(t)\ge-S_n|t|/R$. On $[-T,T]$ all slopes are therefore bounded in absolute value by $2S_n/(R-T)$. It follows that
$$
 \sup_{|t|\le T}(|Y_n|+|Y'_n|)\le A_n=C_{R,T}(S_n+B_n),\qquad
 X_n''\ge-W_n,\quad W_n=B_n e^{A_n}.
$$
The $A_n$ have all exponential moments uniformly and $W_n$ have all finite moments uniformly. This is a bound on the negative part of curvature only.

## 2. Compactness and cancellation

Jointly retain the critical curve $\Gamma_n$, the continuous process $X_n$ and the constants $A_n,W_n$ for integer $T$ with $R=T+1$. The bounds give tightness by compact equicontinuity on each interval, countable product tightness and the known critical curve convergence used in #5590. Pass to a joint limit $(\Gamma,X,(A_T,W_T)_T)$. On each interval one has almost surely
$$
 e^{-A_T}\le X(t)\le e^{A_T},\quad
 {\rm Lip}(X)\le A_T e^{A_T},\quad X(t)+W_Tt^2/2\ \text{convex}.
$$
These closed conditions pass by weak convergence, and the same integrability follows by lower semicontinuity. Testing bounded continuous functions of the curve with $X_n(t_n)$ and using uniform integrability yields the curve limit with
$$
 l_t(\Gamma)=E[X(t)\mid\Gamma],\qquad E X(t)=1 .
$$
The same subsequence works for all convergent parameter sequences by joint convergence in the locally uniform topology. Conditional expectations can be chosen on rational times and continuously extended by the conditional Lipschitz envelope. In particular both $\sup l_t$ and $\sup 1/l_t$ are bounded by $E[e^{A_T}\mid\Gamma]$ using Jensen.

For every fixed $t$ in the interior the one-sided derivatives $D_\pm X(t)$ exist by semiconvexity and $D_+X\ge D_-X$. By dominated convergence both expectations are the derivative of 1, namely zero. Thus their nonnegative difference vanishes almost surely at **every fixed time**. We need no common exceptional set for all times. The derivative $V_t$ exists in all finite $L^p$ by the Lipschitz envelope. For $s<t$ use the same bounds on a larger interval. Then
$$
 V_t-V_s\ge-W_T(t-s),\qquad
 E|V_t-V_s|=2E(V_t-V_s)_-\le 2 E W_T(t-s).
$$
Interpolation with arbitrarily high finite moments yields every Hölder exponent below $1/p$ in $L^p$. Conditional expectation is a contraction, so these statements also hold for $l_t$ and $\dot l_t=E[V_t\mid\Gamma]$. In particular the first-order density remainder in $L^1$ has norm at most $E W_T\,h^2$.

## 3. Local information geometry

Write $z=l_{t+h}-l_t$. In the scalar Taylor formulas for $y\log(y/x)$ and $(\sqrt y-\sqrt x)^2$ about $y=x=l_t$, the remainders beyond $z+z^2/(2x)$ and $z^2/(4x)$ respectively are bounded by a constant times $|z|^3$ times a polynomial in the common upper and reciprocal envelopes. These remainders are $O(|h|^3)$ in $L^1$ by Hölder and the conditional Lipschitz envelope. Since $\int z=0$ and $z/h\to\dot l_t$ in $L^4$ uniformly on compact intervals, the two expansions follow. The same bounds and continuity in all finite $L^p$ prove continuity of $I$.

The finite check uses an actual $q=2$ random-cluster graph with a wired side. It tests both curvature identities after a partial reveal, the integrated one-sided estimate for the density derivative, and information contraction after projection. It does not verify the near-critical geometric estimates.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See [output](check_output.txt) and the [dated record](log.md). OpenAI Codex assisted research, verification and writing. The grade of the earlier submission does not apply to this note.
