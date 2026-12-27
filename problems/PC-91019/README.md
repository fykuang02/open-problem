# PC-91019 · A capped crossing test for binary clocks

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091019/). **Partial result.** For arbitrary finite hidden chains in the question I get
$$
 \Delta(S)\le C S^{-5/8}(\log S)^{1/4}
$$
at large $S$. This improves the exponent $21/40$ in [Zhang and Cui, proposal #9134](https://github.com/OpenRSI-Foundation/physics-commons/issues/9134). It does not reach the conjectured $3/2$.

I use the Gaussian budget and sign approximation of [their proof, Sections 3–7](https://github.com/DelicateNorman/binary-flip-cost/blob/d08178ab16aa324ab039c21abba751d8b9f5fa9c/proof.tex). The changes are a bounded tangent test in the state normalization, a comparison with the actual **two-direction** edge budget, and integration of the time envelope before taking a maximum. For background on different correlation constraints see [Dechant et al.](https://arxiv.org/abs/2303.13038).

## Setup

Write $u(t)=e^{tL}b$ for the predicted bit, $\langle\cdot\rangle$ for the stationary mean, $e=\varepsilon$, $c_{ij}=(q_{ij}+q_{ji})/2$, $J_{ij}=q_{ij}-q_{ji}$. Use
$$
 D(v)=\sum_{i<j}c_{ij}(v_i-v_j)^2,\qquad
 \sigma_i=\frac1{2\mu_i}\sum_j J_{ij}^2/c_{ij}.
$$
Only present edges enter. Then $\langle\sigma\rangle\le\Sigma$ by the logarithm inequality, $m(t)=\langle u(1-u)\rangle\le e$ and $\int_0^1D(u)\,dt\le e/2$ since $m'=2D(u)$ and $\langle|u(1)-(1-b)|\rangle=e$. We can assume $e$ small and $e\sqrt\Sigma\le2$. Set
$$
 r=e^{1/4},\quad M=\log(1/e),\quad \eta=rM^{1/4}.
$$
Here powers of $e$ denote powers of the error probability.

There is a vector $z^*$ with sup norm at most one,
$$
 \langle|z^*-(1-2b)|\rangle\le C\eta,\qquad D(z^*)\le C e^{-1/2}M^{-1/2}.
$$
Indeed choose $v\le e^{3/2}M^{1/2}$ with $D(u(v))\le e/(2e^{3/2}M^{1/2})$ and use $z^*=1-2u(v)$. As in Section 7 of the proposal, differentiating $\langle u(w)u(v-w)\rangle$ cancels the symmetric generator. With $L_a$ the antisymmetric part, $|\langle u(w)L_a u(v-w)\rangle|\le\sqrt{\Sigma D(u(v-w))}$ by edge Cauchy–Schwarz. Integrate to $v/2$ to bound $\langle|u(v)-b|\rangle$ by $2m(v/2)+C\sqrt{\Sigma ve}$.

## Gaussian quantities

Let $s=r+(1-2r)t$, $a=\sqrt{s/(1-s)}$, $z=\Phi^{-1}(x)$ with $\Phi,\phi$ standard Gaussian CDF and density. Define
$$
 h(t,x)=\int_0^x [1-2\Phi(a\Phi^{-1}(y))]\,dy,\quad
 T=h_t=\frac{(1-2r)\phi(z)\phi(az)}{\sqrt{s(1-s)}},\quad
 B=-h_{xx}=\frac{2a\phi(az)}{\phi(z)}.
$$
Write $R(x,y)=h(t,x)+h_x(t,x)(y-x)-h(t,y)$. Differentiation, stationarity and $0\le h\le\min(x,1-x)$ give
$$
 \int_0^1\left[\langle T\rangle+\sum_{i,j}q_{ij}R(u_i,u_j)\right]dt
 =\langle h(1,u(1))\rangle\le e .
$$
Let $\chi$ be zero outside $[r,1-r]$, one on $[2r,1-2r]$, and linear between. Set
$$
 p=\chi\sqrt T,\quad w=\chi\sqrt{TB}
 =\chi\sqrt{\frac{1-2r}{\pi(1-s)}}\exp(-a^2z^2/2),
 \qquad K(t,x)=\int_0^x w(t,y)\,dy .
$$
The uncut integral is $\sqrt{(1-2r)/\pi}$ by Gaussian integration. On the cut tails the uncut integrand decreases in $s$ for small $r$ (there $z^2>1$), starting bounded. Thus $K(t,1)=1/\sqrt\pi+O(r)$ and $\int|K_t(t,1)|\,dt=O(r)$. Directly
$$
 \|w\|_\infty\le Cr^{-1/2},\quad
 \int_0^1\sup_x w(t,x)^2\,dt\le CM,\quad
 \|w_t\|_\infty\le Cr^{-3/2},\quad
 \mathrm{Lip}_x w\le Cr^{-2}.
$$
For example use boundedness of the Gaussian times a fixed polynomial in $az$, with $z'=1/\phi(z)\le C/r$ inside the cutoff and $|\partial_t\log a|\le C/r$.

A useful sharper estimate is $\mathrm{Lip}_x p\le Cr^{-7/8}$. Before cutoff the square root is proportional to $[s(1-s)]^{-1/4}\exp[-z^2/(4(1-s))]$ with bounded multiplier. If $s\le3/4$, differentiating in $x$ costs at most $Cr^{-1/4}|z|/\sqrt{\phi(z)}$, at most $Cr^{-3/4}\sqrt M$. On the cutoff ramps $\phi(z)\le Cr\sqrt M$ by the Gaussian tail inequalities, so the cutoff derivative contributes at most $Cr^{-3/4}M^{1/4}$. If $s>3/4$, division by $\phi(z)$ leaves at least $\exp[-z^2/(8(1-s))]$ decay. The derivative is bounded by $C(1-s)^{-3/4}$ and the cutoff derivative is bounded using $\exp[-z^2/(4(1-s))]\le C\phi(z)^2$. Logarithmic factors fit the claimed power.

## A bounded state weight and the crossing

Put $T_i=\int_0^1p(t,u_i)^2dt$, $\lambda=\langle T_i\rangle/e\in[0,1]$ and
$$
 l_i=\min(3,\sqrt{e/T_i}),\qquad Y_i=z_i^*l_i w(t,u_i).
$$
At zero take $l_i=3$. For $x\ge0$, $\min(3,x^{-1/2})\ge\sqrt2(3/2-x)$ by the tangent at $1/2$. In particular $\langle l\rangle\ge\sqrt2(3/2-\lambda)$. As a function of $\sqrt{T_i}$ the weight is $9/\sqrt e$-Lipschitz. The reverse triangle inequality in time and the bound on $p$ give $D(l)^{1/2}\le Cr^{-7/8}$.

Apply the chain rule to $I=\int_0^1\langle Y Lu\rangle\,dt$. The change of $K(t,u_i)$ contributes the signed crossing $(1-2b_i)/\sqrt\pi$ up to mean absolute error $O(r+er^{-1/2})$ using the endpoint estimate. The integrated partial derivative of $K$ costs $O(r+er^{-3/2})$ in mean absolute value by comparison to the closer binary endpoint and $\langle\min(u,1-u)\rangle\le2e$. Consequently
$$
 I\ge \sqrt{2/\pi}(3/2-\lambda)-C\eta .
$$
For the symmetric part the integrated energy norm of $Y$ is bounded by
$$
 \left(\int D(Y)\right)^{1/2}
 \le C\sqrt M\left(D(z^*)^{1/2}+D(l)^{1/2}\right)+Cr^{-2}\sqrt e .
$$
This follows by expanding one factor at a time and using the integrated squared envelope of $w$ for the first two. Multiplying by $\sqrt{e/2}$ shows the symmetric term is $O(\eta)$.

## Actual edge curvature

For $x=u_i$, $y=u_j$ define the symmetric edge factor
$$
 b_{ij}^2=\frac{q_{ij}R(x,y)+q_{ji}R(y,x)}{c_{ij}(x-y)^2}.
$$
Set it to zero for equal endpoints, which give no flux. For $x\ne y$ this is an average of $B$ on the segment, since the two triangular kernels each integrate to $1/2$. In the antisymmetric flux replace $w(t,x)$ by $\min(w(t,x),p(t,x)b_{ij})$. The pointwise loss is at most $Cr^{-5/2}|x-y|$. Indeed for $|x-y|\ge r^2/2$ use the sup norm. For shorter segments starting in the support, $|(\log B)'|=|1-a^2||z|/\phi(z)\le C/r^2$ throughout by the Gaussian tail bound. Hence $b_{ij}\ge\sqrt{B(x)}\exp(-C|x-y|/r^2)$. This proves the loss estimate. With $|J_{ij}|\le2c_{ij}$ the integrated cost is at most $Cer^{-5/2}=O(\eta)$.

For the retained flux set $D_i^b=(2\mu_i)^{-1}\sum_j c_{ij}b_{ij}^2(u_i-u_j)^2$. Its mean integrated over time is at most $e(1-\lambda)$ by the budget. Apply Cauchy–Schwarz to the edge sum, then in time at each state, then over states. The absolute integrated retained contribution is at most
$$
 \left\langle l_i\sqrt{\sigma_i T_i}\left(\int D_i^b\right)^{1/2}\right\rangle
 \le e\sqrt{\Sigma}\sqrt{1-\lambda}.
$$
Thus $\sqrt{2/\pi}(3/2-\lambda)\le e\sqrt\Sigma\sqrt{1-\lambda}+C\eta$. The left side stays bounded away from zero, so $1-\lambda$ does too under our assumption. Since $3/2-\lambda\ge\sqrt{2(1-\lambda)}$, we obtain $e\sqrt\Sigma\ge2/\sqrt\pi-C\eta$. For $\Sigma\le S$ only $e\le2/\sqrt S$ needs consideration. Monotonicity of $e\log(1/e)$ near zero now gives the stated estimate uniformly before taking the infimum.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
