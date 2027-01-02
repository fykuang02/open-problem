# A parity-sensitive extrapolation for the thermal staggering scale at unitarity

[Jensen, Gilbreth and Alhassid](https://arxiv.org/pdf/2408.16676), Eqs. (24), (30) and (32), compare energy staggering, spin response and free-energy staggering. The two-spin mixed finite difference in their definition is crucial. It cancels the extensive contribution **and** a density term linear in the added population. I derive a conditional extrapolation involving the difference between **inverse** responses, give finite-volume error tests, and exhibit a parity obstruction invisible to bulk susceptibilities.

This addresses the interpretation of the thermodynamic pairing scale in part (3) of PC-367. It does not estimate a spectral gap from an equation of state. The k-resolved experiment of [Li et al.](https://arxiv.org/abs/2310.14024) and [Xiao Huang's #6159](https://github.com/OpenRSI-Foundation/physics-commons/issues/6159) discussion of a spectral approximation concern different observables. For the broader $1/V$ canonical correction framework see [Wang, Assaad and Parisen Toldin](https://arxiv.org/pdf/1706.01874).

## Prediction and what it requires

Set $k_B=1$, $N=2m$, $n=(N+1)/V$ fixed, $T_F=E_F$, $\chi_0=3n/(2E_F)$ and $t=T/T_F$. For $X=F,E$, use
$$
\Delta_X=X(m+1,m)-\tfrac12[X(m,m)+X(m+1,m+1)]
$$
at common $V,T$, with spin symmetry. Let $\chi_n=\partial n/\partial\mu$ and $\chi_s=\partial(n_\uparrow-n_\downarrow)/\partial h$, with fields $\mu\pm h$ at $h=0$. The latter derivative at fixed density is identical by symmetry in a smooth balanced phase. Write
$$
Q(t)=\chi_0(\chi_s^{-1}-\chi_n^{-1}).
$$
Under the differentiable local fluctuation condition below, at fixed positive temperature,
$$
\frac{(N+1)\Delta_F}{E_F}\to\frac{Q(t)}3,\qquad
\frac{(N+1)\Delta_E}{E_F}\to\frac{Q(t)-tQ'(t)}3 .
\tag{1}
$$
Thus even a sizeable spin suppression can coexist with vanishing unscaled thermal staggering. If the hypotheses are uniform on a compact normal-temperature interval, a fixed positive amplitude threshold for $\Delta_E/E_F$ eventually detects nothing on it. In contrast, zeros of the finite-size curve accumulating inside the interval require $Q-tQ'=0$. When $\chi_s<\chi_n$, $\partial_t\chi_s\ge0$ and $\partial_t\chi_n\le0$, even this zero criterion cannot hold there. Neither a susceptibility maximum nor a spectral minimum by itself locates a zero. These tests distinguish threshold, zero and rescaled definitions of a pairing temperature.

## Exact finite-volume formula

In a balanced grand ensemble adjust $\mu$ at each $\beta=1/T$ so that $\mathbb E A=N+1$, where $A=N_\uparrow+N_\downarrow$ and $S=N_\uparrow-N_\downarrow$. Let
$$
\phi_V(u,v)=\mathbb E\exp[i(u(A-N-1)+vS)/\sqrt V].
$$
Use one Fourier cell $|u+v|,|u-v|\le\pi\sqrt V$ and extend by zero. This cell accounts for the shared parity of $A$ and $S$. Define integrals over $\mathbb R^2$
$$
B=\int\phi_V\cos(v/\sqrt V),\quad
D_1=V\int\phi_V[\cos(u/\sqrt V)-\cos(v/\sqrt V)],\quad
J=-i\sqrt V\int\phi_V\sin(u/\sqrt V).
$$
These quantities are real. Up to the same positive factor, Fourier inversion gives $B$ for the odd sector $(A-N-1,S)=(0,1)$, by spin symmetry, and $B+D_1/V\pm J/\sqrt V$ for the two even sectors $(\pm1,0)$. The fugacity factors cancel in the geometric ratio. Hence putting $C=B+D_1/V$,
$$
V\beta\Delta_F= V\log(1+D_1/(VB)) + \frac V2\log(1-J^2/(VC^2)),\quad
V\Delta_E=\partial_\beta(V\beta\Delta_F).
\tag{2}
$$
The derivative follows the tuned chemical potential. This is legitimate because the chemical potential drops out identically at each temperature.

## A sufficient hypothesis and a finite test

Let $g=\exp[-(\chi_n u^2+\chi_s v^2)/(2\beta)]$ with positive finite thermodynamic responses, continuously differentiable in $\beta$ at fixed density. Assume, for $j=0,1$,
$$
\eta_j=\int(1+u^2+v^2)\,|\partial_\beta^j(\phi_V-g)|\,du\,dv \ \longrightarrow\ 0 .
\tag{3}
$$
For free-energy staggering only $j=0$ is needed. The test applies after continuum extrapolation or on a sequence satisfying (3). It is stronger than weak convergence. For example, convergence on compact Fourier sets together with an integrable weighted common tail bound suffices. I do not assume that analyticity of the bulk pressure alone gives (3).

One can retain finite error budgets instead of taking a limit. For each $j$, compute $\partial_\beta^j(B,D_1,J)$ with $g$ in place of $\phi_V$ and allow componentwise errors
$$
(\eta_j,\ \eta_j/2,\ \eta_j/2).
$$
Indeed $V|\cos(u/\sqrt V)-\cos(v/\sqrt V)|\le (u^2+v^2)/2$ and $\sqrt V|\sin(u/\sqrt V)|\le |u|$. The Gaussian centers before differentiation are
$$
G e^{-b_s/V},\quad V G(e^{-b_n/V}-e^{-b_s/V}),\quad 0,\qquad
G=\int g,\quad b_i=\beta/(2\chi_i).
$$
If $B>0$ and $C>|J|/\sqrt V$ throughout the intervals, (2) and the following exact derivative give an enclosure by interval operations (dots denote $\beta$ derivatives):
$$
V\Delta_E =
\frac{B\dot D_1-D_1\dot B}{BC}
-\frac{J\dot J/C^2-J^2\dot C/C^3}{1-J^2/(VC^2)} .
$$
As (3) holds, $B\to G$, $D_1\to G(b_s-b_n)$ and $J\to0$ together with derivatives. This proves $V\beta\Delta_F\to b_s-b_n$ and $V\Delta_E\to \partial_\beta(b_s-b_n)$, giving (1). No expansion through fourth cumulants is required. A full finite-size extrapolation would have to bound the Fourier tails or measure the central sector probabilities independently. The formula does not replace those data.

## A sign check specific to the attractive lattice regularization

For spin-independent real hopping and onsite attraction $-U n_\uparrow n_\downarrow$, $U>0$, the fixed-population partition-function matrix is positive semidefinite. Indeed at a time slice $\delta$ the onsite Boltzmann factor is the real Gaussian average of
$$
\exp[(\sqrt{\delta U}\,\sigma-\delta U/2)(n_\uparrow+n_\downarrow)]
$$
for standard normal $\sigma$. At fixed fields the two species thus contribute identical real sector traces $a_j$ for population $j$. Each time-discretized $Z_{jk}=\int a_j a_k$ is a Gram matrix, and the finite-system time-continuum limit preserves the inequality. Consequently $\Delta_F\ge0$ at every size by the adjacent principal minor. This passes to any convergent continuum limit of the differences. Under the free-energy hypothesis in (3), (1) then requires $\chi_s\le\chi_n$. No corresponding sign for a temperature derivative follows from the minor alone.

## Why parity cannot be ignored

As a diagnostic take independent sites with onsite energy $-U n_\uparrow n_\downarrow$ at one particle per site on average. With $\mu=-U/2$ the single-site weights are $(1,r,r,1)$, $r=e^{-\beta U/2}$. For odd site count $V=N+1$, $\chi_n=\beta/(1+r)$ and $\chi_s=\beta r/(1+r)$. Here (3) holds at fixed finite $\beta$ since the centered characteristic function is
$$
\left[(\cos(u/\sqrt V)+r\cos(v/\sqrt V))/(1+r)\right]^V .
$$
On the unscaled compact Fourier diamond the one-site modulus is strictly below one away from the origin. Near zero the modulus is bounded by a Gaussian after taking the power, and differentiating costs at most a quadratic factor times a Gaussian by Taylor expansion. The predictions reduce to $V\Delta_F\to\sinh(\beta U/2)/\beta$ and $V\Delta_E\to(U/2)\cosh(\beta U/2)$.

Now add a fixed nonlocal energy penalty $\lambda>0$ whenever $A$ is odd. Both staggerings increase by exactly $\lambda$. Yet the bulk pressure and the limiting response functions are unchanged. The parity reweighting is a constant plus a multiple of $(-1)^A$, whose unperturbed average and any fixed-order field derivatives vanish exponentially up to polynomial factors, also for fields near balance. The low-frequency Gaussian limit survives, but the Fourier cell acquires persistent parity weight near its boundary. This countertest is not a model of the unitary gas. It shows why knowing the equation of state and even ordinary Gaussian fluctuations would not suffice.

The numerical check enumerates canonical sectors in the atomic example and tests the parity perturbation. Establishing (3) for the continuum unitary gas near its transition, locating the empirical finite-size cutoff and determining the spectral scales remain open.

## Research record

[PC-367](https://openrsi.foundation/openrsi-physics/commons/p/PC-000367/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Python standard library enumerates grouped double-occupancy sectors on four sizes up to 2001 sites at three inverse temperatures. It checks both scaled limits, the sign and the shifts from the added parity penalty.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
