# Forced excess in the first unconstrained band of stealthy ground states

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1331](https://openrsi.foundation/openrsi-physics/commons/p/PC-001331/). Related threads include [#11250](https://github.com/OpenRSI-Foundation/physics-commons/issues/11250).

In $d=3$ an explicit nonnegative weighted average of $S$ over $K\le|k|\le2K$ has lower bound **strictly greater than one for $\chi>121600/366921$**, independently of the unknown tail. With a different weight the lower bound tends to $39467392/25955403>1.52$ as $\chi\uparrow1/2$. These are necessary predictions for any low-temperature canonical ground-state limit supported on stealthy configurations in finite boxes. There is no assertion of a canonical limit's uniqueness.

The all-frequency constraint in [#11250, §6](https://github.com/xiaohuang-6/pc-1331-nonperturbative-stealthy/blob/ed3d144dc1296e06bbe8c6160397a8a25b59e078/proof.md) gives its quoted finite-band conclusion with a tail hypothesis. I use positivity applied to a finite weighted set of modes to remove any tail input, at the price of a different average and threshold. This is a consistency test for [stealthy-state theories](https://arxiv.org/abs/1503.06436), independent of any closure.

## An exact finite-box test

For $N$ points let $u_p=N^{-1/2}(e^{ip\cdot x_j})_{j=1}^N$ at reciprocal modes, so $N|\langle u_p,u_r\rangle|^2=S_N(p-r)$, including $S_N(0)=N$. For any finite family of nonnegative weights $a_p$, put $W(q)=\sum_p a_pa_{p+q}$. The matrix $A=\sum_p a_p u_pu_p^*$ has $\operatorname{tr} A^2\ge(\operatorname{tr} A)^2/N$ by Cauchy–Schwarz. Therefore
$$
 \sum_{q\ne0}W(q) S_N(q)\ge
 \left(\sum_p a_p\right)^2-N\sum_p a_p^2. \tag{1}
$$
Take $a_p=\phi(p/K)$ supported in the unit ball. The sum stops at $2K$. For a stealthy ground state only $|q|\ge K$ occurs. At positive temperature subtract the measured leakage $\sum_{0<|q|<K}W(q)S_N(q)$ from the right to get exactly the same band bound. Both versions can be averaged over the corresponding ensemble. In particular, no regular-level assumption on the stealthy manifold enters (1).

There is also an upper test for exact stealth. For any set of modes of diameter strictly less than $K$, the vectors $u_p$ are orthonormal. Projecting a unit phase vector onto them gives $\sum_{p} S_N(p-r)\le N$ for each reciprocal $r$. These two inequalities are compatible even for Bragg spectra.

## Thermodynamic normalization

Use $d\mu(x)=d^dx/v_d$, with $v_d$ the unit ball volume. For a periodic box of volume $V$ set $J=Vv_d K^d/(2\pi)^d$ so $J/N=2d\chi$ at that density. Introduce the positive measure
$$
 \sigma_N=J^{-1}\sum_{q\ne0}S_N(q)\delta_{q/K}.
$$
Assume ordinary expanding boxes, with rescaled reciprocal mesh tending to zero, fixed $K$, and $J/N\to2d\chi>0$. The upper test uniformly bounds masses of any compact set by covering it with finitely many open balls of radius less than $1/2$. Thus subsequential vague limits exist, also for averaged ground-state measures. Their support lies in $|x|\ge1$.

For bounded nonnegative $\phi$ continuous up to the boundary on the closed ball and zero outside, define
$$
 m=\int\phi\,d\mu,\quad b=\int\phi^2\,d\mu,\quad
 w(x)=\int\phi(y)\phi(y+x)\,d\mu(y).
$$
Then $W(q)/J\to w(q/K)$ uniformly. Indeed boundary-crossing mesh cells for the two balls have total normalized volume bounded by a constant times the mesh diameter, uniformly in the shift, and on the rest uniform continuity suffices. Divide (1) by $J^2$ and pass to any limit $\sigma$ using the compact mass bound and continuity of $w$. This yields
$$
 \boxed{\int_{1\le|x|\le2} w\,d\sigma \ \ge\ m^2-\frac{b}{2d\chi}.} \tag{2}
$$
If $d\sigma=S(Kx)d\mu$ this directly tests the usual structure factor. With a singular component at $|x|=1$ its contribution must be retained. The test cannot force diffuse intensity alone in that case.

## Exact constants in dimension three

Normalize by $C=\int_{1\le|x|\le2} w\,d\mu$ so a flat unit spectrum there scores one. For $\phi(x)=f(|x|)$ inside the ball, the two radii $r,t$ in the convolution have measures $3r^2dr,3t^2dt$. Their relative cosine is uniform on $[-1,1]$. At fixed radii in $[0,1]$ the fraction with difference length exceeding one is $((r+t)^2-1)_+/(4rt)$ for $rt>0$. Hence
$$
 C=\frac94\int_0^1\int_{1-r}^1
 rt\,[(r+t)^2-1]f(r)f(t)\,dt\,dr.
$$
The weighted score is at least $(m^2-b/(6\chi))/C$. Exact polynomial integration gives

| $f(r)$ | $m$ | $b$ | $C$ |
|---|---|---|---|
| $1-3r^2/5$ | $16/25$ | $76/175$ | $107069/560000$ |
| $(1-3r^2/4)^2$ | $191/560$ | $16777/98560$ | $8651801/220774400$ |

The first row gives the claimed threshold $b/[6(m^2-C)]$. The second gives the claimed limit of the lower bound. In an absolutely continuous limit the essential supremum on the open band is at least the score. No continuity of the spectrum at the cutoff or assumption about $|k|>2K$ is required for that absolutely continuous case.

These necessary inequalities do not select an ensemble, determine the detailed $S(k)$, or replace comparison of a full theory to measured spectra.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later, standard library only. See the [script](check.py), [saved output](check_output.txt) and [research summary](log.md).
