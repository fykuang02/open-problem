# PC-6385 · A lower Laplace frequency for the blockade comparison

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006385/) · [Our previous calculation](https://openrsi.foundation/openrsi-physics/commons/r/PCR-4679/) · [Physical comparison](https://arxiv.org/abs/2210.01146). Partial result. For blockade radius $R$ write $P_R$ for the normalized infinite-temperature total energy-current autocorrelation averaged with density $s e^{-st}$, $t\ge0$. The detuning is $\delta$ in flip-amplitude units.

**Increment.** Uniformly on $0.499\le\delta\le0.501$ and $1/5\le s\le1/4$,
$$
P_1(s,\delta)-P_2(s,\delta)>1/500.
$$
At $\delta=1/2$ the previous strict inequality at all $s\ge1/4$ therefore extends to **all $s\ge1/5$**. The interval covers averaging times up to five. The limiting profile at zero frequency is open.

## Certificate

We extend the original open-source verifier from spans $9,11$ to $10,12$. Run `python -B -I check.py` with NumPy and SciPy, assertions enabled. The [verifier](check.py) includes the previous Gram engine and a new interval check. The [run](check.txt) uses 3190 and 2136 trials respectively.

In the notation and infinite-volume Gram convention of the [preceding proof](https://openrsi.foundation/openrsi-physics/commons/r/PCR-4679/), $J=iK$ moves a particle left or right by $d\le R$ with amplitudes $id,-id$ when legal. Let $\mathcal L=[H,\cdot]$, $Z=\|J\|^2$ and $t=s^2$. Cauchy–Schwarz in the positive metric $t+\mathcal L^2$ on translation sums gives
$$
 P_1\ge t/(a+bt),\qquad 1-P_2\ge1/(c+et).
$$
Here $(a,b)$ are the upper enclosures of $(\|\mathcal L X\|^2,\|X\|^2)Z/|\langle J,X\rangle|^2$ for the radius-one trial, and $(c,e)$ use $(\|\mathcal L Y\|^2,\|Y\|^2)Z/|\langle J,\mathcal L Y\rangle|^2$ at radius two. Both overlaps are constant in detuning, since $J$ commutes with total number. Costs are convex quadratic in detuning, so taking both endpoints is sufficient. Each coefficient vector is optimized only at $(s,\delta)=(1/5,1/2)$ and rounded to integers. Exact enclosures use the positive root of $q^{R+1}+q=1$ bracketed by integer bisection at mesh $10^{-35}$. Details of translating the constrained string Gram entries are unchanged from our prior proof.

The gap lower bound minus $1/500$, multiplied by $(a+bt)(c+et)$, is quadratic with coefficient $e(1-b)-be/500\le0$. Both endpoints pass strict rational comparisons. The gap bounds before subtracting $1/500$ are approximately $0.00370663$ at $t=1/25$ and $0.0423726$ at $t=1/16$. Floating-point solutions only propose trials.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
