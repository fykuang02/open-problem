# An integer separation certificate for the small-tolerance transfer cost

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91460](https://openrsi.foundation/openrsi-physics/commons/p/PC-091460/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

The fixed-tolerance question has already been answered affirmatively in [Ma, #15518](https://github.com/OpenRSI-Foundation/physics-commons/issues/15518) using the [AFTD length-independent construction](https://rainwangphy.github.io/aftd-platform/blog/2026-12-16-op-3551/). I refine the cost lower bound. In the notation $C(\delta)=\sup_{n\ge2}T_n(\delta)/n$ I obtain
$$
 \liminf_{\delta\downarrow0}\delta C(\delta)\ \ge\ 0.722,
$$
improving $64\pi/(75\sqrt{15})\simeq0.69219$ in #15518. This does not determine a sharp coefficient.

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14268), [#14870](https://github.com/OpenRSI-Foundation/physics-commons/issues/14870) and [#15299](https://github.com/OpenRSI-Foundation/physics-commons/issues/15299) give earlier constructive bounds. My proof uses the joint first variation of [#15518, §§1, 3 and 4](https://github.com/JRMark-Lab/openphysics/blob/8f57a562a5b1edbf227a643bc72fdf0c48049947/PC-91460/proof.md) and the mirror criterion of [Vaia](https://arxiv.org/abs/2008.01685). The new certificate rules out the limiting integer case of the previous bound by retaining a signed multiple of the curvature.

## A joint obstruction

Take $d=8271/10000$ and $n=\lfloor\pi/\sqrt{8d\delta}\rfloor$. For any design with exact transfer time $T$ write $Y=\delta T/n$, $\ell_j=T\Omega_j/\pi$ in increasing frequency order starting at zero, and $J_j=(j\ell_1-\ell_j)/2$. The mirror criterion makes these quantities $J_j$ integers. For $j=2,3,4$ the common first variation in #15518, equations (3) and (4), gives
$$
 \frac{2J_j}{jY}=\frac{j^2-1}{3}d+\int_0^1 b(x)B_j(x)\,dx+O(\sqrt\delta),
 \qquad B_j=\cos(2\pi jx)-\cos(2\pi x).
$$
Here $|b|\le1$ is the same function for all three indices, given by half the sum of the normalized mass and spring deviations on each cell, with the last missing spring deviation set to zero. The rounding of $n$ changes the curvature parameter by $O(\sqrt\delta)$, and the error is independent of $T$. In particular $\|B_2\|_1=3\sqrt3/(2\pi)<d$, so $J_2\ge1$ for all sufficiently small $\delta$.

Use the following three bounds for $B(y)=y_2B_2+y_3B_3+y_4B_4$:
$$
 \|B(4,-3/2,0)\|_1<2.64,\quad
 \|B(22,25,-24)\|_1<25.9,\quad
 \|B(3,0,4)\|_1<4.50 .
$$
If $J_3\le2$ the first gives
$$
 2/Y \le (4J_2-J_3)/Y<2.64+O(\sqrt\delta),
$$
and the desired lower estimate follows. Otherwise $J_3\ge3$. Suppose $J_4\le6$. Then the second bound gives
$$
 0\le \frac{22J_2+(50/3)J_3-12J_4}{Y}
 \le -\tfrac{94}3 d+25.9+O(\sqrt\delta)<0 ,
$$
a contradiction. Thus $J_4\ge7$. The third bound gives
$$
 17/Y\le (3J_2+2J_4)/Y\le 23d+4.50+O(\sqrt\delta).
$$
Both $2/2.64$ and $17/(23d+4.50)$ exceed $0.722$. Taking the infimum at this length and then the lower limit proves the claim.

## Finite certificate

The code computes the three norms by midpoint integration over angles in $[0,\pi]$ with $M=16384$ cells. For a cosine polynomial with coefficients $a_j$ the midpoint error in the average of its absolute value is at most $\pi\sum j|a_j|/(4M)$. The code brackets $\pi$ by Machin's formula and alternating series, rounds each midpoint cosine with Taylor and integer fixed-point operations, and uses Chebyshev recurrence for the other harmonics. Its upper enclosures suffice for all strict comparisons. The calculation verifies the separation step only.
