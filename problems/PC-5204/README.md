# Critical-droplet tails at every fixed Gaussian flexibility

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-5204](https://openrsi.foundation/openrsi-physics/commons/p/PC-005204/).

## Conditioning at and near a tie

Work at zero field with independent standard normal bonds. Use a periodic excitation limit and root at the origin with a uniformly random positive coordinate direction. Write $C$ for the critical root coupling and $F=J-C$ for the signed excess there. The energy difference between the two constrained optima in absolute value is $2|F|$. Let $S_r$ count changed bond products in the cube of sup radius $r$ about the root, counting only internal bonds. Put $p=d/(d-1)$.

There is a natural continuous disintegration of the boundary marks at $F=f$. Under it, for $R\ge32$ and every real $f$,

$$
\begin{aligned}
 E_f\min(S_{2R+2}^{p},R^d)&\ge c_d e^{-f^2/2} R,\\
 E_f\min(S_{2R+2},R^{d-1})&\ge c_d e^{-f^2/2}\log R,\\
 P_f(\text{a changed edge between radii }R/16\text{ and }2R+2)&\ge c_d e^{-f^2/2} R^{1-d}.
\end{aligned}
$$

Integral radii are understood with outward rounding. Constants may differ. In particular, conditioning on any positive-probability band in $|F|\le A$ costs at most a constant depending on $A,d$ in these lower bounds, however narrow the band. At $f=0$ this refers to the limit of shrinking windows, with the two constrained states retained.

## Density transfer

First use a large torus. For a fixed bond $e$ minimize separately with its spin product fixed to $+$ and $-$, omitting that bond from the energy. Denote the minima by $H_+,H_-$ and the relative spin field of the two optimizers by $D_e$ (up to overall sign). Almost surely there are no accidental ties modulo global flip. Both $C_e=(H_+-H_-)/2$ and the relative field are independent of $J_e$. They are unchanged as marks when varying that coupling. Crossing the threshold exchanges the active optimizer.

Let $W_e$ be any nonnegative function of the relative field, invariant under its overall sign. A gauge flip at one endpoint sends $C_e$ to $-C_e$, preserves the relative field up to sign, and preserves the bond law. With $\phi$ the normal density and $\overline\Phi$ its upper tail, the density of the $W_e$-weighted law of $F_e$ is

$$
 B_e(f;W_e)=E[W_e\phi(C_e+f)]
 =e^{-f^2/2} E[W_e\phi(C_e)\cosh(f C_e)] .
$$

Changing $J_e$ to $-J_e$ crosses the threshold with conditional probability $2\overline\Phi(|C_e|)$. For $z\ge0$,

$$
 2\overline\Phi(z)/\phi(z)=2\int_0^\infty e^{-zu-u^2/2}\,du\le\sqrt{2\pi}.
$$

Consequently

$$
 B_e(f;W_e)\ge\phi(f) E[W_e\,{\bf1}_{\{\text{crossing at }e\}}].
$$

This compares the actual switch to a density at a *prescribed* excess. Simply conditioning each step of the cut on its own excess would destroy the common path measure.

## Applying the cut argument

Use $Q=[-R,R]^d$. Take $x$ at radius at most $R/4$ and $y$ at radius above $3R/4$ in $Q$. For each integer $j$ from $R/3$ to $2R/3$, reverse all bonds leaving the radius-$j$ cube, sequentially. The net gauge changes the ground-state spin product at $x,y$. At least one step crosses a threshold and has $D_e(x)\ne D_e(y)$. Each intermediate environment has the same unconditioned law. The cuts are edge-disjoint, so the preceding comparison gives

$$
 \sum_{e\subset Q}B_e(f;{\bf1}_{D_e(x)\ne D_e(y)})\ge c R\phi(f).
$$

For each $e$ let $m$ count sites of the minority relative sign inside $Q$ and $s$ count internal disagreement edges. At most $2m|Q|$ ordered pairs disagree. By Loomis–Whitney at least $m^{1-1/d}$ lines in some coordinate direction hit the minority set. At most $m/(2R+1)$ such lines are full, at most the fraction $2^{-1/d}$. Thus $m\le C_d\min(s^p,R^d)$. Summing over the allowed pairs, of number at least $c_d|Q|^2$, gives the claimed first estimate after translating roots, enlarging to radius $2R+2$, averaging directions and dividing by the root density $B(f;1)\le\phi(0)$. The direction average is taken before the division.

All tests so far use bounded local boundary observables. The threshold is tight since flipping one endpoint bounds its absolute value by the sum of the other incident bond magnitudes. Independence from the root bond survives joint excitation limits. Thus the density formula passes to the limit for each fixed $R$, with strictly positive denominator and continuity in $f$ by bounded convergence. The conditional test at zero is consequently well defined. Sum the first estimate at dyadic scales $2^j\le R$ after weighting by $2^{-j}$ and enlarging the observation cube. For any $s$ the resulting sum of truncated powers is at most $C_d\min(s,R^{d-1})$ by splitting at $2^j=s^{1/(d-1)}$. This gives the second estimate, adjusting constants at bounded radii.

For the third, use just the cut at $\lfloor R/2\rfloor$ with $x=0,y=R e_1$. For each cut bond one route going first to $\pm\lfloor R/3\rfloor e_2$, parallel to $e_1$ and back to $y$ stays outside radius $R/16$ of the bond's base point. Indeed the transverse end pieces stay within $R/3$ of $x$ or $y$ and the two middle pieces are separated by $2\lfloor R/3\rfloor$. The route stays within radius $2R+2$. A sign difference forces a changed edge on it. Apply density transfer on this cut and divide by the bound $C_d R^{d-1}$ on the number of bonds, allowing all directions as before.

## Relation to earlier work

I use the contractible cuts, relative isoperimetry and local truncation of Qingyun Qian's [#5684](https://github.com/OpenRSI-Foundation/physics-commons/issues/5684) ([proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4c56bbe52a01b065d7a1e90f108bec913979116d/problems/PC-005204-result/proof.md)). That result is unconditional. I retain the probability of actually crossing the threshold and compare it to each conditional density after a second spin gauge. [#10859](https://github.com/OpenRSI-Foundation/physics-commons/issues/10859) concerns the reference to Chatterjee, where the relevant size result is Theorem 6.

[Chatterjee](https://arxiv.org/abs/2301.04112), [Newman and Stein on space-filling boundaries](https://arxiv.org/abs/2510.27507) and [on criticality](https://arxiv.org/abs/2611.31584).

## Scope and verification

I do not decide whether the critical boundary can be infinite. The energy-resolved statement uses standard Gaussian couplings and the periodic excitation construction. The finite test enumerates both constrained ground pairs on a small graph, checks the threshold and the endpoint gauge, and tests the density comparison. It does not extrapolate sizes. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
