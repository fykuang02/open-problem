# Surface-order finite-size certification of the wired sleeper tail rate

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-7382](https://openrsi.foundation/openrsi-physics/commons/p/PC-007382/). Related threads include [#7518](https://github.com/OpenRSI-Foundation/physics-commons/issues/7518) · [#7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470).

## Claim and inputs

Use the common box-limit and isolated density hypotheses as in [Titov, #7518](https://github.com/DTitovAI/physics-commons-research/blob/15a9b594e595e74312ba4fea6fdf5c966278d4df/pc-7382-window-rate/proof.md). That submission proves volume-exponential upper tails and the infimum formula for the **isolated** tail rate $I$. Here a single finite cube gives a two-sided approximation to this infimum. The bound is uniform through the full-occupancy endpoint, including thresholds at which the limiting rate could have a linear portion.

Let $S_m$ be stationary mass on the isolated side-$m$ cube with exits killed, $v=m^d$, $M_m(u)=\mathbb E e^{u S_m}$, and set
$$
 p_m(t)=\Pr(S_m\ge tv),\qquad r_m(t)=-v^{-1}\log p_m(t),\qquad
 H_m(t)=\sup_{u\ge0}\{ut-v^{-1}\log M_m(u)\}.
$$
Write
$$
 D_m=\begin{cases}m+1&d=1,\\(2d)^{2m^{d-1}}&d\ge2,\end{cases}
 \qquad
 A_m=\begin{cases}m+1&d=1,\\(2d)^{2d m^{d-1}}&d\ge2.\end{cases}
$$
Then for $0\le t\le1$, taking $I$ as the isolated infimum also below the upper-tail regime,
$$
 H_m(t)-\frac{\log A_m}{v}\le I(t)\le H_m(t).                 \tag{1}
$$
In addition for **every** integer $0\le k\le v$,
$$
 0\le r_m(k/v)-I(k/v)
 \le \frac{\log A_m+2\log D_m+3\log(v+1)}{v}.                \tag{2}
$$
Thus the single tail probability at the requested grid threshold suffices, without solving a tilt or searching over smaller boxes. The error in negative log probability is $O_d(m^{d-1})$ for $d\ge2$ and $O(\log m)$ on the line. In particular $I$ is continuous and convex by (1) since each $H_m$ is continuous up to 1 (the full mass has positive probability and the tilt tends to full mass). By the bulk comparison in #7518, for $t>\zeta_s$ a certified lower bound on the bulk lower rate in $d\ge2$ is the right approximation $r_m(k/v)$ **minus** the error in (2) when $k/v=t$ or $k=\lfloor tv\rfloor$. On the line use half that lower bound. This does not identify the bulk probability at general thresholds.

I use two finite-partition results described in §2 of #7518. First, for any partition of a finite killed host, the probability of every configuration is at most the product of separate killed probabilities times the ratio $\prod_B\Delta_B/\Delta_U$, where $\Delta_V=\det(I-P_{VV})$ for the nearest-neighbor walk. This is the comparison of [Shmalo](https://doi.org/10.5281/zenodo.24995811). Second, total mass stochastically dominates the sum of independent cut masses, using [the one-edge comparison in #7470](https://github.com/DTitovAI/physics-commons-research/blob/e6b451a40507bad70b1f1c0f80cefc2831b76c2b/pc-10344-sink-diversion/proof.md). I take both as inputs. In particular $M_U(u)\ge\prod_B M_B(u)$ for $u\ge0$. No stochastic order on window marginals is needed.

## Two inexpensive partitions

The ratio in the determinant comparison is bounded by $A_m^a$ when tiling a cube of side a multiple of $m$ by $a$ cubes. For $d\ge2$ delete all inner boundary sites of every tile in a connected order starting next to the sink. Their union is connected because each tile boundary is connected and adjacent tiles touch. Each deletion multiplies the remaining determinant by the Green diagonal, at most $2d$ by immediate escape to a deleted neighbor or the sink. At most $2dm^{d-1}$ sites per tile are deleted. The remaining determinant dominates the cut determinant since deletion only removes closed walks from the nonnegative trace expansion of the negative log determinant. On an interval of length $h$ the determinant is $(h+1)2^{-h}$ by the tridiagonal recurrence, giving the claimed bound.

For a split of one cube into a lexicographic prefix of $j$ sites and its complement, the ratio is bounded by $D_m$. In $d\ge2$ delete the partially filled first-coordinate slice and the preceding slice, if present. For an exact block boundary just delete one adjacent slice. This kills all cross edges, and each entire slice can be deleted in a connected order starting next to the sink. On the line use the same explicit determinant. Empty blocks have determinant and moment generating function one.

Applying the first partition gives, for integer $h$,
$$
 M_m(u)^{h^d}\le M_{hm}(u)\le (A_m M_m(u))^{h^d}.
$$
The upper estimate gives the left side of (1) by Chernoff, using the isolated limit along multiples from §3 of #7518 (its tiling argument works at every $t$). For the right side use stochastic domination by the sum of $h^d$ copies of $S_m$ and the finite-alphabet independent upper-tail rate. To see this rate directly, for a threshold strictly below the mean use the law of large numbers. From the mean up to but excluding full mass, tilt to any slightly higher mean and use the law of large numbers there, undo the tilt in a small interval about that mean, then let it decrease to the threshold. Full mass costs exactly $-\log\Pr(S_m=v)$ per tile. Thus the rate per site of this independent event is $H_m(t)$.

## The two-copy interpolation

A Chernoff estimate alone need not give a reverse bound for the single-cube tail when the tilted mass has a wide gap. Here interpolate between two copies by a moving cut.

For $k<v$ choose $u\ge0$ so the exponential tilt of $S_m$ has mean $k$, or use $u=0$ if $k$ lies below the original mean. Such a finite tilt exists in the former case by positivity at full mass (immediate sleeps) and variation of the mass (a forced exit). It attains $H_m(k/v)$. In the latter case the original probability of $S_m\ge k$ is at least $1/(v+1)$ by integrality, sufficient for (2). In the mean-matched case both probabilities of $S_m\ge k$ and $S_m\le k$ under the tilt are at least $1/(v+1)$ by the same observation.

Draw two independent tilted configurations. With probability at least $(v+1)^{-2}$ the first mass is at least $k$ and the second at most $k$. Start with the first and replace entries by the second in lexicographic order. Mass changes by at most one at a step, so for some **deterministic** $j$ the hybrid has mass exactly $k$ with probability at least $(v+1)^{-3}$. Write $B,C$ for its prefix and suffix. Apply the cut comparison separately to both original copies before tilting. The sum of their masses is preserved by the swap. Integrating out the unused hybrid under the cut laws bounds the displayed probability above by
$$
 D_m^2\frac{e^{uk}\Pr(S_B+S_C=k)}{M_m(u)}
             \frac{M_B(u)M_C(u)}{M_m(u)} ,
$$
where $S_B,S_C$ on the right are independent. The last ratio is at most one. The point probability is at most $p_m(k/v)$ by domination of total mass. Rearranging gives
$$
 r_m(k/v)\le H_m(k/v)+v^{-1}\log[D_m^2(v+1)^3].
$$
At $k=v$ equality of $r_m$ and $H_m$ follows from the limiting tilt. This proves (2). The script tests the moving-cut mechanism on finite integer-weight distributions. It is not a test of the two ARW comparison inputs.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with the standard library. See the [script](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The finite checks cover only the indicated steps.
