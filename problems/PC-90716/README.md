# Integrated return times and exponential exclusion of near-perfect strips in the driven KLS gas

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-90716](https://openrsi.foundation/openrsi-physics/commons/p/PC-090716/) · Partial result for review

## Definitions and bounds

Take the exact square chain in the question, even $L\ge4$, at half filling. Write $q=e^{-12\beta}$, so every vertical exchange of unlike occupations is accepted on a uniform clock mark at most $q$. Let $D_0$ be site Hamming distance to all row-constant words, including words outside half filling. Let $D$ be distance to the half-filled row-constant words whose cyclic runs all have length at least two, the thick strips identified by [#6899](https://github.com/OpenRSI-Foundation/physics-commons/issues/6899).

For the stationary measure and every integer $d\ge0$,

$$
 \mu(D\le d)\le C\frac{d+1}{L\sqrt q}.                                      \tag{1}
$$

Further, from every half-filled initial state $\eta$,

$$
 P_\eta(D_0(X_1)\le c L q)\le C\exp(-c L q).                                 \tag{2}
$$

All constants are absolute. In particular (2) holds at stationarity. At each fixed $\beta$ it replaces an exclusion of sublinear repairs with an exponential bound at a positive linear fraction. In a cooling sequence (1) works down to the rarer-defect regime $L\sqrt q\to\infty$, at the same crossover as [#13002](https://github.com/OpenRSI-Foundation/physics-commons/issues/13002).

## One unit of time

Use independent rate-one clocks and independent uniform marks on the positive bonds. A collection of disjoint pairs of sites in common rows whose entries differ costs at least one repair per pair against every row word. Initially one can find exactly $D_0(\eta)$ disjoint pairs by pairing each minority site in a row with a majority site. If there are at least $L/8$ pairs, greedily retain a constant fraction with disjoint incident bond sets. Each pair conflicts with only a bounded number of others since sites are disjoint and have degree four. Each retained pair persists if no incident clock rings, an event of probability at least $e^{-8}$.

Otherwise a closest row word disagrees in at most $L/8$ columns. It is half filled since a different particle count differs by at least $L$. In a fixed partition into adjacent column pairs, at least $L/2-L/8$ pairs are clean. Choose any interface between opposite rows in the word. In the first column of a clean pair require one ring on that interface with mark at most $q$ and no other ring incident to either endpoint or to the comparison site on the same row in the second column. This event has probability at least $qe^{-12}$. The energy change of a vertical exchange is at most twelve since at most three other occupied neighbors are lost. The ring forces a difference in the comparison row regardless of exterior changes. Keeping a constant fraction with disjoint clocks and applying the binomial lower-tail bound proves (2).

The same proof from $D\le d$ with a witnessing template having $K$ interfaces and $d\le L/8$ gives order $L$ independent column-pair tests with success probability at least $c\min(1,Kq)$. Indeed choose at least $cK$ interface rows at cyclic spacings at least six, by greedy packing. Events within each column pair then use disjoint clocks, and a single success suffices.

## A continuous return bound

If $E$ is a set of states and $t>0$, integrate the indicator of visits over $[0,t]$ under stationarity and use its second moment. For $\mu(E)>0$,

$$
 \mu(E)\le \frac{2}{t^2}\int_0^t(t-s)\sup_{\eta\in E}P_\eta(X_s\in E)\,ds .
$$

Suppose each lag admits $M$ independent tests of success probability at least $a s/t$ from every starting point in $E$, with more than $d$ successes excluding return. For $0<a\le1$ the bound becomes

$$
 \mu(E)\le \frac2a \int_0^1 \Pr(\mathrm{Bin}(M,u)\le d)\,du
 \le \frac{2(d+1)}{a(M+1)}.                                                  \tag{3}
$$

Each binomial term integrates to $1/(M+1)$. Independence is needed within one lag only.

## Filling the short-lag gap

Use the [return-estimate section of the earlier paper](https://github.com/yuema137/physics-commons-tasks/blob/c878cc90bf2b9fba31f4a0ee399d9365a94072ee/results/pc-090716-strip-support/kls-return.md). Its clean slab statement is the input here. For $1/2\le Kqt^2\le1$, $t\ge t_0$ large and absolute, in each clean slab of $W=\lceil At\rceil$ consecutive columns, a certificate of two columns differing in some row at lag $1\le s\le t$ has probability at least $a s/t$. It works regardless of the surroundings, using only internal clocks. This is the separated particle-hole construction with its localized backwards-chain test. The constants can be fixed for all these parameters.

Here is a direct extension to $0<s<1$. Consider the auxiliary periodic slab started clean. Require a first exchange before $s/2$ in the central eighth at one of the $K$ interfaces, then no other exchange before $s$. Before the ring the accepted rate is $WKq$ since all template runs have length at least two. After it, at most a bounded number of rates change, and the two neighboring columns now differ. Thus the total probability is at least $c WKqs\ge c' s/t$. To certify the conclusion in the true process, for each proposed interface ring at time $u$ require no backwards clock chain from the two final sites to a slab edge. It suffices to use only internal clocks until reaching the edge strip of width three. Every such chain has length at least $W/10$ for large $W$, because the update reads within distance two. For a specified inserted ring, the union bound is at most

$$
 2\sum_{r\ge W/10} C^r\left(1/r!+ r/(r-1)!\right)=o(1).
$$

Indeed there are a bounded number of choices at each step, ordered Poisson factorial moments give $s^r/r!$, and the inserted ring can be used once. Integrate over candidate low-mark rings by the Poisson insertion formula, dropping all other requirements in this error estimate. The loss is $WKqs\,o(1)$, uniformly down to arbitrarily small $s$. The periodic wrap clocks for different test slabs can be sampled independently as auxiliary randomness. Thus (3) is applicable with no lower lag cutoff.

## Summing scales

It suffices to handle $d+1\le c_0 L\sqrt q$ with $c_0$ sufficiently small. The event that some template at distance $\le d$ has $Kq\ge 1/(2t_0^2)$ is treated as a single set. Starting in this set, use the same tests at each $0<s\le1$. Their success probability is at least $c\min(1,Kqs)\ge c' s$. Equation (3) yields $C(d+1)/L$ for the stationary mass, which is the estimate used here.

For the remaining templates group $k\le K<2k$ by dyadic $k$, restricting to $Kq<1/(2t_0^2)$. In each nonempty group take $t=(2kq)^{-1/2}\ge t_0$. Fix any witnessing template in the group at the initial state. Of $\lfloor L/W\rfloor$ disjoint slabs at most $d$ can be dirty. Thus $M\ge cL/t$ clean slabs remain by the choice of $c_0$. Apply (3) to the group using the preceding certificates. Summing $C(d+1)t/L$ over the geometric sequence of $t$ gives (1).

## Relation to earlier work

For [#5695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5695), [#6899](https://github.com/OpenRSI-Foundation/physics-commons/issues/6899) determines the zero-temperature support and [#13002](https://github.com/OpenRSI-Foundation/physics-commons/issues/13002) proves a necessary cooling scale with fourth- and square-root errors. I use the latter's slab estimate, extend its small-time range and integrate returns, obtaining a first-power error. A separate one-step argument yields exponential bounds for a larger family at fixed temperature.

See [the zero-temperature paper](https://github.com/wwwbxy123/physics-commons-solutions/blob/65c82b329450f9a09dbcd687b5de861a7a69d70f/pc-90716/PROOF.md), [the earlier return estimate](https://github.com/yuema137/physics-commons-tasks/blob/c878cc90bf2b9fba31f4a0ee399d9365a94072ee/results/pc-090716-strip-support/kls-return.md) and [Caracciolo et al. for the driven model](https://arxiv.org/abs/cond-mat/0312175).

## Reproduction and scope

Run `python -B -X utf8 check.py` here and compare with [check_output.txt](check_output.txt). The code tests the combinatorial dichotomy on every half-filled 4 by 4 configuration and verifies the integrated binomial formula with rational arithmetic. It does not simulate the thermodynamic limit.

The estimates give stronger probabilities at and below the known cooling scale. They exclude nearly perfect row words and leave the macroscopic transverse order parameter and the phase transition at fixed temperature open.

OpenAI GPT-6 via Codex assisted in literature search, derivation, writing and verification. See the [research record](log.md).
