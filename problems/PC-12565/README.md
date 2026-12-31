# Window maxima and frequent large insertions along one subcritical activated random walk history

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12565](https://openrsi.foundation/openrsi-physics/commons/p/PC-012565/). Related threads include [#7500](https://github.com/OpenRSI-Foundation/physics-commons/issues/7500) · [#10463](https://github.com/OpenRSI-Foundation/physics-commons/issues/10463).

Let $N=L^d$, fix a closed nondegenerate interval $I\subset(0,\zeta_c)$ and $0<a<1$. Write $U_k$ for the jumps of addition $k+1$. Under the localization input below, for **every** $0<\eta<a$ there is $b>0$ such that with probability tending to one, simultaneously for all integer intervals $J\subset NI$ of length at least $N^a$,
$$
 \#\{k\in J:U_k\ge b(\log N)^{1+2/d}\}
 \ \ge\ \tfrac12 |J|N^{-\eta}.
$$
On the ring this gives uniformly over those intervals
$$
 b(\log N)^3\le\max_{k\in J}U_k\le B(\log N)^3
$$
with high probability. Since $\log |J|$ and $\log N$ are comparable, the same order holds using the window length. No independence over consecutive stabilizations is assumed.

## Inputs

I use [the occupied-box construction and (R2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12565/blob/1257f1a5752cf2120aa35db592331b8d2e999ece/tail-insertion.md) and [the localization and torus patch argument, (E3) and Section 3](https://github.com/JD-AI-Research-Labs/physics-commons-pc12565/blob/1257f1a5752cf2120aa35db592331b8d2e999ece/expansion.md) of #10463, following [the cumulative estimate](https://github.com/DTitovAI/physics-commons-research/blob/219e8789097c680c7486a68595d8ae4db3a7df1e/pc-12565-linear-budget/proof.md). The localization hypothesis comes from [ARW-Critical](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/07-subcritical-behavior/localization.tex) and is an input to the lower bound. The needed consequences, uniform in $k/N\in I$, are as follows.

* A fixed radius-$r$ cube in maximum norm is fully occupied in the stable configuration after $k$ additions with probability at least $\exp(-C_0 r^d)$ for large $r\le cL$.
* For $R\le L/16$ the departure count at each site agrees with its own killed radius-$R$ approximation except with probability at most $C\exp(-cR^\beta)$ per site for some $\beta>0$. This follows by comparing the patched radius-$\lfloor L/16\rfloor$ count with the smaller one using (E3) and the bounded density ratio on a fixed fraction of the torus. Only the unaugmented counts are needed.
* In dimension one $\Pr(U_k\ge u)\le C\exp(-cu^{1/3})$.

All fixed-time data can use the batch representation of chronological stabilization, on common instruction stacks. Balance determines final occupancy from the initial counts and the departure counts at the site and its neighbors because outgoing arrows form a prescribed prefix.

## Many occupied boxes throughout the run

Choose $r=\lfloor(\delta\log N)^{1/d}\rfloor$ with $C_0\delta<\eta/8$. Take $R=\lceil(\log N)^A\rceil$ with $A>\max(1/\beta,1)$ so the patch failure probability even after any polynomial union is negligible. Replace the true occupancy in a radius-$r$ cube by the local balance test using killed counts, declaring success when every computed mass equals one. It depends only on the inputs and stacks within $r+R+1$.

For each fixed $k$, first view the test under $k$ uniform starts. It has probability at least $\tfrac12 N^{-\eta/8}$ by the first two inputs. Under independent Poisson starts of mean $k/N$ its probability is at least $c N^{-\eta/8}$. Indeed for a window of volume $v=o(N)$ the conditional-to-unconditional density ratio is bounded above by
$$
 \frac{\max_l \Pr(\mathrm{Pois}((N-v)k/N)=l)}
 {\Pr(\mathrm{Pois}(k)=k)}\le C_I
$$
by Stirling. Stacks are unaffected. This use of Poissonization concerns the **local** test.

Pack at least $c_d N/(r+R+1)^d$ disjoint test windows. The tests under independent Poisson input and independent stacks are independent. Their mean count is at least $2N^{1-\eta/4}$ for large $N$. A Chernoff bound gives a lower-tail failure probability at most $\exp(-cN^{1-\eta/4})$. Conditioning back on the total $k$ costs at most $C\sqrt N$ for this global event. Restore the true counts by the patch bound. A union over $k$ now shows that with high probability at every bulk index there are at least $N^{1-\eta/4}$ distinct fully occupied cube centers. This step needs only the single-time representation, so it holds in the actual chronological coupling.

## Predictable lower bound

Expose the history through stabilization $k$, leaving future instructions and the new start unrevealed. On the good occupancy event just obtained, the probability of hitting such a center is at least $N^{-\eta/4}$. Move only the added particle while it stays in the occupied cube. It always has company, so this is a legal jump prefix. By fresh directions and the killed-walk cosine eigenfunction of #10463, the chance of at least $u$ jumps is at least
$$
 \cos(\pi/(2r+2))^{\lceil u\rceil}\ge \exp(-C\lceil u\rceil/r^2).
$$
For $u=b(\log N)^{1+2/d}$ choose $b$ sufficiently small after $\delta$ so the product of the two bounds exceeds $N^{-\eta}$ for all large $N$.

For a rigorous use without conditioning on future good events, set the indicator at $k$ equal to one on a bad pre-insertion configuration, and otherwise equal to the actual exceedance indicator. This adapted variable has conditional mean at least $q=N^{-\eta}$. For a deterministic interval of length $h$, iterating the conditional expectation of the exponential of minus the indicator bounds the lower-tail probability at $hq/2$ by $\exp(-(1/2-e^{-1})hq)$. Union over at most $N^2$ intervals, then remove the exceptional configurations. This proves the claim. On the ring the upper bound follows directly by a union over at most $N$ indices using (R2), independently of the localization input.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
