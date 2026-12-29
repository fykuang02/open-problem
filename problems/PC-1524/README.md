# PC-1524 · A random-start obstruction with vanishing bond dilution

Feng-Yuan Kuang (Huazhong University of Science and Technology) · AI-assisted research with OpenAI Codex

**Extension in two dimensions.** The undiluted implication in [PC-1524](https://openrsi.foundation/openrsi-physics/commons/p/PC-001524/) has an [accepted proof #2598](https://github.com/OpenRSI-Foundation/physics-commons/issues/2598) and a [quantitative refinement #2613](https://github.com/OpenRSI-Foundation/physics-commons/issues/2613). The [later claim #13759](https://github.com/OpenRSI-Foundation/physics-commons/issues/13759) concerns an undiluted shielding construction at very low temperatures. This note considers genuine dilution, as suggested by the card, even when the vacancy density goes to zero. It makes no claim about the missing intermediate regime at **zero** dilution.

## Claim

On the square torus of $N=L^2$ sites, activate each nearest-neighbor bond independently with probability $p_N\in[p_*,1)$ for fixed $p_*>0$. Active bonds have independent fair signs and magnitude one. The external field is zero. Start two independent uniform configurations and use the same random-site heat-bath updates, with meeting time $T$ counted in attempts. Set
$$
 b_N=\log\frac1{1-p_N},\qquad
 H_N=\min\{\sqrt{\log N},\log N/(1+b_N)\}.
$$
If $H_N\to\infty$, for **every** $\beta>\beta_c^{\rm pure}=\frac12\log(1+\sqrt2)$ there is $c>0$ such that eventually
$$
 \Pr\{T\le N\exp(c H_N)\}\ \le\ \exp(-N^{1/2}). \tag{1}
$$
This holds annealed and almost surely conditional on the disorder, without an independence assumption across sizes. In particular, vacancies as rare as $\exp(-K\sqrt{\log N})$ still allow the $\exp(c\sqrt{\log N})$ obstruction in sweeps. Even $\log(1/(1-p_N))=o(\log N/\log\log N)$ suffices to beat every fixed power of $\log N$ in sweeps.

For fixed subcritical dilution, uniqueness and exponential squared-correlation decay can therefore coexist with this slow coupling. In the gauge-ferromagnetic variant described below the order of $\log(T/N)$ is sharp up to constants in probability.

## A gap witness paid for by the starting distribution

The equilibrium input is the [free-square Ising spectral-gap estimate of Cesi, Guadagni, Martinelli and Schonmann](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=95-471), also reviewed by [Lubetzky and Sly, §1.1](https://arxiv.org/pdf/1001.1613#page=5). In continuous time with rate-one site clocks the gap $\lambda_\ell$ of the zero-field free ferromagnetic square of side $\ell$ satisfies $\lambda_\ell\le \exp(-a\ell)$ for all large $\ell$ at fixed $\beta>\beta_c^{\rm pure}$, for some $a>0$. Bounded local rate comparisons at fixed temperature leave this statement unchanged. Rare slow regions in disordered dynamics have a long history, including [work on Griffiths relaxation](https://www.math.ucla.edu/~lchayes/lchayes_website_folder/old_publications_folder/jsp_accmm_98.pdf). The quantity here is the lower tail of fair-start meeting in a finite volume.

Suppose such a square occurs as a disconnected component, possibly after a vertex gauge transformation. Its single-copy dynamics is conjugate to that on the positive square. Choose a gap eigenfunction of oscillation one, and an ordered pair of configurations maximizing and minimizing it. When started at those configurations the expectations differ by $e^{-\lambda_\ell t}$. Any coupling must disagree at time $t$ with at least that probability by the oscillation bound. Two independent uniform starts pay $2^{-2\ell^2}$ for this particular ordered pair. Thus, conditional on the disorder, each such square has probability at least
$$
 2^{-2\ell^2}e^{-\lambda_\ell t}
$$
to retain a disagreement. No comparison between the fair start and the probability of a typical equilibrium phase is necessary.

## Counting isolated components

Pack at least $c_0N/\ell^2$ trial squares with a vacant spacing of at least two lattice sites between them, so the sets of tested bonds are disjoint. All internal bonds must be present and all $4\ell$ outgoing bonds absent. Of the $2^{2\ell(\ell-1)}$ internal sign assignments exactly $2^{\ell^2-1}$ are of the form $J_{uv}=\epsilon_u\epsilon_v$. Indeed the gauge is determined from a root on a spanning tree up to global sign. Each square therefore succeeds independently with probability
$$
 q_\ell=p_N^{2\ell(\ell-1)} (1-p_N)^{4\ell}\,2^{-(\ell-1)^2}.
$$
Let $M$ be the number tested and $Z$ the number successful. Choose $\ell=\lfloor h H_N\rfloor$ with $h>0$ so small that
$$
 (2\log(1/p_*)+3\log2)h^2+4h<1/4 .
$$
The volume and boundary terms separately satisfy $\ell^2\le h^2\log N$ and $\ell b_N\le h\log N$, so $M q_\ell 2^{-2\ell^2}\ge N^{2/3}$ eventually. The chance that $Z<M q_\ell/2$ is at most $\exp(-M q_\ell/8)$ by Chernoff. The exceptional probabilities are summable.

At time $t=2\exp(c H_N)$ with $0<c<ah$ the exponential gap factor is at least $1/2$ eventually. Conditional on a nonexceptional disorder, the successful squares evolve independently under rate-one clocks and shared marks within each pair. Thus the chance of meeting throughout the torus by $t$ is at most $\exp(-N^{2/3}/4)$. The number of clock rings has law $\mathrm{Poisson}(Nt)$ independently of the ordered update sequence. Since meeting persists, the discrete probability of meeting by $\lfloor Nt/2\rfloor$ is at most twice this last bound for large $N$. Adding the disorder exception, or using Borel–Cantelli, proves (1).

## A complementary upper estimate and its restriction

Fix $0<p_N=p<1/2$. We use the [subcritical percolation theorem](https://doi.org/10.1007/978-3-662-03981-6) that the bond cluster size on the square lattice has an exponential tail below the critical probability $1/2$. For $p<1/3$ this follows directly by domination after the root by a branching process with $\mathrm{Bin}(3,p)$ offspring, whose total progeny generating function is finite just above one by the implicit function theorem. Exploring up to $K\log N$ sites on a large torus gives the same tail as on the plane because this radius is below the injectivity radius. A union bound with sufficiently large $K$ gives largest component at most $K\log N$ eventually, almost surely. On the infinite lattice, all components are finite, fixing their independent Gibbs laws by the DLR equations. Zero field makes correlations zero across distinct components, hence their disorder-averaged squares are bounded by the connection probability.

Now retain the independent activation mask but prescribe signs to be gauge-ferromagnetic, for example by assigning independent fair vertex signs and multiplying at the two ends. This change keeps (1), since the sign test always succeeds. In this variant, for some $C$ and almost every sequence of masks,
$$
 \Pr\{T>N\exp(C\sqrt{\log N})\mid J\}\longrightarrow 0. \tag{2}
$$

Here are details. A connected component of size $s\le K\log N$ lifts into the plane. It has a vertex order with at most $C_1\sqrt s$ component edges crossing every prefix. For $s\ge16$, take $k=\lfloor\sqrt s/2\rfloor$. Remove one residue class of rows and one of columns modulo $k$, each chosen to hit at most $s/k$ vertices. Remaining cells have size at most $s/4$. Order cells recursively, then the removed vertices. At most $8s/k$ edges incident to removed vertices can contribute, plus the recursive width in a single cell. Summing the geometric series proves the claim.

To bound the inverse gap on this component, change spins in that order from $\sigma$ to $\tau$, skipping equal spins. At a directed transition out of $\xi$, write $\zeta$ for the complementary splice of the endpoints at the prefix just before the changing vertex. The directed edge specifies this prefix and $(\xi,\zeta)$ recovers $(\sigma,\tau)$. For Gibbs law $\pi$,
$$
 \pi(\sigma)\pi(\tau)\le \exp(4\beta C_1\sqrt{s})\,\pi(\xi)\pi(\zeta),
$$
by cancellation on internal edges. Path Cauchy–Schwarz in the two-copy variance formula, summation over $\zeta$, path length at most $s$ and a directed flip rate at least $(1+e^{8\beta})^{-1}$ bound the inverse gap by $s(1+e^{8\beta})\exp(4\beta C_1\sqrt{s})$. This part holds for arbitrary signs.

In the prescribed gauge, a reversed site uses $1-U$ instead of the shared $U$ and the update becomes monotone. The extremal chains sandwich all starts. At time $t$, their probability of a disagreement at any specified site is the difference of the one-site plus probabilities. The spectral estimate bounds this by $2\pi_{\min}^{-1/2}e^{-t\,\mathrm{gap}}$ by $L^2$ contraction. Here $\pi_{\min}\ge 2^{-s}e^{-4\beta s}$. With $t=\exp(C\sqrt{\log N})/2$ and $C$ large, summing over $N$ sites gives $o(1)$. The Poisson count exceeds $2Nt$ with vanishing probability, giving (2). For independent frustrated signs the last sandwich is unavailable, and (2) remains unproved here.

## Checks

Run **python -B -I -X utf8 check.py**. The [finite checks](check_output.txt) count gauges and verify the splice comparison and separator order. They do not test the asymptotic spectral input. [Work record](log.md)
