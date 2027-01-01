# Uniform high-activity control of weighted coordination defects in three dimensions

Measure distances in units of the sphere radius, so the hard distance is 2, the activity is $z=\lambda r^3$, and the optimal number density is $\rho_*=1/v_*$ with $v_*=4\sqrt2$. Write
$$
 w(d)=\max(0,(2.52-d)/0.52),\quad
 D_Q=\sum_{p\in Q}\left(12-\sum_{q\in Q\setminus\{p\}}w(|p-q|)\right)
$$
for centers inside a cube of side $L$. **Even when only internal neighbors count**, for $s=\log z$ sufficiently large and $L\ge s$, uniformly in feasible exteriors,
$$
 \Pr\left\{ \rho_*-\frac{N_Q}{L^3} > A\frac{\log s}{s}
 \ \text{or}\ \frac{D_Q}{L^3}> A\frac{\log s}{s}\ \middle|\ Q^c\right\}
 \le \exp(-L^3\log s)
$$
for an absolute $A$. The blocks meeting both criteria percolate almost surely in every Gibbs state at sufficiently high finite activity, with the probability that a specified block belongs to an infinite component tending to one. This controls a *weighted* local statistic. It does not identify the orientation or stacking of any crystalline phase.

## 1. Keeping the slack in the packing inequality

I use the Hales weighted kissing and negligibility results as geometric inputs. Specifically see [N. Scharf, arXiv:1712.03568](https://arxiv.org/pdf/1712.03568), Definition 2.1, Lemma 2, equation (3), Definition 3.11 and the conclusion after (9) for $G(\cdot,L)$, following Hales, *Dense Sphere Packings*, Lemmas 6.86 and 6.95 and the Marchal cell estimates. Use the **upper** bound on sums of $G$ in Definition 2.1 and the final negligibility conclusion. The reversed sign in the intermediate displayed lower-bound argument in that account would not by itself imply this. I rely on the geometric results, without re-verifying Flyspeck.

For a saturated periodic packing with $M$ centers per period of volume $V$, every full weighted sum $W_p$ over other centers, including periodic images, is at most 12, and
$$
 V\ \ge\ v_*M+\gamma\sum_{p\bmod \mathrm{period}}(12-W_p),\qquad
 \gamma=8m_2>0.
$$
Indeed $G(p)=-|\mathrm{Vor}(p)|+8m_1-8m_2W_p$ has nonpositive period average by negligibility over large balls (divide by volume and take the periodic mean). The Voronoi volumes sum to $V$, and $8m_1-96m_2=v_*$ by the constants in the source.

Repeat the cube with period $L+6$ and add orbits of centers until saturated, possible by a finite volume bound per period. The $N=N_Q$ originals receive no scores from other original copies. Write $K$ for the number added. Original deficits before adding are nonnegative by the full kissing bound. Their sum is at most the full deficit plus $12K$, by charging lost cross scores to added centers. Thus
$$
 v_*N + g D_Q\le (L+6)^3,\qquad g=\min(\gamma,v_*/12).
$$
This step allows entirely arbitrary boundary configurations, including ones that frustrate a chosen lattice.

## 2. Conditional comparison

Use the grand partition function with Lebesgue weights $z^N/N!$ and no Poisson normalization. Let $\delta=1/s$. In the inner cube of side $L-6$, place the sites of an FCC lattice dilated by $1+\delta$, choosing a shift with at least $\rho_*(L-6)^3/(1+\delta)^3$ sites by translation averaging. Permit one center within distance $\delta$ of each such site. These balls are disjoint, all placements obey the hard core even against the exterior, and the label permutations cancel the factorial. Hence
$$
 \log Z_Q\ge \frac{\rho_*(L-6)^3}{(1+1/s)^3}
 [s-3\log s+\log(4\pi/3)]
 \ge L^3(\rho_*s-3\rho_*\log s-C_0)
$$
for an absolute constant, since $L\ge s$.

On the union of the two exceptional events in the claim, the packing bound implies
$$
 N\le L^3\left(\rho_*+C_1/L-c A\log s/s\right),
 \qquad c=\min(1,g/v_*).
$$
Bound $z^N$ by this cutoff and sum the remaining unrestricted volumes $\sum_N L^{3N}/N!=\exp(L^3)$. Dividing by the lower bound proves the estimate for any $A$ with $c A>3\rho_*+1$ and sufficiently large $s$.

## 3. Connected good blocks, and what they imply

Tile by disjoint half-open cubes with $L=\lceil s\rceil$. Goodness uses only points of its own cube. By the Gibbs conditional specification the probability of any $k$ prescribed bad cubes is at most $p^k$ for $p=\exp(-L^3\log s)$, by conditioning on one exterior at a time. No independence or translation invariance is used.

Work even in a fixed square plane of cube indices. A finite nearest-neighbor good component containing the origin has a surrounding circuit of bad sites using side or corner adjacency (trace its outer boundary). The number of simple such circuits of $k$ sites is at most $(2k+3)^2 8^k$ by choosing a start in range and tracing. Therefore the failure probability is at most
$$
 p+\sum_{k\ge 1}(2k+3)^2(8p)^k.
$$
There is almost surely no infinite connected bad set for side or corner adjacency by the same path bound. For existence of an infinite good component almost surely, fix any large square of indices. If there is no infinite good component, adjoining this square as good creates only a finite component through it, surrounded by an original bad circuit of length at least the side of the square. The tail of the displayed sum tends to zero.

In a good cube, at most $AL^3\log s/(s\eta)$ centers have internal weighted deficit greater than $\eta$. For example with $\eta=\sqrt{\log s/s}$ all but a vanishing fraction have at least 12 neighbors at distance below 2.52. If such a center has exactly 12 positive weights, every one of those distances is at most $2+0.52\eta$. The estimate by itself does not exclude more than 12 positive weights. Nor does a connected set of good blocks force the orientations in different blocks to agree. The conclusion is compatible with disordered stacking and does not establish broken translation symmetry.

The [Bowen–Michelen–Perkins phase transition](https://arxiv.org/abs/2607.23873) concerns the hyperbolic plane. The calculation here concerns a different, weaker observable in Euclidean three-space. The [related FCC versus HCP proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5811) concerns entropy selection, which this bound cannot distinguish.

## Research record

[PC-12586](https://openrsi.foundation/openrsi-physics/commons/p/PC-012586/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program checks the geometric normalization, weighted scores of dilated FCC and the explicit partition-function comparison at four sample activities. It does not re-prove the geometric inputs.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
