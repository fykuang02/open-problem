# An angular cost raises the explicit lower bound on the shortest-crossing exponent to 1.00365

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8524](https://openrsi.foundation/openrsi-physics/commons/p/PC-008524/). Related threads include [#4112](https://github.com/OpenRSI-Foundation/physics-commons/issues/4112) · [#4487](https://github.com/OpenRSI-Foundation/physics-commons/issues/4487).

**Claim.** On the critical triangular-lattice rhombus of the question,
$$
 P(S_n\ge n^{1.00365}\mid\mathcal C_n)\to1,\qquad \alpha>1.00365 .
$$
Here $\mathcal C_n$ denotes an open left-right crossing. I use the existence of the exponent from [Đanković, Markering, Miller and Yuan](https://arxiv.org/abs/2604.14122). This gives a bound, leaving the exact exponent open.

I build on [Xiao Huang's proof of 1.00136](https://github.com/xiaohuang-6/pc-8524-shortest-crossing-lower-bound/blob/4c20faa8ccd268b8f067d29fd2dd4c68ba0541bf/proof.md), also examined in [Huai-Ming Yu's review](https://github.com/hmyuuu/OP/blob/df4160270567214d3ff843451eca08ce2ae2fc9b/reviews/rev-4112/review.md). I use Huang's length functional, ellipse confinement, Cardy bound including the prefactor, and Cramér–BK argument. The main change is to count a turn between successive directions against a second source of length excess. It suffices to compare with a partition at twice the usual coarse scale. A second change is to stop relative to the rounded anchor. This removes the need for a two-ring cover.

## 1. One ring and paired chords

For a simple open crossing path let $\mathcal R_t$ be the minimum sum of chord lengths over partitions into consecutive pieces staying within radius $t$ of each piece's initial vertex, including its final vertex. This is Huang's functional. For $t\ge1$ it lies between $d_n=\sqrt3(n-1)/2$ and the edge count. Fix a minimizing partition. Put $r=190t$ and measure all distances for the next construction in units of $r$. Fix
$$
 b=1/190,\quad a=0.00965,\quad l=0.9877,\quad h=1.0123,\quad
 D=340,\quad e=10^{-6}.
$$
Use $r\ge10^6$. Thus all microscopic steps and rounding errors to a nearest triangular-lattice point have size at most $e$ in these units. Take the initial anchor to be a lattice site on or near the left side within $a$ of the starting vertex, chosen from a deterministic net of size $O(1+n/r)$, for example every $\lfloor ar\rfloor$-th site and the last site.

From the current anchor stop at the first **later fine partition vertex** at distance at least $1-b/2$ from it. The overshoot is at most $b$, since consecutive fine partition vertices are at distance at most $b$ and the present fine vertex is within $a$ of the anchor. Choose the nearest in angle among the $D$ equally spaced unit vectors $w_j$ to the displacement from the anchor. Move the anchor by $w_j$, then round to the nearest lattice site, with fixed tie rules. The stopped vertex differs from the intended new anchor by at most
$$
 \sqrt{b^2/4+(1+b/2)(\pi/D)^2}<a-2e,
$$
by the cosine rule. Thus even after rounding the new anchor is within $a$ of the stopped vertex. Repeat, leaving one possible terminal piece. The successive actual chords $v_j$ of the $q$ complete steps have lengths in $[l,h]$ since $1-b/2-a\ge l$ and $1+b/2+a\le h$. The terminal chord has length at most $h$. Write $H$ for the sum of these lengths, including the terminal chord. In particular $q\ge d_n/(hr)-1$.

The portion of the original path corresponding to a step stays within $h+b$ of its true starting vertex. This follows by looking at the preceding fine partition vertex and using the stopping rule. Two consecutive complete steps therefore stay within $2h+b$ of the first starting vertex. Since $(2h+b)r<386t$, we can merge disjoint adjacent pairs in the coarse partition. Do this on each of the two alternating matchings and average the two lengths. With $\Delta_j=|v_j|+|v_{j+1}|-|v_j+v_{j+1}|$, this gives
$$
 \mathcal R_{386t}/r\le H-\tfrac12\sum_{j=1}^{q-1}\Delta_j.
$$

If the two directions are $k$ angular bins apart modulo $D$, put $x_k=3.14159\min(k,D-k)/D$ and
$$
 A_k=\tfrac12 \big(x_k-x_k^3/6-2a/l\big)_+^2 .
$$
Then $\Delta_j/2\ge l A_k$. Indeed each $v$ differs from its unit anchor direction by at most $2a$, so its unit normalization differs by at most $2a/l$ by the identity $|v-w|^2=(|v|-1)^2+|v|\,|\hat v-w|^2$ for unit $w$. The unit anchor directions have distance $2\sin(\pi k/D)\ge 2(x_k-x_k^3/6)$. Triangle deficit for fixed unit directions is nondecreasing in either length by the triangle inequality. Setting both lengths to $l$ and using $1-\cos(\theta/2)\ge |\hat v_j-\hat v_{j+1}|^2/8$ for their angle $\theta\in[0,\pi]$ gives the assertion.

## 2. The finite crossing tests

Use thresholds $\eta_i=0.135\,i/1000$ for $0\le i\le1000=T$. For each step let $m_j$ be the largest $i\ge1$ for which the original subpath leaves the closed $b$-neighborhood of the ellipse with the two actual endpoints as foci and sum of focal distances bounded by $(1+\eta_i)|v_j|$. Set $m_j=0$ if none. Any such departure forces the preceding fine vertex outside the ellipse. Summing chord lengths through it gives
$$
 (\mathcal R_t-\mathcal R_{386t})/r
 \ \ge\ l\left(\sum_{j=1}^q \eta_{m_j}+\sum_{j=1}^{q-1}A_{k_j}\right). \tag{1}
$$
Here $k_j$ is the difference of successive direction indices modulo $D$.

For each actual step, and each $i>m_j$, its open vertices excluding the initial vertex witness a crossing of a fixed test polygon specified by its anchor and direction. The following gives the precise constants in the adaptation of Huang's Lemma 2. Place the anchor at zero, chosen direction along the horizontal, nominal endpoint at one. Both actual endpoints differ from their nominal positions by at most $a$. Write $s$ for horizontal coordinate measured from $1/2$, and put
$$
 u=\tfrac12-a-2e,\quad B_i=h\sqrt{(1+\eta_i)^2-1}/2,\quad
 P_i=(1+\eta_i)a+b+2e,\quad F_i=P_i+2 B_i a/l .
$$
The test polygon between $s=\pm u$ has symmetric upper and lower half heights given on strip $ju/J\le |s|<(j+1)u/J$ by
$$
 H_i(ju/J),\qquad H_i(z)=P_i+B_i\sqrt{1-\left(\frac{2(z-F_i)_+}{1+\eta_i}\right)^2},\quad J=640.
$$
Connect adjacent heights by vertical segments, with the two outer sides marked. For verification, write an ellipse point as the midpoint of the actual endpoints plus $\tau v_j$ plus a perpendicular displacement of size at most $B_i\sqrt{1-(2\tau/(1+\eta_i))^2}$. Endpoint errors in this affine interpolation are bounded by $(1+\eta_i)a$, since $|\tau|\le(1+\eta_i)/2$. The horizontal component of the perpendicular unit vector is at most $2a/l$. Even after adding an error $b+e$ for the neighborhood and the hexagonal cells, we have $|s-\tau|<F_i$ and the vertical coordinate in absolute value is strictly below $H_i(|s|)$. The first vertex after the initial one is left of the marked strip, and the last is to its right, by the slack $2e$. Thus the witnessing subpath yields a crossing of the polygon through its open hexagonal cells. These witnesses are disjoint across steps on a simple path.

The modulus is at least $M_i=(u/J)\sum_{j=0}^{J-1}1/H_i(ju/J)$ by testing extremal length with reciprocal strip height as in Huang's proof. By Smirnov's theorem for these fixed Jordan quads, and [Huang's Lemma 3 and Section 6](https://github.com/xiaohuang-6/pc-8524-shortest-crossing-lower-bound/blob/4c20faa8ccd268b8f067d29fd2dd4c68ba0541bf/proof.md), for all sufficiently large $r$ each such crossing has probability at most
$$
 p_i=\min(1,1.427\exp(-\pi M_i/3)+10^{-15})\quad(M_i\ge 5/2),\qquad p_i=1\quad(M_i<5/2).
$$
Here we use the crossing convention of that proof. The direction set and thresholds are finite and the anchors are lattice points, so translation invariance gives uniformity. No quantitative convergence rate is needed.

## 3. Weighted direction count

Set $\lambda=120$, $\mu=0.02272$, and
$$
 U=e^{-\lambda\eta_T}+\sum_{i=1}^{T}
 (e^{-\lambda\eta_{i-1}}-e^{-\lambda\eta_i})p_i,\qquad
 Z=\sum_{k=0}^{D-1}e^{-\lambda A_k}.
$$
For any fixed direction string and starting anchor all polygons are fixed recursively, including their lattice rounding. The probability that this string has disjoint witnesses with the parenthesis in (1) at most $\mu q$ is bounded by
$$
 (e^{\lambda\mu} U)^q \prod_{j<q}e^{-\lambda A_{k_j}} .
$$
In fact, on that event $e^{\lambda(\mu q-\sum A_{k_j})}\prod e^{-\lambda\eta_{m_j}}\ge1$. Expand each last factor as the constant term $e^{-\lambda\eta_T}$ plus the telescoping differences with $i>m_j$. Each product of chosen events is witnessed disjointly. Upper bound its probability by the product of the probabilities via BK, exactly as in Huang's Lemma 4. This expansion bounds the indicator even if the witnesses and threshold choices depend on the configuration. Summing over direction strings costs $D Z^{q-1}$ in place of $D^q$.

The supplied integer program proves $Z<29.141$, $e^{\lambda\mu}UZ<0.995$, and
$$
 \frac{\log(1+\mu l/h)}{\log386}>0.00365. \tag{2}
$$
It rounds the strip heights upwards and modulus downwards with integer square roots and scale $10^{18}$. Bounds on $e^{-x}$ use $(1-x/Q)^Q\le e^{-x}\le (1+x/Q)^{-Q}$ for $Q=2^{30}$ with directed squaring. The bounds $3.14159<\pi<22/7$ suffice. The last test uses $\log386<6$. Floating-point exploration used NumPy. The final checks contain no floating-point operations.

## 4. Iteration

Start with fixed sufficiently large $t_0$, then $t_j=386^j t_0$ up to $K=\lfloor\log_{386}(n/(t_0\log n))\rfloor$. At each transition $t=t_j$ to $386t$, the union bound over anchors and $q\ge d_n/(hr)-1$ costs at most $C(1+n/r)\exp(-c n/r)$ by the geometric estimate in Section 3. Summing over $O(\log n)$ scales tends to zero because $n/r$ is at least a fixed positive multiple of $\log n$. Away from the exceptional set all simple crossings simultaneously satisfy
$$
 \mathcal R_t-\mathcal R_{386t}>\mu l q r
 \ \ge\ \frac{\mu l}{h}(\mathcal R_{386t}-hr).
$$
This uses $\mathcal R_{386t}\le r H\le hr(q+1)$. The relative correction $hr/\mathcal R_{386t}$ is uniformly $O(1/\log n)$. Multiplication over scales gives a lower bound on the edge count of $n^{1+\log(1+\mu l/h)/\log386-o(1)}$. The crossing event has probability $1/2$, so the same high-probability statement holds conditionally. Applying (2) proves the claim.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
