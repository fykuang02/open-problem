# An exact rate curve and exponential variation of basin probabilities at equal jamming density

This partial result treats a controlled compression of identical hard disks in a slit. It illustrates a distinction relevant to the proposal in [Parisi and Zamponi](https://arxiv.org/abs/0802.2180). The effective weight in a density shell can be derived even when the probabilities of individual jammed states at that density differ exponentially. I calculate both quantities. The rate dependence here belongs to a driven preparation with transverse control and a final quench. The result does not predict the Lubachevsky–Stillinger (LS) curve.

## Geometry and protocol

Take $N\ge4$ unit disks between hard end pistons, with wall separation $1+h$, $0<h<\sqrt3/2$. Put $a=\sqrt{1-h^2}>1/2$. The wall-contact geometry uses the familiar channel defects of [Ashwin and Bowles](https://arxiv.org/abs/0903.1874) and [Godfrey and Moore](https://arxiv.org/abs/1312.6037). The latter study also treats LS compression in this geometry. Here the kinetics are specified differently to allow an exact calculation from moves to state probabilities.

Align the disk centers at axial spacing $1+b$, $b>0$. Choose each wall independently with equal probability, giving independent fair bond bits (the initial wall and bond bits bijectively encode the wall choices). A bit 1 means equal walls and a bit 0 means opposite walls. Set the two end bonds to zero by adjusting only the end disks. Use these stages.

1. Decrease all axial spacings to 1 at speed $\gamma>0$ per spacing. An interior bond still equal to 1 rings at rate $k>0$ independently. At its first ring reflect the whole suffix to its right across the channel midline. This turns that bit to zero, preserving every other bit. These are ideal jump moves with continuous feasible paths since the axial spacings are at least 1. In particular this is an externally actuated algorithm with nonlocal moves. The $n=N-3$ interior bits now have independent defect probability
$$
 p=\tfrac12 e^{-kb/\gamma},\qquad q=1-p .
$$
2. Sweep left to right. At two successive ones, flip the intervening disk to the other wall, hence $11\mapsto00$. Consume both bits and continue. Otherwise advance one position. All motions are still feasible. There are no adjacent ones left.
3. Contract each opposite-wall spacing to $a$, keeping equal-wall spacings at 1, and close the pistons onto the endpoints. Every non-neighbor distance exceeds one because $2a>1$. Remove the controls.

These states are collectively jammed against axial compression. Indeed, in a nearby configuration write $u_i\ge0$ for the departure of center $i$ from its original wall. Each opposite-wall bond needs axial spacing at least $a+(h/2a)(u_i+u_{i+1})$ for sufficiently small departures by Taylor expansion. An equal-wall bond saves at most $(u_i-u_{i+1})^2$. Every disk touches at least one opposite-wall neighbor, including the ends. Summation shows a strict increase in required length for any sufficiently small nonzero departure. At zero departure all spacings and both end gaps are tight. Thus the limiting configuration is isolated at fixed length, and there is no continuous further contraction. This is the geometric jamming criterion. The local free volume also vanishes with piston clearance $\delta\downarrow0$. In fact for fixed $N$ the transverse departures and longitudinal slack variables have size $O(\delta)$ by the same argument. Rescaling all $N$ departures and $N$ independent longitudinal slack coordinates by $\delta$ leaves a bounded region with positive limiting volume specified by the first-order inequalities. Its volume varies smoothly near zero after scaling, as one sees by integrating the longitudinal simplex first and solving the strictly increasing radial bound on the nonnegative transverse orthant. Thus the local configuration integral scales as a positive constant times $\delta^{2N}(1+O(\delta))$, with logarithmic derivative $2N/\delta+O(1)$.

## Density and large deviations from the moves

Let $M$ count surviving ones. Before each bit the scan is ready or holds one pending 1. A 0 following a pending 1 counts a surviving defect, and a second 1 cancels the pending one. The forced final 0 flushes this memory. For $y>0$,
$$
 E[y^M]=(1,0)
 \begin{pmatrix} q&p\\ p+qy&0\end{pmatrix}^{n}
 \binom{1}{y}.
$$
The Perron root $\lambda(y)=(q+\sqrt{q^2+4p(p+qy)})/2$ is simple and dominant, so $N^{-1}\log E[e^{tM}]\to\Lambda(t)=\log\lambda(e^t)$. Derivatives converge locally near real $t$ by the explicit separated eigenvalues and positive leading amplitude. In particular the limiting defect fraction and jamming area fraction in probability are
$$
 m_*=\Lambda'(0)=\frac{p(1-p)}{1+p},\qquad
 \phi_*=\frac{\pi}{4(1+h)[a+(1-a)m_*]} .
$$
Here the exact length is $1+(N-1)a+(1-a)M$. The variance of $M/N$ is $O(1/N)$. The rate curve has a strict minimum at $p=\sqrt2-1$ or $\gamma=kb/\log[1/(2(\sqrt2-1))]$. The fast limit has $m_*=1/6$, and slow driving takes $m_*$ to zero with no positive interval of constant density. Reducing the initial defects can also remove partners needed for cancellation in the sweep.

For $0<m<1/2$ the shrinking-shell rate (first $N\to\infty$, then shell width to zero) is
$$
 I(m)=\sup_{t\in\mathbb R}\{tm-\Lambda(t)\}.
$$
Indeed $\Lambda'$ runs from 0 to $1/2$. Exponential tilting by the corresponding $e^{tM}$ makes the shell typical by the variance estimate at the tilt. Undoing the tilt bounds the log probability per particle within $|t|$ times the shell half-width of $-I(m)$ in the limit. All nonadjacent interior defect patterns are reachable by starting with that pattern. Their count at fixed $M$ with a fixed global orientation is $\binom{n-M+1}M$. Hence with $H$ the binary entropy in nats the complexity and log shell-averaged probability per state are
$$
 \Sigma(m)=(1-m)H(m/(1-m)),\qquad
 s_{\rm av}(m)=-I(m)-\Sigma(m).
$$
An overall reflection factor has no exponential effect. These exponents yield the density-selection rule $\max(\Sigma+s_{\rm av})=0$.

## Individual weights probe additional coordinates

From a ready scan up to and including the next success, unsuccessful tokens are 0 or 11 and the successful token is 10. The generating series for the consumed length $g$ of this whole block is
$$
 \sum_{g\ge2} f_g z^g=\frac{pq z^2}{1-qz-p^2z^2}.
$$
Success resets the process. For an interior word ending in a success and its trailing zero, the output fixes every such block length by the defect positions. Its probability, ignoring the global orientation, is exactly $\prod_j f_{g_j}$. This covers the family with $n=6r$ built from $r$ pairs of lengths $(2,4)$ and $(3,3)$ in arbitrary order. Every member has $M=2r$, but exchanging a pair $(3,3)$ for $(2,4)$ multiplies its probability by
$$
 \frac{f_2 f_4}{f_3^2}=1+\frac{p^2}{q^2}.
$$
Taking two distinct limiting proportions strictly between zero and one gives two exponentially numerous families with exponential separation at exactly the same density. Thus a common exponent for **every** state at that density fails in this model, even though the shell average suffices for the typical density. This does not preclude concentration on a typical subset. Quantitative relevance to homogeneous bulk compression remains open.

## Research record

[PC-11091](https://openrsi.foundation/openrsi-physics/commons/p/PC-011091/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Enumerated all 4096 interior inputs at three defect probabilities, tested the generating matrix against exact output weights at three arguments, counted reachable states, and checked a same-density probability ratio.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
