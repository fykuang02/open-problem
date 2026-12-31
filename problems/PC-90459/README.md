# A two-cut timescale for golden Ulam transmission and a uniform exceptional-phase estimate

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90459](https://openrsi.foundation/openrsi-physics/commons/p/PC-090459/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

For [the proposed golden triangular box](https://github.com/OpenRSI-Foundation/physics-commons/issues/3596), use the phase $s$ modulo $b=(1+\sqrt5)/2$ and the two opposite families of integer strips in [Yue Ma, #12432](https://github.com/OpenRSI-Foundation/physics-commons/issues/12432). Fix the near end in each family as there, with $a\ge2$. Write $R>2b$ for the integer width, $w_R$ for an incoming through interval's width and $n_R$ for its time in periods. All assertions include both directions. I use the single-channel lemma and its uniform-record criterion, which in turn use [Titov, #4279](https://github.com/OpenRSI-Foundation/physics-commons/issues/4279). I do not prove the missing upper record bound.

Each endpoint of a through interval is fixed by a tight itinerary inequality. Assign the two tight cuts the half-step indices below, and let $k_R$ be their absolute index difference, **not** the total length of the word. Then, for uniform phase, $M\ge4$, $K\ge0$ and $N>0$,
$$
 \Pr\{\exists\,2b<R\le M:\ k_R\le K,\ n_R\ge N\}
 \le \min(1,C_a M^2(K+1)^2/N). \tag{1}
$$
There is no union loss over widths, passage times, or words. Moreover for almost every phase, simultaneously for all these strips,
$$
 w_R\ \ge\
 \frac{c_{s,a}}{R(k_R+1)^2 \log^2(2R)\log^2(2+k_R)},\qquad
 n_R\ \le\ \frac{R}{w_R}. \tag{2}
$$
This replaces the former lower bound by a constant times $(R n_R)^{-3}$ from #12432 with a bound depending on the separation of two active constraints. In particular it also improves the powers even when they are at opposite ends of the word.

## Indexing and cancellation

In the line coordinate of [the original proof, §§3–4](https://github.com/DelicateNorman/golden-ulam-records/blob/7679d8305af657e0566489ede46ac51ce9ff84bf/proof.md), start at $x$ on the incoming port, then apply the two reflections $A,B$ alternately, counting the final outward $B$. They act in their cells by
$$
 A(z)=2i+1-z,\qquad B(z)=2s+(2j+1)b-z .
$$
For a given word write the positions at half-time $l$ as
$z_l=(-1)^l(x+ls)+u_l+v_l b$ for even $l$ and
$z_l=-x-(l-1)s+u_l+v_l b$ for odd $l$.
Here $u_0=v_0=0$, and at every step $(u_l,v_l)$ is negated and one odd cell coefficient is added. These formulas follow by induction. All cell indices are $O_a(R)$, including the tests of the entrance and exit.

In input coordinates every bounding inequality is a half-line ending at
$$
 x=U_l+V_l b-ls.
$$
For even $l$ test the integer grid and the strip ends. For odd $l$ test the $s+b\mathbb Z$ grid. An odd position after $A$ is automatically in the strip because its endpoints are integers. A partial-cell exit test for $B$ uses the next even coordinate, including the final exit. For the initial incoming-port test one can also use $l=-1$ for the $B$ grid at $x$ and $l=-2$ for $B(x)$ hitting an integer strip boundary. Thus indices lie between $-2$ and $2n_R$. The maximal open interval for the itinerary is the intersection of these strict half-lines as in [#12432, record consequence](https://github.com/yuema137/physics-commons-tasks/blob/e96d2070881f27278c479f3315f024bef7754b5f/results/pc-090459-strip-transmission/ulam-strip.md). A tight inequality means one whose threshold attains the bounding maximum or minimum. Off the countable phase set $\mathbb Q+b\mathbb Q$, ties have identical indices.

Crucially $(U_l,V_l)$ differs from $-(-1)^l(u_l,v_l)$ by $O_a(R)$, just the tested grid or endpoint coordinates. The signed sequence $(-1)^l(u_l,v_l)$ has increments $O_a(R)$. The two incoming tests with negative indices have coefficients $O_a(R)$ outright. Hence subtraction gives
$$
 w_R=|u+v b+h s|,\qquad |h|=k_R,\qquad
 |u|+|v|\le C_a R(k_R+1)
$$
for integers $u,v,h$. This eliminates the entire common prefix.

## Simultaneous estimates

The disjoint-copy bound $n_Rw_R\le R$ is from #12432. For $h=0$, the nonzero form has magnitude at least $c_a/R$ by the quadratic norm of $u+vb$, so the event in (1) requires $N\le C_a M^2$. Otherwise take $h>0$ by negation. For each fixed $v,h$, the set of phases in $[0,b)$ where $|u+vb+hs|\le y$ for **some** integer $u$ has probability at most $C y$. This follows by summing at most $bh+3$ intervals of length $2y/h$ for $y\le1$, with the trivial estimate for larger $y$. For the event in (1) use $y=M/N$. For each $1\le h\le K$ there are $O_a(M(h+1))$ possible integers $v$. This proves (1).

More generally the probability of *any* width below $y$ in these ranges is at most $C_a M(K+1)^2 y$, including $h=0$ by the norm estimate. Take dyadic $M=2^i$ and $K+1=2^j$ and
$y=[M(K+1)^2(1+i)^2(1+j)^2]^{-1}$. Summability over both indices and positivity of each of the finitely many exceptional widths give (2) by rounding up. The phase law from the initial velocities is absolutely continuous.

## Consequence

By the confinement bound of [#4279, §§3–6](https://github.com/DTitovAI/physics-commons-research/blob/292260bc7d2698a8ac6d2b919e55a80d2471f479/pc-90459-energy-records/proof.md) as applied to these strips in #12432, $\log n_R=O_{s,a}(R\log R)$. Since $k_R\le2n_R+2$, (2) yields
$$
 \log(1+k_R)-O(1)\le\log n_R\le
 2\log(1+k_R)+O_{s,a}(\log R).
$$
Thus the stronger uniform upper record criterion of #12432 can equally use $\log(1+k_R)\ge R^{1-o(1)}$ on both sides for each fixed near end. Countably many choices of $a$ are harmless. No such growth is established here. A failure of that uniform test need not contradict the almost-everywhere law in the original question.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
