# Order at coupling 27/20 by recovering interactions across multiple walls

**PC-90018. Partial result.** Use free intervals and count each unordered pair once. Write $K=1/t$ and $B=2K$. At $K=27/20$ and on an open neighborhood of this coupling I obtain
$$
m(1/K)\ge 21/25,\qquad t_c>20/27,\qquad K_c<27/20 .
$$
The interval width requested on the card remains open.

## Inputs and increment

I use the Douglas and Mghirbi seed strategy as presented in Zhang and Cui, [#1386](https://github.com/OpenRSI-Foundation/physics-commons/issues/1386), and their multi-defect recursion. Below, ZC refers to their [fixed proof](https://github.com/DelicateNorman/pc-90018/blob/7a48845a5ec768507840b326a15387b807e22813/proof.md), specifically Sections 1–6. Their bound on the ordered side is $t_c>25/34$. The disorder estimates in [#524](https://github.com/OpenRSI-Foundation/physics-commons/issues/524) and [#1067](https://github.com/OpenRSI-Foundation/physics-commons/issues/1067) concern the opposite endpoint. I use no extrapolation of a susceptibility series such as [Picco and Rajabpour](https://arxiv.org/abs/2612.24341) or of finite-ring magnetization.

The change is a lower bound on the energy of edges skipped by a two-run transfer. It needs no extra run-length coordinate. A flip imposes a constraint on each earlier spin, even one whose sign the transfer has forgotten. Sharing that information between neighboring flips reduces the certified initial failure estimate from $44\,208\,713$ to $27\,691\,282$ in trillionths in a matched calculation below. This is a comparison of upper estimates at the new parameters. I also give new certified scales for propagating the improved seed.

## A two-run inequality

Let $U_f$ sum a kernel $f_r$ over unlike pairs in a word of length $N$. Take any decreasing nonnegative residual $\ell$ of range $d$, and let $P_i=\sum_{r=1}^i\ell_r$, $P_0=0$. Before appending spin $i$ use the lengths $a,b$ of the last and penultimate runs, capped at $d$, with $b=0$ if absent. Write $t'=\min(a+b,d)$. With either initial spin start at $(1,0)$.

* On continuing the current run, move to $(\min(d,a+1),b)$ and charge $P_{t'}-P_a$.
* On flipping, move to $(1,a)$ and charge
$$
P_a+\mathbf1_{\{i>d\}}\,(P_d-P_{t'})/2 .
$$

**Lemma.** The total charge is bounded above by $U_\ell$ for each word separately.

Indeed, without the additional half term these are exactly the unlike pairs between consecutive runs, each recorded at its later endpoint. For a charged flip and each $t'<r\le d$, set $j=i-r$. This spin exists because $i>d$. It precedes both tracked runs, which in this case are uncapped. If there were only one run, its length would already be at least $d$. The pair $(j,i)$ lies beyond consecutive runs. So does $(j,i-1)$, since there is an entire intervening run of length $b$. As $i-1$ and $i$ carry opposite signs, exactly one of these two pairs is unlike. Its weight is at least $\ell_r$. Assign half that required amount, $\ell_r/2$, to the unlike pair. A pair with later endpoint $k$ can be assigned at most twice, for flips at $k$ and $k+1$, each at most half its weight. This proves the claim. In particular, alternating strings of singletons cause no overcount.

Let $M$ be the transition matrix with weight $\exp(-B\,\mathrm{charge})$ in the first $d-1$ steps and $A$ the matrix thereafter, with outgoing transitions in rows. For $N\ge4d$, if $v\ge A^{3d}\mathbf1$ and $Av\le\lambda_+ v$, positivity gives
$$
\sum_{\sigma}e^{-B U_\ell(\sigma)}
\le 2\big(M^{d-1}A^{N-d}\mathbf1\big)_{1,0}
\le 2\lambda_+^{N-4d}(M^{d-1}v)_{1,0}.
$$

## Finite seed

Take $N=77400$, $d=84$, $g=91/100$, $\nu=(1-g)N/2=3483$ and $\varphi_r=\min(r^{-2},(d+1)^{-2})$, $\ell_r=r^{-2}-\varphi_r$. In the free random-cluster law with component weight 2 and edge parameters $1-e^{-B/r^2}$, write $p(n,g)$ for the probability that every cluster on $2n$ sites is smaller than $2ng$. Use the following observations from ZC Section 5.

1. Independently coloring clusters with fair signs gives the zero-field Ising law. On a bad graph, both signs reach $\nu$ spins with probability at least half. Indeed two components of size at least $\nu$ can be colored oppositely. If there is only one and its fraction $c$ is at least half, the remaining signed sum opposes it or vanishes with probability at least half. Otherwise, when there are at most one such component and $c<1/2$ is the largest fraction, the second moment of the signed mean is at most $c^2+(1-g)(1-c)/2<g^2/2$.
2. On this coloring event,
$$
U_\varphi\ge C_*=\log\frac{\nu+1}{d+1}
 +\frac d{2(d+1)}+\frac{\nu}{\nu+1}-\frac{\nu}{N-\nu+1}.
$$
At fixed counts each sign maximizes its own internal coupling by occupying an interval, by monotonicity with rank distance. Putting the two intervals side by side realizes both maxima. There are then at least $\min(r,N-r,\nu)$ crossing pairs at distance $r$. Sum the constant part to $d$ and use lower integrals of $1/x$ and $\nu/x^2$ on the next ranges through $\nu$ and $N-\nu$.
3. For a lower bound on the relative partition function use tilings by one plus spin or $j$ minuses followed by one plus, $1\le j\le16$. The latter cost at most the energy of a minus interval in a plus sea, $c_j=2\sum_{r\ge1}\min(j,r)/r^2$. Give these tiles respective weights $1,w_j$ with $0<w_j\le e^{-Bc_j}$ and set $H_0=1+\sum_jw_j$. Take $1<\lambda_-\le1+\sum_j w_j H_0^{-j}$. The weight sum for length $k$ is at least $\lambda_-^{k-16}$, initially by the all-plus word and then by induction on the final tile since $\lambda_-\le H_0$. Parsing is unique and spin reversal gives a disjoint family by the sign of the last spin.

Thus by the lemma and relative weights $\exp[-B(U_\varphi+U_\ell)]$,
$$
p(N/2,g)\le 2e^{-BC_*}(M^{d-1}v)_{1,0}
   (\lambda_+/\lambda_-)^{N-4d}\lambda_-^{16-4d}
\le 27691282\cdot10^{-12}<28\cdot10^{-6}.
$$
The certificate gives $\lambda_+<1.000178624$, $\lambda_->1.000143690$. Replacing $A$ by $M$ at the same scales gives the larger control estimate in the development trace.

## Propagation to infinite volume

I invoke ZC's recursion (1), Sections 2–4, including its hypothesis $n\ge34000$, $0.82\le g\le0.91$, $s=Bg^2>1$, $D\ge6$, $C>D+6$ integral. Here $H=5-4g+0.001$, $F(r)=(2H/(H+r))^s$, and
$$
\begin{aligned}
E&=2(H+D-1)F(D-1)/(s-1),\\
L&=2+4\sum_{a=1}^{12}\min(1,2F(2a))+4(H+24)F(24)/(s-1),\\
Q(g,p,D,C)&=E+LCp+D(D+1)p+(2C)^6p^5/720.
\end{aligned}
$$
From $p(n,g)\le p$ this gives $p(Cn,g(1-(D+10)/(2C)))\le pQ$. The lemma uses overlapping children of length $2n$, disjoint marked defects and unexposed bridges. Its proof uses the coupling through $s$ in the bridge integral and hence applies here. No independence of overlapping children is assumed.

Start with $n=38700$, $g=0.91$, $p=28\cdot10^{-6}$. Use the ten $(D,C)$ rows in [output.txt](output.txt), rounding density down to multiples of $10^{-8}$ and probability up to multiples of $10^{-12}$. The final bounds are $g_*=0.85094234$, $p_*=322919\cdot10^{-12}$. Set $D=180$, $C_j=\lceil40000(3/2)^j\rceil$ from $j=0$ onwards. With no further rounding, the density stays at least $g_*(1-285/40000)>0.84$ by bounding the product loss by the sum. For $p_j=p_*(3/5)^j$,
$$
Q(g_j,p_j,D,C_j)\le Q(0.84,p_*,180,40001)\le 0.417923<3/5 .
$$
Indeed the bases in $F$ are below one and decrease as $g$ increases, while $s$ increases. The products $C_j p_j$ and $C_j^6 p_j^5$ are bounded using $(3/2)(3/5)<1$ and $(3/2)^6(3/5)^5<1$ with the ceiling absorbed into 40001. This proves the induction.

For any $h>0$ the field magnetization on lengths $l=2n_j$ along this sequence is bounded below by
$$
\frac{1}{hl}\log\mathbb E_0\exp(h\textstyle\sum_i\sigma_i)
\ge\frac{1}{hl}\log\big((1-p_j)\cosh(0.84hl)\big)
$$
by convexity and cluster coloring. The full mean has a limit by the pinned-vertex comparison of ZC Section 6. Enlarging a centered window increases the connection probability to the positive pin, and any fixed such window fits around all but a vanishing fraction of sites. Thus the limiting mean at each positive field is at least 0.84, and the lower bound survives sending $h$ down to zero. The finite seed has strict slack by continuity in $K$. Keeping the ten density choices fixed and using the continuous recursion for their probability bounds without rounding, the final strict tail test persists locally in $K$. This proves the strict critical bound.

## Reproduction

Run `python -I -B -X utf8 check.py`. The code uses only integer and rational enclosures. Grid size is $10^{-48}$. To enclose $e^{-x}$ it brackets $e^{-x/2^{76}}$ by $1-x/2^{76}$ and $(1+x/2^{76})^{-1}$ and squares 76 times with outward rounding. The sum of inverse squares uses the first 1000 terms and the integral remainder bound. Transfer entries and actions are rounded up, and the positive-vector inequality is checked componentwise. Integer bisection bounds the smooth power with exponent $27/10$. For the recursion round $s$ down to a multiple of $1/1024$, take ten upward-rounded square roots of each base and raise to the resulting integer numerator with upward rounding. The smaller exponent increases all estimates. [Development notes](log.md) record the control calculation and small-word checks.
