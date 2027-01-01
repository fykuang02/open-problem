# A morphology-independent bound for the image-charge model of a gated electron microemulsion

**Partial result.** In a specified sharp-interface theory the gain per minority area is bounded from above for every periodic geometry. A dilute disk test gives a lower bound. At large bare tension the ratio of bounds tends to $\pi e/8=1.06747\ldots$. This brackets the extension of a quadratic two-density coexistence window on **each** side. I also bound the perimeter length scale at any prescribed nonzero phase fractions.

[Spivak and Kivelson](https://arxiv.org/abs/cond-mat/0310712) derived the gated fringing mechanism and exponential length scale, also discussed in [their review](https://arxiv.org/abs/cond-mat/0510422). The dilute circular drop comparison for a regularized dipolar model is already in [Ng and Vanderbilt, §II](https://arxiv.org/pdf/cond-mat/9503061). See also [Muratov and Simon](https://arxiv.org/abs/1808.09109) on nonlocal perimeter competition and [Joy and Skinner](https://arxiv.org/abs/2309.03961) on a density-window constraint. Here the comparison keeps the full single-gate potential through the crossover, bounds the gain even allowing arbitrary shapes and periods, and uses the *same* short-distance convention on both sides. It does not evaluate the microscopic line tension or predict a numerical electron density.

## Model and normalization

Take $L=2d$ with gate distance $d$. Use a repulsive pair potential $g V(r)$ with $g>0$ and
$$
 V(r)=r^{-1}-(r^2+L^2)^{-1/2}.
$$
Let $u$ be the indicator of one phase, periodic with any planar period cell, fraction $p=\langle u\rangle$, minority fraction $m=\min(p,1-p)>0$ and Euclidean perimeter per area $P$. Use two locally uniform densities differing by $\Delta>0$, and an isotropic positive tension $\sigma$. Assume all uniform capacitor energy is included in the local bulk energies. Against that local convention the interfacial correction per area is exactly $-G$ with
$$
 G=c\int_{\mathbb R^2}V(|h|)D(h)\,d^2h-\sigma P,
 \qquad D(h)=\langle |u(x+h)-u(x)|\rangle,\qquad c=g\Delta^2/4.
$$
Indeed replacing the density product in the pair energy by the mean of the two squares costs half their squared difference, with another half from pair counting. A constant background cancels. The gate kernel is integrable and has no artificial core cutoff. Only the residual short-range physics belongs in $\sigma$. In particular one should not also include a long-range interfacial correction inside this input.

Set $\tau=\sigma/(2cL^2)$. Let $B$ be the supremum of $G/m$ over the indicated periodic patterns of finite perimeter, including variable fractions. Let $s$ solve $s-(1-e^{-2s})/2=\tau$ with $s>0$. My bounds are
$$
 B_- =32 cL e^{-\tau-3/2}\ \le B\le\
 B_+ =4\pi cL e^{-s}.                                                   \tag{1}
$$
Here $B_-$ is approached or exceeded by a sequence with $p\to0$, also by phase exchange at $p\to1$. The ratio is $(\pi/8)\exp(1+e^{-2s}/2)$. No assertion of shape optimality is needed.

## Upper bound for all arrangements

Translation by $r e$ changes at most the sweep of the interface, giving
$D(re)\le r\langle |e\cdot Du|\rangle$ in directional variation per area. This follows by integrating derivatives on segments for smooth periodic approximants and convolving the derivative measure with a positive mollifier before passing to the limit. Also $D\le 2m$. The circular average is at most $\min(2Pr/\pi,2m)$ by the mean absolute cosine. With $R=\pi m/P$ and $x=R/L$ this gives
$$
 G\le 4cP\left[\int_0^R r^2 V(r)\,dr+R\int_R^\infty rV(r)\,dr\right]-\sigma P
 =2cL^2 P[i(x)-\tau],
 \quad i(x)=\operatorname{asinh}x+x(\sqrt{1+x^2}-x).
$$
In particular $G/m\le 2\pi cL(i(x)-\tau)/x$. Write $j(x)=i(x)-xi'(x)=\operatorname{asinh}x-x(\sqrt{1+x^2}-x)$. Then $j(\sinh s)=s-(1-e^{-2s})/2$ increases from zero to infinity. The unique maximum occurs at $x=\sinh s$, with $i'(x)=2e^{-s}$, proving the upper bound.

## Disk lower bound

For a disk of radius $a$, divide its symmetric difference with its translate by its area and call the result $D_a(r)$. Its derivative is $4(\pi a)^{-1}\sqrt{1-(r/2a)^2}$ on $0<r<2a$, then zero. This follows from the two circular segments of the overlap. Put $W(r)=\int_r^\infty tV(t)\,dt=\sqrt{r^2+L^2}-r$. Integrating by parts gives
$$
 2\pi\int_0^\infty r V(r)D_a(r)\,dr
 =\frac{8}{a}\int_0^{2a}W(r)\sqrt{1-(r/2a)^2}\,dr.
$$
This expression is also the dilute limit per minority area for one disk in a growing square cell. At fixed displacement there is eventually no overlap with translated images and the normalized symmetric difference is at most two. Dominated convergence applies.

For any $b>0$, $\int_0^b W(r)\,dr=(L^2/2)i(b/L)\ge(L^2/2)(\log(2b/L)+1/2)$. For the inequality, the difference between $i(x)$ and $\log(2x)+1/2$ decreases to zero because $2x(\sqrt{1+x^2}-x)<1$. The negative correction from the square root in the integral is bounded below using $W(r)\le L^2/(2r)$ and
$$
 \int_0^1 \frac{\sqrt{1-t^2}-1}{t}\,dt=\log 2-1.
$$
Thus the gain per minority area in this limit is at least
$$
 \frac{4cL^2}{a}\left[\log(8a/L)-1/2-\tau\right].
$$
Choosing $a=L e^{\tau+3/2}/8$ proves (1).

## A length bound even away from dilution

Use $w=2m/P$ as the nominal minority width. For stripes it is the minority width, for identical circular drops the radius. At fixed fractions, stripes of width $w$ have circular mean $D$ exactly $2Pr/\pi$ through $r=w$ because the other width is at least $w$. Keeping only these separations gives $G/m\ge (4cL^2/w)[j(w/L)-\tau]$, since $\int_0^w r^2V(r)\,dr=(L^2/2)j(w/L)$. Use $j(y)\ge\log(2y)-1/2$ and choose $w=L e^{\tau+3/2}/2$. Consequently every geometry at least as good as this elementary lower bound obeys
$$
 \frac{i(x)-\tau}{x}\ge (4/\pi)e^{-\tau-3/2},\qquad x=\pi w/(2L).           \tag{2}
$$
The two roots bracket $x$ by unimodality. For $\tau\to\infty$ the roots divided by $e^\tau$ approach the two positive solutions of $(\log(2y)+1/2)/y=(4/\pi)e^{-3/2}$ by uniform convergence on compact subintervals and strict bracketing on both sides of the maximum. This pins the exponential order of a global length even with no assumption of stripes. It need not control every individual domain.

## Translation into a density window

As one explicit bulk closure, take two quadratic branches with common compressibility parameter $\chi>0$, minima at $n_0$ and $n_0+\Delta$ after subtracting a common tangent. Constrain their density shifts from these minima to be equal, leaving the contrast fixed. At mean density $n$ the variational energy is
$$
 (n-n_0-p\Delta)^2/(2\chi)-G.
$$
For $n<n_0$, relative to the lower pure state the cost before gain is $p\Delta(n_0-n)/\chi+p^2\Delta^2/(2\chi)$. Thus no mixture wins at distance at least $\chi B_+/\Delta$, since $m\le p$. At distance strictly less than $\chi B_-/\Delta$, sufficiently dilute disks win. Exchange phases for $n>n_0+\Delta$. Inside the nominal interval choose the lever-rule fraction and use positive gain, with the dilute argument at endpoints. Hence (1) brackets each outward extension. These are bounds for this constrained two-phase ansatz wherever both local branches make sense. Neither the ungated problem, the microscopic density contrast and tension, nor the location of the physical transition in $r_s$ has been determined.

## Research record

[PC-13500](https://openrsi.foundation/openrsi-physics/commons/p/PC-013500/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Two real-space quadratures test the isolated disk expression at five dimensionless tensions, compare it to both bounds and bracket the nominal width.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
