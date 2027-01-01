# An anti-concentration gain for the first return of planar linearly edge-reinforced walk

Start with weight $a>0$ on each undirected nearest-neighbour edge and reinforce by one per crossing, as in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17958). Let $T$ be the first positive return time. I obtain, for $n\ge 2$,
$$
 \Pr_a(T\ge n)\le
 C_a\frac{\log^2(2+n)}{\sqrt{n}\sqrt{\log(2+\log n)}}. \tag{1}
$$
For sufficiently small $a$ this uses the small-weight escape estimate of [Basu, Dhar, Kozma and Velusamy (BDKV), Lemma 16](https://arxiv.org/pdf/2612.47168). For **all** $a$ the statement is conditional on the uniform fractional-moment estimate (7) in [Denis Titov's proof, §6](https://github.com/DTitovAI/physics-commons-research/blob/a013f6ec22fe46f0d14370448e2172d79f384d0c/pc-91700/proof.md). I use those estimates as inputs without independent proofs. [#18141](https://github.com/OpenRSI-Foundation/physics-commons/issues/18141) already proposes the bound with two logarithmic powers and no denominator logarithm. The extra gain here comes from a density bound applied **after** changing the root.

## 1. A finite graph estimate

Let $P_o$ denote the mixing law of the conductances of the reinforced walk on a finite connected transitive graph with common weight $a$, rooted at $o$. Take positive edge conductances $x_e$, $x_v=\sum_{e\ni v}x_e$. Their common scale does not matter. Pin one incident edge at $o$ to 1. In the remaining coordinates $y_e=\log x_e$, the density with root $r$ is proportional to
$$
 \exp\left(a\sum_e y_e\right)
 \left(\sum_{\mathcal T}\exp\sum_{e\in\mathcal T}y_e\right)^{1/2}
 \prod_v x_v^{-b_v},\qquad
 b_v=\frac{a\deg(v)+1-{\bf1}_{v=r}}2,                     \tag{2}
$$
where $\mathcal T$ ranges over spanning trees. This is the finite graph magic formula in [Merkl and Rolles, §3, (3.7)](https://arxiv.org/pdf/math/0703027). Their logarithmic deformation and variance bounds in §§5–6 motivate the choice of shift. The normalization is independent of the pinned edge (changing the zero log coordinate has absolute Jacobian one and the density is invariant under a common shift). Transitivity therefore gives equal normalizations for all roots. In particular, with $R_x=x_x/x_o$ for a vertex $x$,
$$
 dP_x=\sqrt{R_x}\,dP_o.
$$
This is the change of measure underlying BDKV Lemma 18.

Let $\varphi$ be any real edge function zero on the edges incident to $o$ and one on those incident to $x$. The stars must be disjoint. Under $P_x$ define
$$
 D=\tfrac14\sum_v b_v\left(\max_{e\ni v}\varphi_e-\min_{e\ni v}\varphi_e\right)^2.
$$
Then $Y=\log R_x$ has a Lebesgue density bounded by $\sqrt{D/(2\pi)}$. To see this, disintegrate Lebesgue measure along $y+t\varphi$ using the orthogonal complement. The linear coordinate change has constant Jacobian, and $Y$ increases exactly by $t$. For the log of the unnormalized line density $\ell$, the tree term in (2) has nonnegative second derivative (half a variance). Each negative vertex term has second derivative minus $b_v$ times the variance of the incident $\varphi_e$ with weights proportional to $x_e e^{t\varphi_e}$. A variable in an interval has variance at most one quarter its squared length. Hence $\ell''\ge-D$, and for each $t$,
$$
 \int_\mathbb R e^{\ell(t+u)}du\ge
 e^{\ell(t)}\int_\mathbb R e^{u\ell'(t)-Du^2/2}du
 \ge e^{\ell(t)}\sqrt{2\pi/D}.
$$
Here $D>0$ by connectivity. Almost every line has finite mass by Fubini. The density bound follows on each such line and then on averaging. In particular
$$
 E_o\min(1,R_x/n)
 =n^{-1/2} E_x e^{-|Y-\log n|/2}
 \le n^{-1/2}\min\left(1,4\sqrt{D/(2\pi)}\right).       \tag{3}
$$
This uses the actual exponential window, whose integral is four. The half moment alone would give just the first option.

## 2. The planar deformation

On a square torus of side larger than $4r+4$, use $r=\|x-o\|_\infty\ge 2$ in periodic distance, and let $j(e)$ be the smaller endpoint distance to $o$. Set
$$
 \varphi_e=\min\big(1,\log(1+j(e))/\log r\big).
$$
Both star conditions hold. At distance $k\ge1$ the incident oscillation is at most $1/(k\log r)$, zero for $k\ge r$. There are $8k$ vertices at those nontrivial distances. Thus $D\le(4a+1)(1+\log r)/\log^2 r$. For $r=0,1$ use the half moment alone. For a box of radius $m\ge 2$ the sum of (3) and these trivial bounds is
$$
 \sum_{\|x-o\|_\infty\le m} E_o\min(1,R_x/n)
 \le C_a\,\frac{(m+1)^2}{\sqrt{n\log(2+m)}} .           \tag{4}
$$
Indeed inside radius $\sqrt m$ there are only $O(m+1)$ vertices. Outside it use $1/\sqrt{\log r}=O(1/\sqrt{\log(2+m)})$ with bounded sizes absorbed into the constant.

## 3. Excursion truncation

Take $m=\lceil K\log(2+n)\rceil$ and the torus much larger than $4(m+n+1)$, so the first $n$ steps agree in law with the planar model. Given the environment, the expected occupation of vertex $x$ on $[0,T)$ is $R_x$. The vector of expected visit counts is stationary by shifting the time interval one step and its origin component is one. The finite irreducible chain has finite mean return, which justifies this argument.

If $T\ge n$, either the excursion leaves the box before returning, or the inside visit count is at least $n$. For the second event use conditional Markov and subadditivity of $u\mapsto\min(1,u)$, giving (4). For small $a$, BDKV Lemma 16 directly bounds the first event by $O_a(n^{-1})$ for large enough $K$. For any $a$ satisfying the estimate from #18141 there are $0<h<1$ and $c,C>0$ with $E_o R_x^h\le C e^{-c\,{\rm dist}(o,x)}$ uniformly on sufficiently large tori. These ratios have the same law for the two descriptions of the mixing measure, since the transition matrix and stationary ratios can be recovered almost surely as long-run empirical transition and occupation ratios on each finite torus. The exit probability is bounded by
$$
 \sum_{\|x-o\|_\infty>m} E_o\min(1,R_x)
 \le \sum_{j>m}8j C e^{-cj}=O_a(n^{-1})
$$
for a suitable $K$. This proves (1). For the small-weight argument the torus comparison needs agreement only for the return event through step $n$, as the exit estimate is used entirely on the torus.

No matching planar lower tail, optimal logarithmic power or independent all-weight localization theorem is claimed.

## Research record

[PC-91700](https://openrsi.foundation/openrsi-physics/commons/p/PC-091700/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The program tests the deterministic energy budget on seven balls and evaluates the full tree polynomial via Laplacian minors on three tori. It tests the finite difference curvature bound and the exact weight in the root-change formula.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
