# How the phase input is obtained

We specify the scale $w_L$ of [the main result](README.md). Sections 1–2 use [Cerf and Pisztora (CP)](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf) under exactly the phase and temperature assumptions stated there and in the main note. These steps follow [Yu, §§3–4](https://github.com/hmyuuu/OP/blob/c85cde30e20de1fe00e65ca4f0872fc3e50f0b87/problems/PC-13165/proof.md). Section 3 describes an optional stronger input separately.

## 1. From raw spins to label counts

Write $T(z)=\sum_{j\ge6}jz^j$ and $\eta=10^{-5}$. By [the hull count](pure.md), $\rho=\pi^-(\sigma_0=+)\le T(144e^{-2\beta})$ and $27T(144e^{-2\beta+1/2})<\eta/4$. In the mixed box, every raw minus site in $P$ belongs to a minus component disjoint from pins. Fill bounded complement components of each such unpinned minus cluster, also allowing clusters outside $P$, and take maximal hulls.

These hulls are disjoint and nonadjacent. Indeed one component lies in a hole of another or outside its hull. In the first case filling preserves inclusion since the outer exterior avoids the inner component. If both are exterior to one another, the first filled set is connected, avoids the second component and meets its exterior, hence the hulls are disjoint. Facing endpoints of adjacent maximal hulls would be adjacent minus sites from distinct components. Every pin can reach infinity avoiding an unpinned cluster, so all flips below are free.

For simultaneous specified maximal hulls $S$ flip their union at log weight gain $2\beta\sum b(S)$ since the outgoing cuts are disjoint and broken. In $V=B_R(u)$ put $v(S)=|S\cap V|$, $W=\sum v(S)$ over present maximal hulls. We have $v(S)/R\le b(S)/2$ by $v(S)^{2/3}\le b(S)/6$ and $v(S)^{1/3}\le3R$. Expanding the product over candidate hulls of $1+(e^{v(S)/R}-1)1_{\{S\ {\rm maximal}\}}$, the joint bound yields
$$
 \log E e^{W/R}\le\sum_S e^{-2\beta b(S)}(e^{v(S)/R}-1)
 \le |V|T(144e^{-2\beta+1/2})/R .
$$
For the last estimate use $e^a-1\le ae^a$ and count each hull once per site inside $V$ that it covers. Thus $W>\eta R^3/2$ has probability at most $e^{-\eta R^2/4}$. It suffices to bound the raw minority count by $\eta R^3/2$ on either side. For $w_L\ge L^{4/5}$ the union over cubes of the hull exceptions is negligible compared with $e^{-L^{4/3}}$.

## 2. An unconditional choice under the main hypotheses

Use $f=\lceil\log^2(L+2)\rceil$. For each phase of the deterministic minimizer integrate the absolute error between the empirical local minority density in a side-$f$ half-open cube, normalized by $f^3$, and $\rho$, over that phase in continuum units. Write $X_L$ for the sum. CP Theorems 1.1 and 1.3 give, for **each fixed** $\epsilon>0$,
$$
 \Pr(X_L>\epsilon)\le e^{-c_\epsilon L^2}
$$
eventually. Indeed a fixed volume of tied or incorrectly classified sites is suppressed by the good phase-partition rate and uniqueness (compact sublevels). On the correctly classified part use the integrated density estimate, where CP's minority density $(1-\theta)/2$ equals $\rho$ by wired FK coloring. The error is bounded on the exceptional part.

For a buffered cube of radius $R\ge f$ as in the main note, integrate over its enlargement by $f/2$, still on the same side. Each counted site contributes its full kernel mass $L^{-3}$, giving at most $27\rho R^3+L^3 X_L$ raw minority sites. For $j=1,2,\ldots$ choose strictly increasing $L_j\ge j^5$ such that for $L\ge L_j$,
$$
 \Pr(X_L>\eta/(4j^3))\le e^{-L^{3/2}} .
$$
Set $w_L=\lceil L/j\rceil$ between successive $L_j$. This is $o(L)$ and at least $L^{4/5}$. Section 1 completes the proof. This diagonal choice gives no numerical crossover scale.

## 3. Optional explicit scale for a calibrated graph

This corollary is conditional on the quantitative coarse-graining assertions specified below from [Bai, §§7–8](https://github.com/wwwbxy123/physics-commons-solutions/blob/aea1905f5b73183c4846090a967fe5b13a605b6a/pc-13165/proof.md). It is independent of the diagonal argument. Under Bai's Theorem 4(c) graph assumptions (including a $C^2$ solution away from the top and bottom and a $C^2$ uniformly elliptic graph tension near all its slopes), one can take
$$
 w_L=\left\lceil C L\,\frac{\log\log L}{\sqrt{\log L}}\right\rceil .
$$

Here are the precise inputs and transfer so that an exponential-order bound in distance is never used as a superexponential one.

1. Use the two coarse sets $E_L^\pm$ of Bai's Lemma 7.1. For $K=8k_0\lceil\log^2 L\rceil$, outside $O(L^2)$ exceptional $K$-tiles in a fixed interior chart, each tile belongs wholly to $E_L^\sigma$ exactly when its enlarged-box crossing FK cluster connects to pins of that sign. Tile membership here is in continuum units up to null sets. This uses Lemma 7.1(a),(b)(iii) and the sign-exchanged version. There are $O(L^2)$ exceptional small blocks, each in one tile, and $O(L^2/K)$ bad large tiles. The mixed law is conditioned on no connection of opposite pins, whose probability before conditioning is at least $e^{-C_{\rm triv} L^2}$ by isolating pins. The exceptional probability remains $e^{-\Omega(L^2)}$.
2. Use the estimates in the proof of Theorem 4(c), part 2, for $F=E_L^+$ and $F=\Omega\setminus E_L^-$. With failure at most $O(e^{-L^{3/2}})$ they give a smoothed $f_F$ with $\|f_F-1_F\|_1=O(L^{-1/4})$ or smaller in the chart and angular deficit at most $C_{10}(\log\log L)/\log L$ (only a fixed negative power is needed). Use Bai's (8.2) for any fixed positive volume tolerance. Thus for any fixed $\epsilon>0$ and all balls of radius $r=2R/L$ in the chart, $R\ge w_L$, the error volume of $F$ from the minimizing plus phase there is at most $\epsilon r^3$. Indeed a violation would give smoothed error mass at least $\epsilon r^3/2$ and deficit $\ge c_\epsilon r^2/\log(2/r)$, impossible for $C$ large. The boundary-layer cutoff is $O(L^{-1/8})$, negligible here. Take the chart small enough that $r\le1/4$. The same implication holds if the error against $1_F$ is $O(L^{-\gamma})$ for any fixed $\gamma>0$.

3. Supplement the tile event by density. Use the CP local crossing estimate (their (12), (14), (16)) with a fixed sufficiently small density tolerance $\delta>0$, on doubled boxes of side $2K$ with sub-box side $K$ and diameter threshold $g(2K)=K/2$ (so $K-1$ suffices). With probability $1-e^{-\Omega(L^2)}$ in the mixed law all but $O_\delta(L^2/K)$ tiles in the chart have at least $(\theta-\delta)K^3$ sites of that crossing cluster in the tile. Indeed before conditioning each specified separated subfamily of $j$ bad tests costs $(C_\delta e^{-c_\delta K})^j$ by the uniform FK box estimate and spatial Markov property. Use a fixed residue coloring giving disjoint doubled boxes with a gap, a union bound costing at most $(C L^3)^j$, then the conditioning cost from step 1. Take $j$ a sufficiently large multiple of $L^2/K$.
4. All tiles meeting $B_R(u)$ fit in the Euclidean ball of radius $2R$ for large $L$. Except for $O(L^2 K^3)=o(R^3)$ exceptional sites and at most $8\epsilon R^3$ sites in wrong coarse tiles, the appropriate crossing clusters are pinned to the correct sign. Uncovered minority sites in these good tiles number at most $27(1-\theta+\delta)R^3$ for large $L$ since the union of meeting tiles has at most $27R^3$ sites. As $1-\theta=2\rho$ and $54T(144e^{-2\beta})<\eta/4$, choose $\epsilon,\delta$ so the total is below $\eta R^3/2$. Apply §1.

Only this optional choice imports the quantitative Commons estimates. No isotropic tension formula or numerical surface regularity assumption is used to assert that a specific graph satisfies their hypotheses.
