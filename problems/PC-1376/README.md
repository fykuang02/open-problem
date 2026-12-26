# PC-1376 · Extensive escape from the shifted two-flux sector in the spin-one quench

For the [spin-one square torus](https://openrsi.foundation/openrsi-physics/commons/p/PC-001376/) I obtain an analytic small-time rate for loss of the entire two-flux subspace and the leading charge-density difference from the matched spin-half model. This rules out uniformly accurate truncation of the global state to that subspace even on a fixed short time interval. It does **not** rule out a later revival of a local observable. [The spin-half quench study](https://arxiv.org/pdf/2403.08858) treats the charge-proliferated initial state with hard-core matter and motivates the comparison.

Take $N=L^2$ sites, even $L\ge4$, $K=N/2$. Write $c$ for the coefficient of $(E-1/2)^2$ and $g>0$ for the magnitude of an allowed hop **including** the spin-one ladder factor $\sqrt2$. Use the vertical signs of the problem. Let $Q$ count holes on the even sublattice, so the normalized staggered density is $1-2Q/K$. Let $A$ count links at flux $-1$ and $P_0(t)$ denote the probability $A=0$ in a flux readout. Put $d=2c-2m$ and
$$
 B_j(D)=g^2D^2/12+(2j-1)g^4/3 .
$$
Then, uniformly in size,
$$
 \begin{aligned}
 \langle Q\rangle/K &=4g^2t^2-[3B_4(-2m)+B_4(d)]t^4+O(t^6),\\
 \langle A\rangle/K &=g^2t^2-B_4(d)t^4+O(t^6),\\
 K^{-1}\log P_0(t)&=-g^2t^2+(g^2d^2/12+11g^4/6)t^4+O(t^6).
 \end{aligned}
$$
In the projected model with fluxes $0,1$ and the same transition amplitude, $\langle Q\rangle/K=3g^2t^2-3B_3(-2m)t^4+O(t^6)$. All displayed intensive quantities have analytic thermodynamic limits in a neighborhood of zero. In particular for all sufficiently small fixed $t>0$, $P_0(t)\le\exp(-K g^2 t^2/2)$. Every normalized vector in the shifted spin-half sector has squared overlap with the evolved state at most $P_0(t)$.

## Counting configurations through fourth order

Subtract the initial diagonal energy. Each even source has four allowed destinations. Moving right lowers flux one to zero, moving left or down raises zero to one, and moving up lowers zero to minus one. The last set forms a perfect matching with diagonal cost $d$. The other three costs are $-2m$. Projecting out minus one leaves a regular degree-three graph.

Let $j=4$ or $3$ and $M=jK$. A single-hop configuration on edge $e$ has amplitude matrix element $g_e=\pm g$ and cost $D_e$. After this hop only the reverse move or the $M-(2j-1)$ disjoint moves are possible. The hard-core constraint blocks every other adjacent edge. Two disjoint moves have two orders with equal product and distinct pairs have distinct flux records. Thus the entries from the initial configuration to $e$ of the first three Hamiltonian powers are
$$
 g_e,\qquad D_e g_e,\qquad
 g_e[D_e^2+Mg^2+2(M-2j+1)g^2].
$$
For the third power these are the diagonal steps, return through the initial state and return through a disjoint pair. Squaring the exponential series, then assigning to $e$ its share in every two-hop record containing it, adds $(M-2j+1)g^4t^4$ from pairs. The total edge contribution is $g^2t^2-B_j(D_e)t^4$. This gives the first two formulas and the projected comparison. At fourth order the probability of two minus-one edges is $\binom K2g^4t^4$. Hence $P_0=1-\langle A\rangle+\binom K2g^4t^4+O_N(t^6)$. Expanding the logarithm cancels the order $K^2$ term.

## Uniform remainder and convergence

For a single-site or link projector use the nested commutator expansion. Include both endpoints of a measured link in the initial support. After $r$ commutators at most $r+2$ vertices have been visited. Terms touching them have summed norms at most $(r+2)(|m|+4(g+|c|))$, after subtracting the scalar center from each electric term. Thus the order-$k$ Taylor coefficient in norm is at most $(k+1)[2(|m|+4(g+|c|))]^k$. Each fixed order stabilizes once its finite neighborhood does not wrap the torus. Time reversal in the real product basis makes the expectations even.

For the global logarithm a local commutator estimate would be insufficient. Work with the analytic continuation of the forward and backward evolutions, with the projector onto $A=0$ between them. The diagonal evolution commutes with that projector. In the interaction picture every hop is still supported on its two sites and link, with norm at most $g\exp(|t|D_*)$ on the straight time contours, $D_*=2(|m|+|c|)$. This follows directly from the local diagonal energy difference and disjoint two-state hopping blocks.

Group all expansion terms by the set of bonds used on either contour. Each used bond occurs at least twice, since its final bra and ket fluxes must agree. The weight factors over vertex-disjoint connected components of the used set. Indeed the state and the measurement are products, disjoint terms commute and summing contour shuffles gives products of ordered integrals. Thus $P_0$ is a sum over collections of vertex-disjoint nonempty connected edge sets with activities $w(C)$ satisfying
$$
 |w(C)|\le(e^x-1-x)^{|C|},\qquad
 x=2g|t|e^{D_*|t|}.
$$
The two contour lengths add in this bound. Summing multiplicities at least two on every edge with the exponential factorials gives the expression. No positivity of the real-time activities is assumed.

For completeness let $Z(U)$ be the same sum restricted to vertices $U$, with $Z(\varnothing)=1$. Choose radius $R=0.05/(g+D_*)$. For each vertex $v$ split off the unique component containing $v$, if present. The ratio $Z(U)/Z(U\setminus\{v\})$ differs from one by at most
$$
 \sum_{k\ge1}16^k(e^x-1-x)^k 2^k<1/2,\quad |t|\le R.
$$
Inductively every smaller deletion costs at most a factor two in reciprocal ratio, and a connected $k$-edge set has at most $k$ other vertices. At most $4^{2k}$ such sets touch $v$ by tours of the doubled edges starting there. The resulting geometric ratio is bounded using $x\le0.1e^{0.05}$. This proves the induction and a zero-free disk. Summing the analytic logs of deletion ratios gives $|\log P_0|/K\le2\log 2$. Cauchy's estimate now makes the even Taylor tail from order six uniform, bounded by $2\log(2)(|t|/R)^6/(1-(|t|/R)^2)$ inside the disk.

To check thermodynamic convergence mark each bond by its own indeterminate in the hopping. Every coefficient of the log supported on a disconnected set vanishes, because setting all other variables to zero splits the expectation into a product. Fixed-order connected sets have bounded diameter and their multiplicities per site stabilize on even tori. Together with the uniform tail this proves the stated limit. The disk provides no control at a full oscillation period, so the size dependence of later charge revivals remains unresolved.

Run `python -B -I -X utf8 check.py` with the standard library. The [exact check](check_output.txt) enumerates all configurations needed through order four on two tori including staggered signs and tests the analytic radius bound.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
