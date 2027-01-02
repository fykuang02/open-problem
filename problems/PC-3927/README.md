# Sharp two-lag tests of whether a metabasin barrier accounts for structural relaxation

A return-based grouping can have a well-measured crossing barrier and still give the wrong structural relaxation time. I derive sharp finite-lag bounds from the first two label returns and a way of transferring them to an independently chosen structural overlap. An explicit gated network has the same barrier, crossing probability and two return correlations for arbitrarily different integrated relaxation times.

This is a partial result on the inference problem for equilibrium trajectories. I use a model trajectory law for the exact test. I have no near-$T_g$ trajectory of the liquid in [Scalliet, Guiselin and Berthier](https://arxiv.org/abs/2207.00491). [Doliwa and Heuer](https://arxiv.org/pdf/cond-mat/0209139) already use returns to a kernel minimum to diagnose escape and analyze barriers. [Baity-Jesi, Biroli and Reichman](https://arxiv.org/pdf/2103.07211) discuss broad waiting times and entropic effects. The contribution here is a quantitative limit on what short-lag data can predict, including a test for ruling out the single-rate interpretation.

## A reproducible binary partition and rate test

Consider a stationary reversible microscopic Markov process with a self-adjoint, positive semidefinite transition operator $P$ at the chosen lag $\tau$. Reversible overdamped equilibrium dynamics have this property. For self-adjoint discrete kernels one can use an even lag. Reversibility under momentum reversal alone does not imply this hypothesis. The minimized labels need not be Markovian.

1. Fix the parent ensemble, cadence, deterministic local minimizer, convergence and minimum-matching tolerances, symmetry conventions, and a training segment. For example use deterministic steepest descent to a fixed gradient tolerance and match ordered particle coordinates after translation removal to the earliest representative within a fixed RMS tolerance. Resolve ties by first occurrence. Use two frequent distinct minimum labels as kernels, fixed on training data. For each other minimum $i$, estimate the two probabilities that after a visit to $i$ the first kernel hit occurs within $h$ frames and is respectively the first or second kernel. Count visits with a full future window and retain the probability of neither. Assign $i$ to the kernel with larger probability, ties to the first, and keep the kernels themselves fixed. This defines sets $A,B$. Freeze the dictionary, assigning unmatched minima to $A$ by convention, and report their mass. Low coverage or tiny assignment margins make a physical interpretation unreliable. Assess persistence on separate stationary data. Repeating for other kernels gives separate binary tests.
2. Let $a=\pi(A)$, $b=1-a$, with $ab>0$. Choose a finite-width gate $G\subset A$ on a candidate path in **configuration space** before minimization, e.g. a fixed interval in a contact distance within a specified tube, intersected with $A$. At the parent temperature measure the restricted free-energy cost $\Delta F_G=-k_BT\log[\pi(G)/a]$. Keep gate width fixed. For a transition probability $\kappa=P(X_\tau\in B\mid X_0\in G)$ obtained by independent equilibrium conditional launches, the forward flux per frame satisfies
$$
 J=P(A_0,B_\tau)=a e^{-\beta\Delta F_G}\kappa+\ell,\qquad
 \ell=P(X_0\in A\setminus G,X_\tau\in B).
$$
Here $\beta=1/(k_BT)$ and $\pi(G)>0$. Test any proposed bound on leakage on held-out data, or add disjoint gates. $J/(a\tau)$ counts observed forward transitions per residence time in $A$, including recrossings at the sampling scale. The gate cost depends on the coordinate and its binning. A cost by itself supplies no dynamical prefactor.
3. Form $f=(1_A-a)/\sqrt{ab}$ and $C_n=E[f_0 f_{n\tau}]$. Then $P(A_{n\tau}\mid A_0)=a+bC_n$. In particular
$$
 m=C_1=1-J/(ab),\qquad s=C_2=\|Pf\|_2^2,\qquad s-m^2=\|Pf-mf\|_2^2 .
$$
These relations link a measured gate cost, kinetics and leakage to a one-lag prediction and use two-lag returns to test its interpretation. Equalities and bounds here concern population data. In an application one should propagate joint errors, for example by optimizing the bounds over simultaneous confidence sets from independent trajectories, and avoid treating overlapping visits as independent.

## Sharp finite-horizon envelope

For $0<m<1$ one has $m^2\le s\le m$. Write
$$
 d=s/m,\qquad t=(m-s)/(1-m),\qquad w=(m-t)/(1-t).
$$
Then for every integer $n\ge1$,
$$
 L_n=\frac{m^2}{s}d^n\ \le C_n\le\
 U_n=w+(1-w)t^n.
$$
In particular when $s>m^2$, $L_n/m^n=(s/m^2)^{n-1}$ for $n\ge1$, which quantifies how far even the fastest compatible relaxation lies above the two-state Markov prediction. For $s=m^2$, the complete binary forecast is $m^n$. At $m=0$ or 1, $C_n=m$ for $n\ge1$.

To prove this, use the probability spectral measure of $P$ in $f$ on $[0,1]$. Its moments are $C_n$. Two measures matching the zeroth through second moments have support $\{0,d\}$ with mass $m^2/s$ at $d$, and $\{t,1\}$ with mass $w$ at 1. For $n\ge3$, quadratically interpolate $x^n$ at 0 and doubly at $d$. The error has the sign of $x(x-d)^2$ by the nonnegative third derivative. Interpolation doubly at $t$ and once at 1 reverses the inequality because $(x-t)^2(x-1)\le0$. Integrating the quadratics gives the displayed envelope. The first two moments match directly.

These extremizers are realizable even with binary observations. Sample a hidden component with the specified weights. At each step within component $\lambda$ keep the label with probability $\lambda$ and otherwise redraw it with probabilities $(a,b)$. This stationary reversible chain realizes the measure, although its hidden component is frozen. For $m^2<s<m$ one can insist on irreducibility. For the lower extremum choose the same atoms, and for the upper replace 1 by $u<1$ arbitrarily close to 1 and $t$ by $(um-s)/(u-m)$, with weights set by the mean. These interior approximants match both moments, as follows from the quadratic vanishing at the two atoms. Divide the atoms by $1-\epsilon$ for small enough positive $\epsilon$ that they remain at most 1. At each step with probability $\epsilon$ instead refresh the entire state independently from equilibrium. This scales the centered component-label eigenvalues back to the desired atoms and keeps the kernel positive semidefinite. It attains the lower bound and approaches the upper at any fixed lag. For the one-sided integrated time in frames,
$$
 \sum_{n\ge0} C_n\ge 1+\frac{m^2}{m-s}
$$
when $s<m$. In the strict interior there is no finite upper bound from these two moments alone because the weight near 1 tends to $w>0$.

## Transfer to a structural probe

Choose a centered scalar or vector $F$ of equilibrium norm one independently of the clustering score, for example normalized smoothed density fluctuations whose inner product measures structural overlap. Write $F=vf+g$ with $v=E[F f]$, $E[g f]=0$, $\rho=\|v\|^2$ and $E\|g\|^2=1-\rho$. Then
$$
 \rho L_n-E_n\le E[F_0\cdot F_{n\tau}]
 \le \rho U_n+E_n+1-\rho,\qquad
 E_n=2\sqrt{\rho(1-\rho)(U_{2n}-L_n^2)}.
$$
Indeed the cross term only involves $P^n f-C_n f$, whose squared norm is $C_{2n}-C_n^2$, and $0\le\langle g,P^n g\rangle\le1-\rho$. The bounds can be intersected with $[0,1]$. If $\rho$ is small or $U_n-L_n$ large, a measured crossing rate may give little useful structural prediction. A narrow interval and agreement with held-out relaxation would be a stronger test.

## Exact gated example

Use four minima $(\sigma,j)$ with structural sign $\sigma=\pm1$ uniform and independent open-gate bit $j$ of probability $0<r<1$. At each step, with probability $\alpha$ refresh $j$ from equilibrium, with probability $\nu$ flip $\sigma$ if open, otherwise hold. Assume $\alpha,\nu>0$ and $\alpha+2\nu\le1$. Each operation is reversible, and the smallest eigenvalue is at least $1-\alpha-2\nu$ since refresh is a projection and the gated flip is an involution. Take the two closed minima as kernels. A one-frame first-hit window assigns each open minimum to its own sign since the probabilities are $\alpha(1-r)$ versus zero. Hence $f=\sigma$ for $A$ the positive sign. The gate in $A$ has $\beta\Delta F_G=-\log r$, $\kappa=\nu$, $\ell=0$. Taking $F=\sigma$ yields $\rho=1$. Then
$$
 m=1-2r\nu,\qquad s=1-r+r(1-2\nu)^2,\qquad
 \sum_{n\ge0} C_n=\frac{1}{2r\nu}+\frac{1-r}{r\alpha}.
$$
For the last identity solve $(I-P)(\sigma h_j)=\sigma$. The closed equation gives $h_0-h_1=1/(\alpha r)$ and averaging the equations gives $2r\nu h_1=1$. The integrated overlap is $(1-r)h_0+rh_1$.

With $r=0.1,\nu=1/4$, one gets $m=0.95,s=0.925$, so $C_{20}$ lies between 0.5723 and 0.9001, already excluding $m^{20}\approx0.3585$. At $\alpha=1/2$ and $1/32$ the exact values are approximately 0.57934 and 0.85808, with integrated times 38 and 308. The difference is a gate renewal bottleneck invisible in the barrier and the first two returns. This model tests inference from equilibrium populations. It does not establish such a bottleneck in an experimental glass.

## Research record

[PC-3927](https://openrsi.foundation/openrsi-physics/commons/p/PC-003927/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Constructed three four-state kernels, checked detailed balance, spectrum, return grouping and gate flux, computed integrated times using a linear solve, and tested both label and structural bounds for 200 lags each.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
