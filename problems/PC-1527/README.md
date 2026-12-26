# PC-1527 · Faster contraction tests for shared proposals in disks and spin glasses

**Partial result.** Keep the actual common random map in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001527/). With $N$ labeled hard disks and the same uniform destination in both copies, the worst-case pair coupling time is $O(N\log N)$ in expectation for
$$
 1-4\eta-(96-32b)\eta^2>0,\qquad b=1-3\sqrt3/(4\pi).
$$
The positive root is approximately $0.09080282$, above the elementary $1/12$ drift threshold. A separate conditional smoothing argument improves the spin test, for instance proving fast checkerboard coupling at $\beta=0.286$ in two dimensions and $0.180$ in three. These are sufficient tests, below the numerical slow regime. Neither identifies a critical exponent.

The starting point is [Damage spreading and coupling in spin glasses and hard spheres, §§3–4, especially Eqs. 9–12 and Table 2](https://doi.org/10.3389/fphy.2024.1507250). Bounds obtained by changing the two destination proposals need not apply to their random-share experiment. All spin times below count attempted single-site updates, so a full checkerboard sweep costs $N$.

## 1. A damage functional for disks

Normalize the flat square torus area to one. Let $A=4\eta/N$ be a halo area (the disk of exclusion for another center). Assume the halo radius is less than a quarter of the side, automatic for all large $N$ at fixed $\eta$. Let $D$ count unequal labels, $x=D/N$. Ignore the common labels for a moment. At a point let $k,l$ count covering halos from the unequal labels in copy one and copy two. Use
$$
 c(k,l)=k+l-\mathbf1_{\{k>0\}\mathbin{\triangle}\{l>0\}},\qquad
 S=A^{-1}\int c,\qquad V=D-wS .
$$
Here the indicator is one on exclusive coverage. Thus $0\le S\le 2D$. The functional discounts damage whose halos cannot spread it efficiently. Its drift is estimated directly for every pair, so no triangle inequality on configuration space is needed.

**Deleting old damage.** If a damaged label is selected, first delete its two halos. The mean loss of $S$, before possibly reinserting two halos, is at most $2S/N$. Pointwise, when only one side covers, the sum over all possible chosen labels of the cost drop is zero for a singleton, and otherwise $k+l\le 2c$. With both sides present the drop consists of deleted multiplicities plus an indicator if one side becomes empty while the other remains nonempty. Such an extra drop is possible only for a singleton side, and at most two labels can cause it. The sum is at most $k+l+2\le 2c$. Reinsertion never decreases the cost. The union of damaged halos has area at most $A(2D-S/2)$ since $k+l-\mathbf1_{k+l>0}\ge c/2$. Including common halos, the probability of a death given any selected damaged label is therefore at least
$$
 1-A(N+D-S/2).
$$
Proposing outside even the old union suffices.

**Gains on birth.** Fix a common label for the move. The positions causing birth form a subset $B$ of the exclusive coverage, of area at most $A(2D-S)$. Partition $B$ measurably among the $2D$ old damaged halos containing the point, assigning each point to just one, to get sets $B_j\subset H_j$. If the destination is $z\in B_j$, the new halo in the accepting copy changes every point of $B_j$ within one halo radius $r$ of $z$ from exclusive to double coverage. The cost increases by two at each such point, and nowhere decreases. Ignore the old location, which also becomes a damaged center in the rejecting copy and can only help. The expected gain in $S$ from this common-label move is at least
$$
 \frac2A\sum_{j=1}^{2D}\int_{B_j}\int_{B_j}\mathbf1_{\{|z-z'|\le r\}}\,dz'\,dz
 \ \ge\ 4DAb-4(2DA-|B|).
$$
For a full halo the double integral is $A^2b$. Indeed integrating the normalized intersection area of two unit disks at separation $u$ against $2u\,du$ from 0 to 1 gives
$$
 b=\int_0^1\frac{2u}{\pi}\left(2\arccos(u/2)-u\sqrt{4-u^2}/2\right)du .
$$
Removing a subset of area $\delta$ costs at most $2A\delta$. This step retains the geometry of a newly born discrepancy even if the old ones were in a worst-case arrangement.

**Drift.** With $w\le1/4$ the bound on the common-label increment of $V$ increases with $|B|$. Insert its upper bound to obtain $A((2-4wb)D-(1-4w)S)$. Combining cases, for $D>0$ put $u=S/D$ to get
$$
 \frac{N}{D}\mathbb E[\Delta V\mid\text{pair}]
 \le -1+4\eta(1+x-ux/2)
    +4\eta(1-x)\big(2-4wb-(1-4w)u\big)+2wu .
$$
This is bilinear on $[0,1]\times[0,2]$. Set $w=2\eta/(1+8\eta)$. At $x=0$ the coefficient of $u$ vanishes. Since the stated disk range has $\eta<1/8$, one has $w\ge\eta$. At $x=1$ the upper endpoint $u=2$ maximizes and yields $-1+4\eta+4w$, no larger than the value at $x=0$ since $4w(1+4b\eta)\le8\eta$. Thus the bound is at most $-\delta$, with $\delta=1-12\eta+16b\eta w$. Its positivity gives the condition stated at the start.

As $(1-2w)D\le V\le D$, the probability of noncoalescence at step $t$ is at most $N e^{-t\delta/N}/(1-2w)$. A union bound against one reference copy handles any polynomial number of initial copies. For a pair differing at every label the mean is at least $N\sum_{j=1}^N1/j$ by the coupon collector, so the order is sharp in this regime.

## 2. Conditional smoothing for checkerboard heat bath

For a bipartite periodic box with distinct neighbors, degree $z=4$ or $6$, put $\epsilon=(1-\tanh(z\beta))/2$ and
$$
 a(s)=\{\tanh(\beta(s+1))-\tanh(\beta(s-1))\}/2 .
$$
The pointwise worst one-neighbor influence is $a(1)=\tanh(2\beta)/2$ since the remaining sum is odd. Define
$$
 A_z(\beta)=\max_{0\le m\le z-1}\sum_{j=0}^{z-1} a(2j-z+1)
 [u^j](1-\epsilon+\epsilon u)^m(\epsilon+(1-\epsilon)u)^{z-1-m}.
$$

Condition just before the previous color was refreshed. All pairs of its spins at different sites are independent across sites conditionally, although coupled within a site. When the next color is updated the common uniform gives the absolute difference of its heat-bath probabilities. Telescope by switching the neighbors one at a time. For each switch the event of disagreement of that neighbor is independent of the remaining hybrid field, conditional on the earlier information. The remaining signed spins are independent with individual plus probabilities in $[\epsilon,1-\epsilon]$, including arbitrary bond signs. The average influence is multi-affine in those probabilities and is maximized at a corner, precisely the expression above. After removing the conditioning, expected damage in the next refreshed color is bounded by $zA_z$ times expected damage in the previous one.

After the first half sweep, a factor strictly below one gives $O(N\log N)$ updates by the same union and tail argument. The printed numerical evaluations can also be certified directly for the two rational temperatures. For example, replace every exponential $e^u$ at $0\le u\le4$ by its degree-32 series and bound the remainder by the degree-33 term divided by $1-u/34$. The program checks this using exact rational endpoints below. No assumption of annealed bonds enters.

For random-scan spins the unconditioned estimate $za(1)<1$ gives the usual direct one-step drift. The improved conditional calculation requires a fresh independent neighbor layer and is not asserted for random scan.

## 3. Interpretation

Both proofs control births relative to deaths of disagreements under shared noise. Newborn disk discrepancies have a mandatory geometrical overlap with an old halo. In spins, fresh random fields reduce the maximal pivotal probability. These mechanisms are different. A fit with powers of $N$ would give, in sweep units at the critical point, a length exponent $d(\phi-1)$ and crossover exponent $\omega/d$ in the variable $L|g-g_c|^{\omega/d}$. Matching $\phi,\omega$ across dimensions does not match these length exponents. The fast regimes proved above do not settle whether the reported scaling near the coupling transitions is asymptotic.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Checks](check.py) · [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
