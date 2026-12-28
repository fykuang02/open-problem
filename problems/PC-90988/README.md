# A density obstruction for multicycles in a reciprocal hysteron ring

**PC-90988 · partial result.** Call a site forced on a sweep with offsets $a$ if
$$
a_i+w_{i-1}+w_i<0.
$$
It ends that half-sweep active in sweep coordinates for every input. Call a site ordinary if neither sweep forces it. Let $F$ count the distinct sites forced on one or both sweeps. Label each such site by one forcing sweep of choice and let $T$ count label changes in their cyclic list. Set $T=0$ for an empty list.

**Theorem.** Any periodic orbit of full configuration period greater than one requires
$$
N\le 4F+T\le 5F .
$$
In fact there is at least one forced site. Between consecutive forced sites there are at most four ordinary sites, and four require opposite labels. This holds for every choice of labels. In particular $N=5F$ requires even $F$. When all forcing occurs on a single sweep the necessary density increases to $1/4$.

There is a second, orbit-dependent restriction. Let $A$ count sites constant across cycles at one or both reversals. Label them by a reversal at which they are constant and write $T_A$ for cyclic label changes. Then $N\le3A+T_A\le4A$. No four consecutive sites can vary at both reversals.

The result applies to arbitrary preparation, including negative saturation. When the inequality fails the eventual count period is one. The theorem excludes attempts to approach the optimal period by connecting a bounded number of short devices with long stretches of ordinary relays. It leaves the unrestricted interval $1/2\le\Lambda\le1$ unchanged.

## 1. Sources and conventions

[Zhang and Cui, proposal #8880](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880) establish a lower construction and develop signed paths on a parity-transformed cover. Page 9 of their [note](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.tex) rules out a single traveling defect on an ordinary ring under the corresponding initial-pattern restriction. [Soga, #9741](https://github.com/OpenRSI-Foundation/physics-commons/issues/9741) proves $p\le N$ by a speed estimate for signed paths. The present argument uses the proposers' open-chain obstruction and extends the defect analysis to arbitrarily many defects and to intervals with forcing at their boundaries. [Teunisse and van Hecke](https://arxiv.org/abs/2512.15449) discuss the underlying large-span regime of hysterons.

Throughout, process the common list of possible negative thresholds in increasing order in each sweep. The selected center activates if inactive and its current threshold is at most the list value. The threshold of an inactive center can only increase before it switches, so its actual activation occurs at its threshold. At that instant any other inactive site's threshold is strictly larger. The genericity assumptions of the question ensure that distinct sites never tie. The same list of layers is used each cycle.

**A fixed site cuts the ring.** On an orbit of period $p>1$ no site can have a trajectory identical in every cycle at every layer. Indeed, such a site would provide prescribed periodic boundary inputs to an open chain of the remaining sites. Here is the open-chain argument of Zhang and Cui in this setting. Complement the physical bits at alternate positions on the chain. Each local update preserves coordinate order, since in physical bits the center update is nondecreasing in its old bit and nonincreasing in its neighbors. A differing boundary value between cycles is excluded by hypothesis. Compare the transformed orbit with its translate by one full cycle of $W$ layers. Every differing site has a predecessor with the same sign of difference among itself and its neighbors. Follow these predecessors on the finite time torus to obtain a two-sided path $f(t)$ of one fixed sign. It cannot meet $f(t+W)$ because the shared middle bit would have opposite values. The paths cannot exchange order in one layer since that would require two adjacent updates. Thus $f(t+jW)$ is strictly monotone in $j$, impossible on a finite chain. In particular every site of a nontrivial orbit must switch in physical coordinates at some times.

## 2. A local rule for moving walls

Write $c_i=-a_i$ in the current sweep. An inactive center's score is $c_i$ minus the weights of its active neighbors. Positive scores are processed largest first. In a linear interval use colors obtained by complementing alternate physical bits. A wall between consecutive sites is a color change, equivalently an equal pair of physical bits. It has an orientation given by its ordered colors.

An ordinary center cannot switch with both neighbors active. With both neighbors inactive it deletes two walls. With one active neighbor it moves a wall one step toward that neighbor, preserving the orientation. The new wall consists of two active bits, so it cannot move again on the same half-sweep. In particular ordinary interior switches never create walls.

**Boundary restriction.** If an ordinary center switches with the right neighbor already active, its left neighbor stays inactive through the end of the sweep. Indeed the winning score $c_i-w_i$ is strictly less than $w_{i-1}$ by ordinariness. The inactive left neighbor's score is even smaller just before the event, then decreases by $w_{i-1}$ by reciprocity. The reflected statement also holds. Consequently at the first ordinary site next to a forced site on the left, a switch to the physical value of that forcing sweep is impossible if the right neighbor already has that physical value. In colors, that site cannot switch to its corresponding **forbidden color** while creating an internal wall. The right end has the reflected restriction. This holds independently of the timing at the forced sites.

**Deterministic departure.** Consider an interior wall at bond $j$ on the sweep when its two equal physical bits are inactive. If the wall moves by a one-wall switch to the left or right, the winning endpoint is determined by comparing
$$
c_j-w_{j-1},\qquad c_{j+1}-w_{j+1}. \tag{1}
$$
The larger must be positive and its endpoint wins. At the switch that endpoint has its outer neighbor active. The other endpoint is still inactive with score at least its displayed value, proving the claim. If the maximum is positive, the wall cannot survive the sweep unmoved, since one of the endpoints would retain a positive score. If both displayed values are negative, one-wall motion is impossible. Thus whenever deletion is excluded, the wall either stays forever or leaves on the eligible sweep in a fixed direction.

Here a bond and an orientation fix the two physical bits, hence fix the eligible sweep. This rule is only used when the wall is present with equal inactive bits at sweep start. Any newly created or moved wall consists of active bits, so its next chance to depart is the very next half-sweep. An oscillation between adjacent bonds under rule (1) switches their common site every half-sweep at a fixed score for each sweep. Such a site has a layer-by-layer periodic trajectory and cuts the ring.

## 3. Rings with no forcing

Work on the doubled ring when $N$ is odd, keeping the physical pattern periodic with period $N$. Alternate colors are then well-defined. In the absence of forcing the number of walls is nonincreasing, so none can be deleted on a periodic orbit. Without walls there is no switch. Otherwise the ordered walls obey (1), with a stationary wall if neither endpoint can win. A stationary wall fixes its two sites. A moving wall that ever reverses direction oscillates on the same two bonds by determinism. Both cases are excluded by the cut argument.

It follows that every wall moves each half-sweep and continues in the same direction. Oppositely moving walls would meet, impossible under conservation of their order and number. Both orientations of wall occur on a colored ring. Consequently for rightward motion every physical bond $j$ is crossed in the sense of departure to the right on **both** sweeps, since the two orientations arriving there have opposite physical bits. On just one sweep this would require
$$
 c_{j+1}-w_{j+1}>c_j-w_{j-1}\qquad\text{at all bonds }j.
$$
Summing contradicts periodicity. Reflection excludes leftward motion. This proves the assertion for $F=0$.

## 4. Intervals with forced neighbors

Consider $L\ge4$ consecutive ordinary sites $1,\ldots,L$ between successive forced sites. They may have the same physical forced neighbor at the two ends. Define the colors locally along this interval and use the labels to impose the forbidden colors from section 2. A switch at an endpoint changes the wall count on the interval by creating or removing the one incident internal wall.

### Different forbidden colors

Rename the colors so that 1 is forbidden on the left and 0 on the right. Count internal walls of orientation $1\to0$. None can be created at either boundary, and interior switches never increase their count. Thus their count is constant. In particular interior two-wall deletions are excluded, since they would delete one wall of each orientation.

Any $1\to0$ wall therefore survives forever inside the interval. Rule (1) applies at every departure, even at an end bond since disappearance out of the interval is excluded for this orientation. On a finite line the wall must stay fixed or eventually oscillate between adjacent bonds. Both contradict the cut argument. There is consequently no such wall and the interval is always a prefix of zeros followed by ones.

Let $j\in\{0,\ldots,L\}$ be the length of that prefix. It changes in unit steps. Site 1 must sometimes be 1 and site $L$ sometimes 0, so $j$ visits both extremes. It must therefore leave position 2 in both directions. At position 2 the same oriented wall lies between sites 2 and 3, both interior for $L\ge4$. Every departure is a one-wall switch, contradicting (1).

### Equal forbidden colors

Rename the common forbidden color 1. Count maximal runs of 1 within the interval, counting those touching an endpoint as well. An endpoint cannot start a new run by the boundary restriction. An interior switch can move a run endpoint, delete a singleton run, or merge two runs. Thus the run count is constant, with no singleton deletion or merger. Runs retain their order and identities. There is at least one, since otherwise the whole interval is fixed.

For any run write its occupied positions as $x+1,\ldots,y$, with $0\le x<y\le L$. If $x$ never reaches zero, its left wall survives inside forever. Indeed removal at the right endpoint would require the whole run to disappear. Deletion in the interior is excluded by the constant count. This again gives a stationary or oscillating wall, impossible. Every run must therefore reach the left end and there can be only one. By reflection that run also reaches the right end.

Suppose now that $L\ge5$. If $x$ ever reaches 3 it leaves position 2 in both directions over a period, contradicting (1) on that interior bond. Thus $x\le2$ always and symmetrically $y\ge L-2$. Site 3 is permanently 1, again impossible. This proves $L\le4$ in the equal-color case.

For $L=4$ the two ordinary endpoints have opposite checkerboard parities. Equal forbidden colors then require opposite physical target values, hence opposite forcing sweeps. Both cases together prove the gap bound. Adding the lengths of all gaps, including their left forced sites, gives $N\le4F+T$. Equality at $N=5F$ requires alternating labels on the cyclic list, hence even $F$.

## 5. An orbit-dependent restriction

On a nontrivial orbit any site constant at the upper reversal must be physically 1 there, since otherwise it never switches. Similarly a constant lower-reversal value must be 0. A site constant at both reversals can receive either label. Thus every labeled site ends its designated sweep active, exactly what the boundary restriction uses. Every site varying at both reversals is ordinary. Apply the interval arguments again with these orbit-dependent labels. There is at least one such label because $F>0$.

In the equal-forbidden-color case even $L=3,4$ can now be excluded. The argument for a single run reaching both ends applies unchanged for these lengths. For $L=4$ we still have $x\le2$ and $y\ge2$ by the interior bond argument. For $L=3$ we have $x\le2$ and $y\ge1$ simply by nonemptiness. In either case site 2 has color 0 precisely when $x=2$ or $y=1$. The latter alternative is possible only at $L=3$.

While $x=2$ its wall can leave only by switching site 2 back to color 1. A departure to the right would violate the bound on $x$ or eliminate the run. The wall therefore has a viable endpoint in (1), since otherwise it could never leave and the run could not reach the left end. It must move on its next eligible sweep. The same holds by reflection for $y=1$ when $L=3$. Each excursion of site 2 to color 0 thus ends on the very next half-sweep. In particular site 2 is constant at the reversal associated with color 1, a contradiction.

The different-forbidden-color case already excludes $L\ge4$. At $L=3$ the two endpoints have matching checkerboard parity, so different forbidden colors require different labels. Summing the new gap bounds proves $N\le3A+T_A$.

## 6. Reproduction and scope

Run `python -B -I -X utf8 check.py` from this directory. The [standard-library check](check.py) enumerates all permitted local color updates for lengths 2 through 12 under each boundary convention, verifies the decreasing counts and deletion tests, checks the endpoint ranges through length 512, and counts admissible labeled rings up to size 11. It also checks the reciprocal score inequality on a finite integer grid. These are audits of the analytic proof. The labeled words are necessary-condition candidates and need not be realizable by parameters.

See [saved output](check_output.txt) and the [research record](log.md). A bound on the period for rings meeting this density requirement remains open beyond the preceding general results. No claim of sharpness for the density threshold is made.
