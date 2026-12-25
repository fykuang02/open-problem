# Finite-scale diagnostics

These checks use [the stationary cylinder construction](sampler.md). They are deliberately separated from the theorems. The samples have a finite circumference, the bins are at finite lattice spacing, and numerical linear algebra is done in floating point. Standard errors below quantify sampling variation only.

## Loop counts

The primary statistic is
$$
     \widehat I_r=\frac{\text{total enclosed area in faces for the bin}}
                            {W U \log 2}
$$
for the bin $r\le D<2r$ and the usable row count $U$ in [sampler.md](sampler.md). Spans and areas are evaluated on lifted contractible loops. The continuum comparison values in [intensity.md](intensity.md) are about 0.10132 and 0.09189. Choosing the **same** span functional in the continuum and discrete geometries avoids fitting an arbitrary proportionality constant.

We also report total loop length in edges in each bin divided by $WU$. Write $H_r$ for its sample mean. The effective dimension diagnostic
$$
                         2+\log_2(H_r/H_{r/2})
$$
would return $d$ if loop counts per unit area per bin scaled as $r^{-2}$ and mean length as $r^d$. This additional scaling assumption need not follow from weak convergence of unparametrized curves. The standard error uses the paired linearization of this ratio, retaining fluctuations in both bins of the same cylinder. All bins with $r=2,4,8,\ldots$ and $4r\le W$ are shown. No range was selected for a fit.

For example, at width 288 the values for $r=32,64$ are $0.09176\pm0.00141$ and $0.09275\pm0.00191$, respectively, where the error is one sample standard error. The effective dimensions for these rows are $1.835\pm0.025$ and $1.769\pm0.037$. The smaller-scale values are far from stable. The observation motivates testing the larger-loop alternative in the physics literature. It cannot establish a limiting exponent.

## Circuit changes

We also test the consequence (B1) in [stability.md](stability.md) on a separate set of samples. In the coordinate convention of [sampler.md](sampler.md), face $(x,t)$ has black corners $(x,t),(x+1,t),(x,t-1)$. The two spins at neighboring faces agree precisely when the crossed edge is in the matching. Across one full horizontal period the number of sign changes is the even particle number, so a fair choice of one spin gives the unbiased lift. [noise.py](noise.py) checks the reconstructed products in all three lattice directions.

At each step resample the interior sites of one color $x+t\bmod 3$ of this triangular lattice. These coordinates are based on vectors at $120^\circ$. In the coordinates with basis at $60^\circ$ in [arms.md](arms.md), the analogous coloring is $i+2j\bmod 3$. Use the stationary cylinder conditional distribution, freezing the cut rows. A hexagon switch with alternating neighbors changes no particle count. The switches on one color use disjoint vertices of the honeycomb, hence on that color the conditional distribution is uniform product over eligible sites. We cycle through colors in order starting at zero. We measure the event that a positive circuit surrounds an observation center with all its vertices at distances between $r$ and $4r$, inclusive, for $r=2,4,8,12,16$. The largest outer radius is 64 in a cylinder of circumference 192. Periodic seams are lifted when testing a disk.

The circuit test floods the triangular graph from the center through negative sites, treating both complementary regions as negative. Reaching the outside precludes a winding positive circuit by planarity. Conversely, if the flood stops, the reachable set is finite. Its exterior cell boundary gives the required positive circuit by the walk construction in [stability.md](stability.md). The initial distribution is stationary and the one-round disk test is unaffected by the cuts. The available row margin at the extreme centers is about $6r+3-(8/\sqrt3)r$. For the smallest radii this is less than twelve, so the last redraw measures the finite-window dynamics with its stated frozen cut rows. For an infinite-height twelve-round comparison one should allow a margin of at least twelve additional rows.

The recorded disagreement compares each of steps 1, 3 and 12 to the **initial** event. In particular for one redraw it estimates twice the mean conditional variance for the cylinder. At $r=16$ the initial frequency is $0.00853\pm0.00080$, and the probability of change after one redraw is $0.01756\pm0.00144$. These are rare events. There is no claim that the latter probability is bounded away from zero as $r$ increases.

## Replication and uncertainty

Each trial is a freshly initialized stationary window of $8W$ rows. Statistics at different centers in one window, and those for different bins in one window, can be strongly dependent. The independent unit for the means and standard errors is **one complete window**. Center counts in the second experiment are not used as independent sample counts. The initial studies used widths 192 and 288. A third width 384 and the redraw diagnostic were added after examining initial data. The table in [results.txt](results.txt) is descriptive. There are no significance claims or simultaneous confidence intervals.

All trials at a given width follow the same rule without thinning. The implementation uses NumPy's default random generator with separate seed tuples for width and trial. We provide the raw per-window aggregates. The analytic transfer and update identities do not bound floating-point errors in rare conditional branches. The small exact state-space tests in [verify.py](verify.py) include every jump choice at widths six and nine, with a direct comparison of numerical probabilities, plus checks on winding contours and finite hexagons.
