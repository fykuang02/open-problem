# PC-11482 · How a covariant state-selection rule can change the MAS exponent

The [temperature-independence question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/) asks about $C_{\rm MAS}$ within a phase. We give a **scope result**. For general stationary finite-range disordered Ising models, translation covariance and covariance under finite coupling changes alone allow a continuously varying exponent, even when the bulk model and all parameters of an auxiliary boundary rule are fixed. We construct a three-dimensional example and separate the bulk order from the selection effect.

The limitations are important. This is a randomly oriented stack of independently ordering frustrated layers with correlated couplings. The global orientation makes the disorder nonergodic. Selection uses the disorder and a thermal auxiliary process. The example leaves the question for iid Edwards–Anderson couplings and the usual periodic metastate open. In particular it gives no reason to reinterpret the single-temperature data of [Billoire et al., Eq. (5)](https://arxiv.org/pdf/1704.01390#page=4). We use the covariance requirements of [Newman, Read and Stein, Definitions 3.1–3.2](https://arxiv.org/pdf/2204.10345#page=8), whose Eq. (18) states the scaling expectation.

## 1. A finite-range bulk with many ordered states

Choose a uniform unit vector $u$ on the sphere in $\mathbb R^3$ and $m=\max_i|u_i|$. With an independent $U$ uniform on $[0,1)$ label each lattice site by
$$
 \ell(x)=\lfloor u\cdot x/m+U\rfloor .
$$
For the unique dominant coordinate (ties have zero probability), each line parallel to it has one site in each layer. The two remaining coordinates in increasing axis order thus identify each layer with $\mathbb Z^2$. Connect square nearest neighbors in these coordinates with strength $+1$ and both diagonals of each square with strength $-\delta$, $0<\delta<1/8$. There are no interlayer bonds. In the original lattice nearest projected neighbors differ in the dominant coordinate by at most one and diagonal neighbors by at most two. Range $\sqrt6$ suffices. The signs on every elementary triangle are frustrated.

Use energy $-\sum J_{xy} s_xs_y$ counting each edge once. The reference layer has translation-invariant Gibbs states $\gamma_\beta^\pm$ of opposite magnetizations $\pm M_\beta$, with $M_\beta>0$ for all sufficiently large $\beta$. Here is an elementary construction. In a plus exterior, draw the outer square-lattice domain boundary around a minus site, with a consistent resolution at degree-four dual vertices so the interior is separated by disagreeing edges. Flipping its interior gains two per nearest-neighbor boundary edge. A diagonal crossing can be charged to a crossing edge along a fixed two-step route between its ends, and at most four diagonals can charge one edge (the two squares sharing it). Thus the energy gain is at least $(2-8\delta)$ per edge. Equivalently one can take the external boundary of the nearest-neighbor minus component with all finite holes filled, using a closed dual walk. For a specified boundary the flip is injective. Counting the walks around a given site by $C l^2 4^l$ at length $l$ gives a uniform minus probability below $1/4$ at large $\beta$. Average the plus-box measures over translations putting the origin in the central half of the box and take a weak limit. This preserves the bound and gives a translation-invariant DLR state. Use spin reversal for the other state. No clustering estimate is needed.

Randomize signs by multiplying each coupling by $\eta_x\eta_y$. In each layer and along each row in its first projected direction, use independent uniform offsets modulo three and partition into triples. In each triple use independent fair bits $a,b\in\{-1,1\}$ and set the three signs to $(a,b,ab)$, independently across triples. This is stationary, each pair of sites has independent fair signs, and every nonzero coupling has symmetric marginal sign. The hidden gauge leaves frustration intact. The full disorder is stationary because translations relabel the layers, shift the projected coordinates and preserve the uniform phase modulo one.

For a layer-sign sequence $S$ take the product of $\gamma_\beta^{S_l}$ across layers and apply the site gauge. Call this Gibbs state $\Gamma_S$. Its local means are $\eta_x M_\beta S_{\ell(x)}$, giving a positive spatial mean square $M_\beta^2$. Its spatial mean vanishes almost surely for signs sampled independently of the gauge given the geometry. Indeed, over cubes the second moment of that mean is $M_\beta^2$ divided by the volume by pair independence, a summable bound. This model has frozen local order without net magnetization. It has special layer structure and does not model generic spin-glass frustration.

## 2. Why the choice can be made covariantly

The layer gauge can be read from the couplings. The connected components are layers and their asymptotic planes recover $u$ up to sign, since each component stays at bounded distance from a plane and projects onto the whole square lattice. The layers are ordered up to reversal and integer shift. Divide each signed bond by its known reference value. The products $\eta_x\eta_y$ on connected edges determine a gauge up to a global sign per layer. The empirical mean of products of three consecutive signs in the first projected direction tends to $1/3$ for the correct choice, since one third of triples match a block and the others have zero expectation. This follows from the ergodic theorem along rows or by averaging independent rows. The statistic also distinguishes the two gauges after any finite change of sites.

Suppose two typical coupling configurations differ in finitely many places. Removing finitely many edges leaves one infinite component and finitely many exceptional sites in each affected square layer. Consequently corresponding layers coincide away from a finite set. With the recovered normal fixed, genuinely distinct phases of the floor partition would change membership along infinitely many lines, by irrationality of the projected slope ratios almost surely. Thus the partitions agree up to relabeling. The two gauges have the same products off a finite set of edges, so the triple statistic makes them agree off a finite set of sites. The change is a finite spin flip, and the DLR conditional probabilities show that pushing $\Gamma_S$ through it equals the normalized local Boltzmann tilt for the changed couplings. This is true for each $S$. Transport by the same tilt consistently extends the prescription to arbitrary finite defects of a typical sample, since successive normalized tilts compose. Equivalently the extension can be made by enumerating finite defect boxes and finite-valued bond repairs until the stationary full-measure conditions are met. The layer order and gauge tests use countable limits.

It follows that any stationary reversible law of $S$ depending only on $m$ and temperature gives a translation- and coupling-covariant metastate by sampling $\Gamma_S$. Its MAS is spin-reversal invariant when $S$ has global sign symmetry. One can also pair each $\Gamma_S$ with $\Gamma_{-S}$ in equal proportions inside each sample without changing the MAS, since bond changes preserve spin reversal.

## 3. One fixed thermal rule and its exponent

Fix $0<c<1/4$ and $H>0$. Use a Poisson process of intervals $[x,x+l)$ on the real line with intensity $c\,dx\,dl/l^2$ for $l\ge1$. Give each interval an independent sign $\xi$ with law proportional to $\exp(\beta H\xi)$. These are auxiliary boundary variables. Take one independent fair sign at zero. At position $t$ multiply this sign by the marks of intervals covering exactly one of $0,t$. Use the resulting signs at positions $m j$ to define $S_j$. There are finitely many separating intervals for every pair of positions. Products between two positions cancel the reference point. Changing that point preserves a fair reference sign independent of all intervals and marks, proving stationarity. Reflection symmetry gives reversibility.

For distance $d$ the number separating the pair is Poisson with mean
$$
 2c\int_1^\infty\frac{\min(l,d)}{l^2}\,dl=2c F(d),\qquad
 F(d)=\begin{cases} d & 0\le d\le1,\\ 1+\log d & d\ge1. \end{cases}
$$
Hence the squared mean sign product at separation $d$ equals $\exp[-p_\beta F(d)]$ with $p_\beta=4c(1-\tanh(\beta H))\in(0,1)$. There is just one thermal law for the auxiliary variables over the whole low-temperature interval.

For $y-x=r e$ with $|e|=1$, put $D=m|\ell(x)-\ell(y)|$. For distinct layers the MAS means are zero and its squared two-point function is exactly $M_\beta^4\exp[-p_\beta F(D)]$ by independence inside each sampled product state. The square is taken **after** averaging over the sign process. Within a layer it is at most one. By the floor formula $D$ differs from $r|u\cdot e|$ by at most one. The scalar $v=|u\cdot e|$ is uniform on $[0,1]$, so same-layer pairs have probability at most $1/r$. For $rv>2$, $D\ge rv/2$. This bounds the rescaled cross-layer term by a constant times $v^{-p_\beta}$, integrable uniformly in the direction of the displacement. The interval $rv\le2$ contributes $O(r^{p_\beta-1})$ after rescaling. Consequently
$$
 C_{\rm MAS}(r)\sim \frac{M_\beta^4 e^{-p_\beta}}{1-p_\beta}\,r^{-p_\beta},
 \qquad \zeta(\beta)=3-4c(1-\tanh(\beta H)).
$$
The same argument with $H=0$ yields the constant exponent $3-4c$ in exactly the same bulk. Thus the varying exponent in this construction comes from the sampling of ordered states. Proving temperature universality for the physical periodic construction would require information beyond the two covariances tested here.

Run `python -B -I -X utf8 check.py` with NumPy and threadpoolctl. The [check](check.py) enumerates sign blocks and frustrated plaquettes and brackets the orientation average without assuming independence between the dominant coordinate and the displacement projection. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
