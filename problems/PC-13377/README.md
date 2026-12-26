# PC-13377 · Optimizing thick straight tubes on the zero-field line

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013377/). I take a nonempty family of **straight coordinate winding pairs**, with the stated macroscopic separation. This specifies the geometry flagged in [challenge #7659](https://github.com/OpenRSI-Foundation/physics-commons/issues/7659). For $h_x=h_z=0$ and $0<\beta=1/T<\infty$, write $p=1-\tanh\beta$ and let $p_c$ be the ordinary nearest-neighbor FK-Ising threshold on $\mathbb Z^3$. My partial result for the full model, with the star coupling retained, is
$$
 \mathcal I=1 \quad (p<p_c),\qquad
 \mathcal I=0 \quad (p>p_c).
$$
The high-temperature conclusion is uniform over the allowed quantum processing. The statement is silent at criticality, for arbitrary meandering paths, and off this line. It does not identify the threshold of a particular decoder.

The diagnostic comes from [arXiv:2607.00134](https://arxiv.org/abs/2607.00134). Compare the gauge model in [arXiv:2610.27939](https://arxiv.org/abs/2610.27939). The ingredients below that matter for optimization are a two-tube quantum reduction and localization of the entire family of Fourier constraints, so the number of possible readers incurs no union bound.

## 1. Diagonal law and the ordered side

Use binary chains and cochains throughout. A computational string $z$ is a primal 1-cochain, and $dz$ is the syndrome, viewed as a dual edge chain. Stars act by adding vertex coboundaries. In the exponential of the stars the only terms surviving on the diagonal are the empty and full vertex sets. Thus $z$ has the classical gauge law with density proportional to $\exp(\beta\sum_p B_p(z))$. The syndrome is an even graph of trivial torus homology, with weight $v^{|dz|}$ for $v=e^{-2\beta}$. This follows from cellular duality and constant fiber size.

Sample the ordinary periodic random-cluster model with $q=2$, $p=2v/(1+v)$, then a uniform even subgraph of its open graph $E$. Before imposing trivial homology the latter has exactly the weights $v^{|D|}$ on even graphs $D$. In fact, the number of choices in $E$ is $2^{|E|-|V|+k(E)}$ with isolated vertices counted in $k$. Dividing the FK weights by this number and summing over supersets gives the assertion. Conditioning on trivial homology costs at most a factor eight, by the dimension of the target.

For $p<p_c$, all open clusters have diameter $O(\log L)$ with high probability. For clarity, in an embedded box of radius $m$ use FK spatial Markov and comparison to wired boundary. The connection probability to the boundary is the center magnetization with plus boundary, at dual Ising coupling $-\log(1-p)/2$. Regard the boundary as nonnegative fields on the interior shell. By the Griffiths–Hurst–Sherman inequality the magnetization is concave along this ray of fields, so it is bounded by the sum of the shell fields times the corresponding zero-field free two-point functions. By ferromagnetic monotonicity and [subcritical exponential decay](https://arxiv.org/abs/1502.03050) this is at most a polynomial in $m$ times $e^{-cm}$. Take $m$ a sufficiently large multiple of $\log L$ and union bound.

Fill each small connected syndrome component by dual faces in its lifted coordinate box, using a deterministic choice depending only on that component and its location. This is possible by contractibility. Read the loop product multiplied by the parity sign of intersections with these fillings. One can restrict to components within a logarithmic neighborhood and discard components meeting its outer boundary, with a sufficiently wide buffer. Both readers then coincide with the same global corrected flat configuration with probability $1-o(1)$. Each sign has zero mean by addition of a flat cochain of odd holonomy. The signs are legal tube observables (diagonal, with no external randomness). This gives the lower branch, since covariance is bounded by one.

## 2. Why quantum observables cannot evade a diagonal independence estimate

Enclose the two backward supports in disjoint solid square tubes of radius $R=\lceil 2\varepsilon L\rceil$ around the two $z$ axes, taking $\varepsilon$ sufficiently small compared with $\kappa$. Include all edges with both endpoints in a tube. The omitted edges on the full vertex set have a single connected exterior and isolated vertices $V_1,V_2$ in the two interiors: all boundary vertices have an outward edge to the connected outside. Set $m=L^3-|V_1|-|V_2|$ and $t=\tanh\beta$.

Let $D$ be the diagonal density of the two classical tube strings. A star product contributes to the partial trace only when its vertex indicator is constant on the exterior. Summing the two possibilities gives exactly
$$
 \rho_{12}=\frac{D}{1+t^{L^3}}\left[
 \prod_{v\in V_1\cup V_2}(I+tA_v)
 + t^m\prod_{v\in V_1\cup V_2}(tI+A_v)\right].
$$
Here the full star product is identity and the interior products have free action (no nonempty subset has zero cut). $D$ commutes with them by gauge invariance. The first term without normalization is a state. It is obtained by a product of local channels on the classical marginal: read each orbit of the interior star group and replace the string by the normalized restriction of $\prod(I+t A_v)$ to that orbit. The orbit distribution within each pair is uniform. The second product equals the first times a unitary, hence the trace norm error of keeping just the first state is at most $2t^m$. Thus total variation decoupling of the diagonal marginals suffices. With disjoint backward cones and independent ancillas, pulling back the readouts gives a product of contractions on the two tubes, also for adaptive processing confined to these cones.

## 3. A second representation and the supercritical geometry

Expand each diagonal plaquette factor as $e^{-\beta}[1+(e^{2\beta}-1)\mathbf1_{B_p=1}]$. Let $E$ consist of dual edges of the plaquettes **missing** from the constraint set. Given $E$, strings are uniform subject to $dz$ supported in $E$. Their count is a constant times
$$
 2^{|E|-|V|+k(E)-r(E)},\quad
 r(E)=\dim\operatorname{im}[H_1(E)\to H_1(\mathbb T^3)] .
$$
Indeed precisely the homologically trivial cycles in $E$ are allowed. Thus the graph law is ordinary FK-Ising at the same $p$ tilted by $2^{-r(E)}$, since $p/(1-p)=2/(e^{2\beta}-1)$.

Assume $p>p_c$. We use [Duminil-Copin, Goswami and Raoufi](https://arxiv.org/pdf/1808.00439), (3.1) and Proposition 1.5. For $k=\lfloor R/100\rfloor$ all dual sup boxes of radius $k$ are good except with probability $O(L^3e^{-ck})$, by conditioning outside doubled boxes. Each has a crossing cluster touching all six faces and containing all open paths of length at least $k$ in the box. The clusters at nearest-neighbor centers meet: a crossing in the direction of displacement contains a subpath spanning at least $k$ inside the overlap. Consequently a connected mesh of centers has a connected system of crossing clusters contained in its $k$-neighborhood. A closed walk of centers has an open walk following it, by joining successive overlap points inside these boxes, with the same winding. One may lift the centers successively and end at the translated starting point. In a corridor avoiding an axis this construction preserves linking as well, by deforming each segment within its box and the overlaps.

Use this on coordinate windings outside the two radius-$4R$ neighborhoods (the two transverse rows can be chosen to miss both squares), and on a meridian at transverse square radius $2R$ around each axis. The first three walks give $r(E)=3$, so the tilted and ordinary laws differ by $o(1)$ in total variation. The meridians are contractible in the ambient torus and link the respective cores once. We also use the connected mesh consisting of the entire radius-$2R$ square perimeter at every height. Its crossing clusters connect in the annulus between radii $R+3$ and $4R-3$ for large $L$. Every open path from radius at most $R+2$ to radius $4R-2$ meets this system on its intervening annular segment: erase loops first, take a vertex at the middle radius (round to the dual grid) and follow the simple path to its first exit from the centered box of radius $k-1$. The resulting segment has length and displacement at least $k$ in the radius-$k$ box.

## 4. Fourier constraints localize on that event

A binary Fourier test on tube strings is indexed by a primal edge chain $a=a_1+a_2$ there. Its conditional expectation is one if $a$ bounds a chain of present plaquettes and zero otherwise, by linear orthogonality. Equivalently there must be a dual 1-cochain $F$ with $dF=*a$ vanishing on $E$, where $*$ denotes cellular duality. Necessarily each $a_i$ is a cycle. Its individual longitudinal winding must vanish: evaluate $F$ around the corresponding open meridian and use Stokes on a spanning disk. The intersection is exactly that winding modulo two because the meridian deforms in the exterior of the tubes to the transverse square.

For cycles of zero winding choose fillings separately inside their solid tubes, yielding dual cochains $F_i$ supported within radius $R+2$. All solutions without the vanishing constraint differ from $F_1+F_2$ by a cocycle. The three exterior windings force that cocycle to have zero periods if $F$ vanishes on $E$, hence it is a gradient. It follows that the criterion is exactness of $F_1+F_2$ on the open graph.

This is equivalent to exactness of each $F_i$ on open edges of the respective radius-$4R$ box tube, including its boundary. Necessity is restriction. Conversely take an open-graph potential in that tube. On any open path from the boundary to the support, the initial segment, up to just before its first support edge, has constant potential and meets the connected annular system above. Thus every boundary vertex connected to the support has the same potential. Subtract that constant, and set the potential on components avoiding the support identically zero. This leaves zero boundary values, so extension by zero outside works. Add the two extensions.

In particular the **whole conditional joint law** on the good event factors into two kernels depending only on the respective enlarged tubes. Indeed on each side the passing tests form a subspace (fillings may be chosen linearly by a fixed right inverse). Take the uniform law on its annihilator. This defines local kernels even for bad configurations. Fourier uniqueness gives exact equality on good ones.

Finally the two enlarged regions of ordinary FK are asymptotically independent in total variation. Enclose one in a further tube with a linear buffer disjoint from the other. Conditional on its exterior, its law is sandwiched in stochastic order between free and wired laws there. For any target edge bound the difference in these extremal expectations by the wired/free difference in a smaller centered box of linear radius, rounded to a multiple of four, by spatial Markov. By Proposition 1.5 cited above this beats every inverse power of $L$. Monotone coupling and summation over $O(L^3)$ target edges give a uniform total variation bound tending to zero, including after averaging the boundary condition. Applying the local kernels and absorbing the bad event and tilt proves diagonal decoupling. Section 2 concludes the proof. All estimates apply for every sufficiently small fixed $\varepsilon$ before the final limit.

The check verifies the missing-graph dimension formula and primal/dual Fourier test by binary elimination on a small torus. It is independent of the asymptotic percolation inputs.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
