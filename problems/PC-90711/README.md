# PC-90711 · A logarithmic displacement lower bound at fixed disk density

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090711/). **Partial result.** In the infinite equilibrium dynamics of the question, for every sufficiently small **fixed** positive density, I get constants $c>0,T_0<\infty$ such that
$$
\frac{1}{T}\int_{T/2}^T {\rm MSD}(t)\,dt\ \ge c\log T \qquad (T\ge T_0).
$$
In particular the limsup of MSD divided by $\log t$ is positive. This excludes bounded trapping. It falls short of the proposed superlinear growth and does not prove any of the four milestones in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5689).

I use the equilibrium regular elastic flow specified there ([Alexander](https://doi.org/10.1007/BF01608728), see also [the infinite-system construction](https://escholarship.org/content/qt77b0c501/qt77b0c501.pdf)). The key is a momentum observable that does not jump at hard collisions. Directly weighting each velocity by a smooth spatial cutoff would still give jumps.

## A contact-compatible test

Write $q_i$ for lab positions with 0 the distinguished disk and $x_i=q_i-q_0$. All expectations below are in the Palm ensemble. It is stationary in this moving frame. Indeed send mass from every initial particle to its time-$t$ position weighted by any bounded nonnegative function of the state there seen from it. Equality of mean mass received and sent per unit area, and equilibrium invariance, give the Palm identity.

Take a smooth radial function $u_R$ with $0\le u_R\le1$, equal to one on radius 1, zero outside radius $R$ and
$$
|\nabla u_R(x)|\le C/[(1+|x|)\log R].
$$
For example apply a smooth cutoff to $\log(1+|x|^2)/\log(1+R^2)$ that is one up to $1/4$ and zero from 1 on. Take $R$ large. Conditional on positions, open independent auxiliary edges with smooth probability $p(|q_i-q_j|)$ equal to one up to 1.1 and zero from 2 on. Write $B_i$ for the open component of $i$. Define deterministic coefficients by averaging out these marks,
$$
w_i=\mathbb E_{\rm marks}
\left[{\bf1}_{|B_i|\le M}\frac{1}{|B_i|}\sum_{j\in B_i} u_R(x_j)\right],
\qquad M=\lceil A\log R\rceil .
$$
Interpret the integrand as zero on oversized components. This is smooth and local. One can sum over connected sets of at most $M$ vertices with all boundary edges closed. Only the radius $2(M+1)$ neighborhood is needed, and packing bounds the number of points there. The functions vanish outside $|x_i|\le R+2M$. For any two particles within 1.1 their weights coincide on that whole contact neighborhood.

Let $F=\sum_i w_i v_{i,x}$. Elastic momentum conservation now makes $F$ continuous across impacts. With $D_j$ the **lab** position gradient, its derivative off impacts is
$$
G=\sum_{i,j}v_{i,x}\,v_j\cdot D_j w_i.
$$
For fixed $R,M$ these local tests obey the integrated chain rule on the regular trajectories. In detail, on compact time intervals the tagged path stays in a bounded region. The regular velocity growth bound gives only finitely many possible visitors to a fixed enlarged region over such an interval (equivalently, compare the radial motion to its sublinear growth envelope). The piecewise free collision rule then applies locally. One can also localize to short intervals separated from outside influences by a gap in the near-neighbor graph, as in the regular construction. The smooth support cutoffs give no entry terms. One additional check on local finiteness uses the equilibrium law in the lab frame. For contacts with centers in a fixed bounded region, integrate over a finite time interval the sum over pairs in a slightly enlarged region with separation in $(1,1+\epsilon)$ of the absolute relative radial velocity divided by $\epsilon$. Each isolated nongrazing binary impact in the interior contributes at least one in the lower limit, by the incoming free flight. This works for any finite subset of impacts by taking disjoint incoming pieces for each pair. The expected integral is bounded uniformly in $\epsilon$ by the equilibrium two-point density bound $z^2$, the $O(\epsilon)$ annulus area and the finite mean relative speed. Fatou gives local finiteness of such impacts. Apply this to a countable exhaustion. The property for all compact regions is translation invariant and thus transfers to Palm sampling. This uses the ordinary binary regular dynamics of the question, excluding exceptional simultaneous or grazing impacts. The following square-integrability bounds permit expectation in that identity.

## A divergence estimate with no volume loss

Put $H=\sum_i D_{i,x} w_i$. Conditional Gaussian contraction gives
$$
\mathbb E_v G^2=H^2+\sum_{i,j}|D_j w_i|^2+\sum_{i,j}D_{j,x}w_i\,D_{i,x}w_j .
$$
The trace term $H^2$ could be expensive. In fact
$$
\mathbb E H^2=\mathbb E\sum_{i,j}D_{j,x} w_i\,D_{i,x}w_j.
$$
To prove this, keep the tag mobile. For a translation-covariant local vector field $V$ of compact support relative to the tag, smooth with $V_i=V_j$ at pair contact,
$\mathbb E\sum_i D_i\cdot V_i=0$.
Indeed, use the Campbell formula, summing over possible tags with a smooth compactly supported lab weight $\chi(q_0)$ of integral one. In a large box containing that support plus a buffer exceeding the test range, condition on the exterior. Each particle-count sector has constant density on the allowed positions. Integrate by parts in all coordinates including the tag. Internal hard faces contribute zero by equality of the normal components, and outer faces and exterior contacts see zero field. Multiple-contact intersections have zero face measure. The term involving $\nabla\chi$ integrates to zero by translation invariance. Divide by the intensity. This also explains why freezing the tag before differentiating could give an incorrect boundary term.

Apply the identity first to $V_i=e_x w_i H$ and then to $V_j=e_x\sum_i w_i D_{i,x} w_j$. Both obey the contact rule because equality of two weights holds in an open neighborhood. Mixed second derivatives cancel upon subtraction, giving the claimed trace identity. Thus
$$
\mathbb E G^2\le3\,\mathbb E\sum_{i,j}|D_j w_i|^2 .
$$

## Static estimates

Join **all** pairs at distance at most 2 and denote the size of the resulting component of $i$ by $s_i$. For small enough fixed activity, uniformly over a specified particle at $x$ and the tag at zero, the component has an exponential tail. Here are details to include conditioning. A Gibbs gas with either or both points inserted has a hard exclusion region and factorial densities of order $k$ bounded by $z^k$, by successive insertions. A connected set of $l$ points containing the distinguished center, excluding the other pinned point, has expected count bounded by
$$
l^{l-2}(4\pi z)^{l-1}/(l-1)!
$$
by integrating a spanning tree from its root. This decays exponentially when $4\pi e z<1$. A component of at least $l$ has a connected subset of exactly $l$ containing the root. With two pinned points each component is contained in the union of the two rooted components obtained by ignoring the opposite point during exploration (split a simple path at its last pinned point). A union bound suffices. This proof also applies with just the tag. Consequently, when summing over unpinned $i$, their intensity at $x$ is at most $z$ and under that insertion all polynomial moments of $s_i$ are bounded uniformly, with exponential tails after any fixed polynomial weighting.

We have $\mathbb E F^2=\mathbb E\sum_i w_i^2\le C R^2$ by packing, and $\mathbb E[v_{0,x}F]=\mathbb E w_0\ge c_0>0$ by the event of no neighbor within 2 (probability at least $1-4\pi z$). For the gradient, the following loose bound suffices, writing $s=s_i$:
$$
\sum_j|D_j w_i|^2\le C(1+s)^8 {\bf1}_{|x_i|\le R+2M+2}
\left[\frac{1}{(1+|x_i|)^2\log^2 R}+{\bf1}_{s>M}\right].
$$
Indeed the direct profile derivatives include the tag derivative and have total magnitude at most twice the largest gradient on the component. Each derivative of an edge probability multiplies the conditional difference between fixing it open and closed, by independence. At most $s^2$ edges matter, with bounded derivatives. For $s\le M$ the difference is at most the oscillation on the component, bounded by $2s$ times the largest gradient within $2s$ of $x_i$. This gradient is at most $C(1+2s)/[(1+|x_i|)\log R]$ by the triangle inequality. For $s>M$ use the bound one on the difference. Squaring the sum of magnitudes proves the estimate.

Integration in the plane, plus the tag term, gives
$$
\mathbb E G^2\le C\left(\frac{1}{\log R}+R^2 e^{-c_1 M}\right)\le C'/\log R
$$
for sufficiently large fixed $A$. The auxiliary graph is only a device to construct a smooth test. No independence approximation to disk dynamics has entered.

## Displacement

Let $X(t)=q_{0,x}(t)-q_{0,x}(0)$ and take a nonnegative smooth $\phi$ supported inside $(1/2,1)$ with unit integral. Integrate the derivative of $\phi(t/T)X(t)F(t)$, take equilibrium expectation and move the velocity term to one side. By Cauchy-Schwarz in time and probability,
$$
c_0 \le
\left(\frac1T\int_{T/2}^T\mathbb E X(t)^2\,dt\right)^{1/2}
\left(\|\phi'\|_2\,\|F\|_2/T+\|\phi\|_2\,\|G\|_2\right).
$$
Choosing $R=\sqrt T$ proves the claim. The method leaves the mean-square growth well below the scale needed to test a finite diffusion constant. It does not give a sign or a pointwise asymptotic for the velocity correlation.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
