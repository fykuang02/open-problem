# PC-90714 · A finite-volume limit and a lower time scale for polar order

**Partial result.** For every triple in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090714/) the inner Cesàro limit exists. Above noise width $\pi$ there is even geometric convergence to a unique invariant law for each finite system. Starting from the prescribed law, at all times $t=o(L)$ the mean polarization tends to zero, with a Gaussian-type upper tail in units of $(1+t)/L$. Thus any phase with positive limiting polarization would need at least linear time to develop in expectation. Neither argument determines the sign of the required thermodynamic limit.

The microscopic update is that of [Vicsek et al.](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.75.1226) as specified in the question. See [Ginelli](https://arxiv.org/abs/1511.01451) for the update conventions. [Chen, Lemma 4.2](https://arxiv.org/pdf/1412.0556) studies robust reachability of a narrow cone. The argument here also smooths positions to obtain a minorization. No use is made of a stationary Gibbs density or of the predictions of [Toner and Tu](https://arxiv.org/abs/adap-org/9506001) for a continuum model.

## 1. Compactness at every positive angular width

Let $\nu$ be normalized product Lebesgue measure on positions and angles, and $P$ the transition kernel on labeled states. For any starting state, the density of the first six new heading vectors relative to six independent uniform vectors is at most $(2\pi/\eta)^{6N}$ by conditional densities. Under this dominating reference process the first displacement is prescribed, the next five are independent uniform length-$v$ steps for each particle, and the final angles remain independent. The five-step displacement has a bounded continuous torus density. Its Fourier coefficients are $J_0(2\pi v|k|/L)^5$ for $k\in\mathbb Z^2$, where the circle integral $J_0(z)$ is $O((1+|z|)^{-1/2})$. This estimate follows by excluding arcs of size $z^{-1/2}$ around the two stationary points and integrating by parts once on the complement. The coefficients are absolutely summable in dimension two. Consequently
$$
 P^6(x,dy)\le B_{L,N,v,\eta}\,\nu(dy)
$$
uniformly in $x$. This bound tolerates the discontinuous neighbor rule.

On $L^2(\nu)$, $Q=P^6$ is Hilbert–Schmidt and power bounded, since every $Q^m$ for $m\ge1$ maps the unit ball into functions bounded by $\sqrt B$. Its averages converge in operator norm to the spectral projection at one. Indeed a compact operator has only finitely many eigenvalues outside any disk about zero, the unit-circle eigenvalues are semisimple by power boundedness, and the complementary part with spectral radius below one is geometrically summable. Apply this to $P^j f$, $0\le j<6$, for bounded measurable $f$. One further application of $Q$ upgrades the average to uniform convergence, with error $O_{L,N,v,\eta}(\|f\|_\infty/T)$ including the ends of incomplete blocks. In particular the time average in the question has a limit, even from a deterministic state. The constants need not be uniform in volume.

## 2. High-noise uniqueness

Put $h=\eta/2>\pi/2$. Choose $\pi-h<a<\pi/2$ and $0<b<\min(h-a,h/2)$. Every possible noise arc intersects $[-a,a]$ in length at least $2(h+a-\pi)>0$. With uniformly positive probability all first headings therefore lie there. Any nonempty local sum has direction in the same cone. At all subsequent steps, while the narrower cone is used, every heading has density at least $1/\eta$ throughout $[-b,b]$, including at the first transition into this cone. We can retain a subprobability of independent draws from prescribed subarcs inside it.

Take two disjoint small subarcs about two nonparallel headings. The map taking a pair of angles to their vector displacement sum has nonzero Jacobian there. Each successive two-step displacement thus dominates a fixed positive density on a Euclidean ball of some radius $r>0$. Its $k$-fold convolution is bounded below on a ball of radius $kr/2$ around the corresponding sum center, by continuity and strict positivity in the interior for $k\ge2$. Choose $kr/2>L$. Wrapping this lower bound gives a uniform torus component, irrespective of the starting offset. A final independent heading draw in the narrow cone now supplies a product minorization for the full state, since it is the preceding heading that moves the particle. All costs for the initial two displacements can be conditioned out. Doeblin contraction proves the claim. For the convention moving with the new heading, the final extra displacement is just a translation of a uniform position conditional on that heading. Wrapped Gaussian angular noise supplies an everywhere positive density, so the cone restriction is unnecessary there.

## 3. A spatial moment estimate before order develops

Let $R=1+(1+2v)t$ and $p=N^{-1}+4\pi R^2/L^2$. For $2R<L/2$ and every integer $k\ge1$ with $2ekp\le1/2$,
$$
 \mathbb E_\nu\Phi_{L,t}^{2k}\le 2(2ekp)^k .                           \tag{1}
$$
Here $e$ is Euler's number. For the second moment one even has $\mathbb E_\nu\Phi_{L,t}^2\le p$.

To see locality, compute a tagged heading backwards. Each update requires its position and the headings and positions of agents at distance at most one. The speed bound permits an extra distance $v$ per backward step for where those agents were one step earlier. To exclude every other possible neighbor entirely one must also allow travel from that earlier time back to time zero. Equivalently, delete all agents initially outside the radius-$R$ ball around the tag. Use the **current** radius $R-(1+v)s$. Initially all inside are identical in both systems. If states agree within the current radius at time $s$ in both systems, every particle inside the next radius at time $s+1$ came from at most $v$ farther away, with all its old neighbors inside the preceding radius. The induction works in both directions and the tag stays in the protected region. The proof covers motion by either old or new heading.

Expand the moment using $2k$ independent uniform label draws with replacement, half conjugated. Join two slots when their labels agree or their initial centers are within $2R$. A singleton component makes the expectation vanish. Indeed condition on the sampled labels and their initial positions, then on which other labels lie in its radius-$R$ ball and on the data outside. Inside, rotate the other initial positions about that center by $\pi$ and rotate all headings there including the tag by $\pi$, leaving angular increments unchanged. Equivalently use central inversion on the torus for the isolated subsystem. This preserves the conditional law, reverses that one heading vector and leaves all other queried vectors unchanged. Exact cancellations in local sums have probability zero by the independent continuous angular increments or initial headings.

If there is no singleton, take a spanning tree within each repeated-label group, marking those edges as ties. Connect these groups by proximity edges in a spanning forest of the remaining components. At least $k$ edges result. For a fixed marked forest with $j$ ties and $m-j$ other edges, the ties and distinctness of the resulting groups have probability at most $N^{-j}$. Given such labels the centers are independent, so the remaining forest costs $(4\pi R^2/L^2)^{m-j}$ by successively exposing child centers. Summing over markings and forests bounds the moment by
$$
 \sum_{m=k}^{2k-1}{\binom{2k}{2}\choose m}p^m
 \le \sum_{m=k}^{2k-1}(2ekp)^m .
$$
For $k=1$ use the single edge directly. This proves (1).

For $0<z\le1$, taking $k=\lfloor z^2/(4ep)\rfloor$ when positive yields $\Pr(\Phi_{L,t}\ge z)\le 4\exp[-(\log 2) z^2/(4ep)]$, also valid trivially at smaller $z$. Thus with high probability the maximum over all $0\le t\le t_L$ vanishes whenever $t_L=o(L/\sqrt{\log L})$, by a union bound. The mean of the time average vanishes already for $t_L=o(L)$. At fixed positive target order these estimates prevent size-independent rapid mixing from the disordered state to a highly ordered steady state. They do not allow interchanging the two limits.

Run `python -B -I -X utf8 check.py` with NumPy. [The check](check.py) verifies the deterministic cone restriction for both time conventions, the isolated-vector inversion and the forest counting bound. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
