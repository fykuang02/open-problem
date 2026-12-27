# PC-5703 · An atom at zero excitation energy on the unrearranged degree-six ring

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005703/) · [Angelini et al., graph law in Sec. II A and soft-cluster definitions on p. 4](https://arxiv.org/pdf/2602.03488) · [Erdős–Gallai criterion, Theorem 1](https://web.iitd.ac.in/~atripath/publications/constructive_Erdos-Gallai.pdf)

**Partial result, specific to the unconditioned graph law.** Use simple labelled degree-six graphs on all $N$ ring sites with the specified product of chord weights, with no extra requirement that the graph be connected. For every fixed $\rho>1$ and every fixed finite $H$, with probability at least $1-e^{-cN}$ for all large $N$, there are at least $cN$ independent eight-spin components with exactly two ground states **simultaneously for every uniform field $|h|\le H$**. The constant may be extremely small.

Consequently the one-site constrained excitation energy has an atom at zero, of mass bounded below uniformly in $N$. For sites at ring separation $r$ with $r_0\le r\le N/2$, the probability of a common, exactly degenerate, rigid component is at least $c r^{-2\rho}$. These pairs have a nonzero effective coupling. Their contribution cannot be treated as a finite continuous density at $\Delta E=0$.

This is a background term for tests of the connected soft-cluster law at $M=1$. It is present even at fixed high field, where I also show that connected sets of locally flippable spins have exponentially decaying size tails. The result does not decide the transition or the exponents of the singular large-cluster part. It would not justify rejecting an exponent measured on the giant component or after removing exact ties. Conditioning the graph to be connected or giving the sites independent continuous fields changes the problem.

## 1. Control of long edges without independent occupancy

Use cyclic integer distance $s$ and chord distance $D(s)=N\sin(\pi s/N)/\pi$. A common factor in the distance cancels since each graph has $3N$ edges. Thus $2s/\pi\le D(s)\le s$ and $w_e=D(s_e)^{-\rho}$. Write $Z_N$ for the normalizer. Joining each site to its three nearest neighbors in each direction shows $Z_N\ge3^{-3\rho N}$ for large $N$.

For each $\eta>0$ there exists a fixed $K$ such that the number $M_K$ of edges with $s_e>K$ obeys
$$
 \Pr(M_K>\eta N)\le e^{-N}
$$
for large $N$. For any $t>0$, dropping the degree condition in the numerator gives
$$
 \mathbb E e^{tM_K}
 \le Z_N^{-1}\prod_{i<j}(1+w_{ij} e^{t\mathbf 1_{s_{ij}>K}})
 \le \exp[N(C_\rho+C_\rho e^t K^{1-\rho})].
$$
Choose $t$ first, then $K$, and use Markov. In particular by taking $\eta$ small enough the probability for a specified vertex to meet a long edge can be made less than $1/100$ for all sufficiently large $N$. Indeed use cyclic symmetry and the expected number of such incidences, at most $2\eta N+6N e^{-N}$.

## 2. A positive density of free finite components

Take $\eta=1/1000$ above. Partition the ring into consecutive blocks of a fixed integer size $B\ge\max(100K,100)$, with one possible shorter remainder. Reveal all edges between blocks. Call a vertex available if it has no revealed incident edge. At most $2K$ vertices of each full block can be unavailable due to short edges, and at most $2M_K$ vertices in the whole ring due to long edges. Outside the exceptional event in Section 1 at least half the full blocks therefore have at least $B/2$ available vertices.

Given the revealed edges the remaining graphs in different blocks are independent, weighted by their internal chord factors subject to the required residual degree lists. In a good block select any eight available vertices by a rule depending only on the revealed information. Prescribe a complete graph minus a perfect matching on them, isolated from the rest. This has degree six. The residual list on the remainder is graphical. Indeed the sum is even because an internal completion existed before and we removed 48 stubs. At least seven entries still equal six. In the Erdős–Gallai inequalities for the largest $k$ degrees, $k\ge7$ is automatic from $k(k-1)\ge6k$. For $k\le6$, the right side is at least $k(k-1)+(7-k)k=6k$.

Every possible edge internal to this fixed block has weight in $[B^{-\rho},(\pi/2)^\rho]$. Since at least one completion exists, the conditional probability of this prescription is at least a constant depending only on $B,\rho$ by enumeration of at most $2^{\binom B2}$ graphs. The same argument applies to individual disjoint windows chosen before the graph is sampled, treating their complement as another block.

Choose a balanced vector $\tau$ of four plus and four minus spins on the prescribed component and require $J_{ij}\tau_i\tau_j>8H+1$ on every one of its 24 bonds. This has a fixed positive conditional probability under the independent Gaussian couplings. The two states $\pm\tau$ have equal energy, including their field energy. Every other configuration must break a bond because the component is connected. It loses more than $2(8H+1)$ in bond energy and can gain at most $8H$ from the field. These are therefore exact isolated doublets. Conditional independence across good blocks and the elementary Bernoulli lower-tail bound give the extensive count with exponentially high probability. In particular the total number of ground states is at least $2^{cN}$.

For a site define $\Delta E_i$ as the absolute difference between the two minimum energies with that spin fixed to opposite values. Every site on such a component has $\Delta E_i=0$. The one-site probability assertion follows by averaging the count and using translation invariance.

## 3. A spatially separated pair

Fix two sites separated by $r\ge4B$. Center a length-$B$ block about each. With probability bounded below, both sites are available and both blocks are good after revealing the interblock edges, including all edges to the complement. Each center could be unavailable only via a long edge. For either block the expected number of sites touching long edges is at most $B/100$, so Markov and the deterministic $2K$ boundary allowance suffice for the joint event by a union bound. Force the two isolated eight-vertex components above, including the two specified sites, at bounded probability cost.

In each component delete one prescribed edge and reconnect the two pairs of endpoints across the blocks with two edges. This keeps all degrees fixed, leaves a connected 16-site component and changes the graph weight by a factor at least $c r^{-2\rho}$, since each new edge has length at most $r+2B$. The map has bounded multiplicity. For example the component containing the first site in the output identifies the two groups of eight, and removing its two crossing edges and restoring the original within-group edges recovers the input.

After the graph change impose the analogous Gaussian sign and strength event on the 48 bonds with a balanced pattern on the 16 sites. Its probability is a positive constant independent of $r,N$. As before only the two inverted patterns minimize the component energy, with all other energies strictly larger. The two specified spins are tied to each other: either aligned or antialigned assignments give the two minima, while both assignments of the other parity have strictly higher costs. In the two-spin energy obtained by minimizing all other spins this implies a nonzero effective coupling, since the sums of the aligned and antialigned energies differ. The constrained zero-energy flip changes the whole component. This proves the asserted lower bound for a common soft excitation.

For example the unnormalized sum of squared separations weighted by these common zero-gap probabilities grows at least as $\sum_{r=4B}^{\lfloor N/2\rfloor} c r^{2-2\rho}$, divergent for $\rho\le3/2$. This concerns a raw moment. It is not an identification of the critical correlation length in the long-range model.

## 4. Separation from large connected excitations at high field

For $h>0$, a vertex with $\sum_{j\sim i}|J_{ij}|<h$ is forced positive in every ground state, by the local field. Write $p_h=\Pr(\sum_{j=1}^6 |G_j|\ge h)$ for independent standard normals. Conditional on **any** graph, a specified connected set of $m$ potentially unforced vertices has probability at most $p_h^{m/7}$ of passing all these necessary tests, by extracting an independent vertex set of size at least $m/7$ whose incident bond sets are disjoint. At most $6^{2(m-1)}$ connected sets of size $m$ contain a given root, by encoding a spanning tree traversal. Thus for $36p_h^{1/7}<1$ the rooted component of potentially unforced sites has an exponential size tail. Any connected set of spins changing between two exact ground states lies inside such a component.

This distinguishes a zero-gap atom from proliferation of large exact flips. To estimate a continuous soft density from bins near zero, the atom would have to be separated before dividing by bin width. For a graph ensemble with a connectivity constraint, the component construction does not apply.

Run `python -I -B -X utf8 check.py` for degree, degeneracy and residual-list checks.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
