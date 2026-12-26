# PC-3634 · A resonance dip in the first return and a strong-field freezing bound

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003634/) · [Osborne et al., Eqs. (1)–(3) and Fig. 2](https://arxiv.org/pdf/2403.08858)

**Finite-cylinder result.** With a positive bias in both lattice directions and the vertical flux initially up, the first condensate peak loses its accompanying return near $g^2\eta/\kappa=1.68$–$2$. The entropy stays elevated there. The condensate can still swing strongly, and the two-column systems show a delayed revival whose strength falls sharply on adding a third column at circumference four. By bias 4 the first return is high with much less entropy. At still larger bias the oscillation depth shrinks. We prove that at fixed finite size all three observables approach their frozen initial values uniformly in time as the bias diverges.

### Convention and the first resonant channel

Take $\kappa=1$, $m=0.84$, zero plaquette coupling, equal axial and transverse hopping magnitudes $1/2$ with the vertical sign $(-1)^y$. Write $D=\sum_{x,y}(-1)^{x+y}n_{x,y}$ and $P=\sum E$ over all internal positive links. Up to a scalar the Hamiltonian is

$$
 H=K+mD-hP,\qquad h=g^2\eta/\kappa\ge0,
$$

with $K$ the assisted hopping. The minus sign follows from expanding $(E-\eta)^2$. Here $h$ is the bias **per direction**, with no division by $\sqrt2$.

Use $L$ columns starting at zero, $W$ even with periodic $y$ and open $x$, $N=LW$. Occupy the even sites and set

$$
 E_x(x,y)=(-1)^{x+y}/2,\qquad E_y(x,y)=1/2.
$$

Fix the entering and exiting axial links at the same formula for $x=-1,L-1$. This choice obeys Gauss's law, with the axial divergence alone supplying the staggered charge. The initial vector is denoted $|c\rangle$. An allowed hop from an even site always changes $D$ by $-2$. All $(L-1)W$ axial links are active, half lowering and half raising $P$. The $N/2$ active vertical links all lower $P$. The corresponding diagonal costs are

$$
 -2m+h\quad (\Delta P=-1),\qquad -2m-h\quad (\Delta P=+1).
$$

Thus $h=2m=1.68$ is an exact degeneracy for the first group of single-hop channels. It is a reference scale, with no assumption that a many-body revival extremum occurs at precisely this value.

### Full-sector evolution

Link bits are $E+1/2$. Enumerate each column's incoming, outgoing and ring bits. Its occupation vector is the staggered background plus their discrete divergence. Reject the column unless all occupations are zero or one. For a retained word, a single bit flip whose result also survives enumeration gives precisely one physical hop, since only the two endpoint occupations change in opposite directions. This builds the sparse Hamiltonian on the whole fixed-boundary Gauss sector.

We use $C=1/2+\langle D\rangle/N$, $F=|\langle c|e^{-itH}|c\rangle|^2$ and von Neumann entropy $S$ in nats after column zero. The cut links belong to the left. Given the right boundary, right matter and remaining right links, Gauss's law reconstructs the cut fluxes backwards. Hence different cut flux sectors are orthogonal on both sides. Within a sector the amplitude matrix has left ring bits as rows and remaining interior bits as columns, since all occupations are determined. Pool the eigenvalues of its left Gram matrices to calculate entropy including the flux-sector contribution.

Use time step .025 on $[0,6]$ to identify the first local minimum of $C$ and then its first local maximum at $t_r$. Quantities indexed by $r$ are sampled **together**. The [full output](check_output.txt) also gives the largest fidelity from the first dip through time 6, and the entropy at the condensate minimum.

| $L\times W$ | $h$ | $C_{\min}$ | $t_r$ | $C_r$ | $F_r$ | $S_r/W$ |
|---|---|---|---|---|---|---|
| $2\times4$ | 0 | .6562 | 2.600 | .9343 | .8197 | .2126 |
| | .50 | .5983 | 3.025 | .8280 | .5015 | .4039 |
| | 1.68 | .2677 | 4.750 | .5374 | .0045 | .5509 |
| | 2 | .2817 | 4.675 | .5508 | .0209 | .5458 |
| | 3 | .6032 | 3.200 | .9264 | .7456 | .1799 |
| | 4 | .8008 | 2.300 | .9939 | .9779 | .0259 |
| | 12 | .9841 | .575 | .9984 | .9935 | .0101 |
| $2\times6$ | 0 | .6562 | 2.600 | .9309 | .7406 | .2143 |
| | .50 | .5984 | 3.025 | .8268 | .3558 | .4044 |
| | 1.68 | .2673 | 4.750 | .5386 | .0008 | .5493 |
| | 2 | .2815 | 4.675 | .5502 | .0030 | .5445 |
| | 3 | .6031 | 3.200 | .9265 | .6441 | .1799 |
| | 4 | .8008 | 2.300 | .9939 | .9671 | .0259 |
| | 12 | .9841 | .575 | .9984 | .9902 | .0101 |
| $3\times4$ | 0 | .6412 | 2.500 | .9196 | .6940 | .2139 |
| | .50 | .5911 | 2.850 | .7929 | .2724 | .3938 |
| | 1.68 | .2592 | 4.525 | .6331 | .0187 | .4909 |
| | 2 | .2669 | 4.450 | .6467 | .0060 | .4731 |
| | 3 | .5786 | 3.150 | .9414 | .7410 | .1279 |
| | 4 | .7834 | 2.275 | .9952 | .9773 | .0147 |

The width check is particularly close for local condensate and entropy per cut link. A global overlap has substantial size dependence. Even maximizing $F$ from the dip to time 6 gives only .05670, .01474 and .04373 at $h=1.68$ in the three geometries respectively. At $h=4$ the condensate recovers with a smaller trough-to-peak swing than at zero bias. At $h=12$ that swing falls to about .014 in both two-column systems.

The **later** behavior at resonance merits a separate check. On the .05 grid from 6 through 12 the $h=1.68$ return maxima are .77308, .72958 and .12199. The corresponding zero-bias values are .77550, .65142 and .56010. The late condensate ranges at resonance are .62348, .65380 and .27671, and $S(12)/W$ is .53793, .54159 and .67805. Thus a near-missing first return can coexist with a large later revival on very short cylinders. Width agreement alone would miss the axial sensitivity.

### All-time freezing at fixed finite size

There is a special feature of the chosen charge-proliferated state. Within its $P=P_c$ sector it is the **only** state of maximal $D=N/2$. Indeed maximal $D$ fixes all occupations. Summing Gauss's law over each column determines the axial flux sum at each interface recursively from the left edge, as the transverse divergence cancels. The sum of vertical fluxes must therefore equal its initial maximum, fixing every vertical link. The sitewise law then fixes every axial link from the left edge.

Here is a quantitative proof that the degeneracy of $P$ cannot by itself cause resonant motion at arbitrarily large bias. Let $\Pi$ project to $P_c$, $Q=1-\Pi$ and subtract the diagonal energy of $c$. In the $\Pi,Q$ blocks write the shifted Hamiltonian as

$$
 \begin{pmatrix} A & B\\ B^\dagger & J\end{pmatrix}.
$$

Each hop changes $P$ by one, so $A=m(D-N/2)\Pi$ on $\Pi$. Its unique largest eigenvalue is zero and all others are at most $-2m$. Let $w$ bound $\|K\|+mN$, for example $w=((L-1)W+N)/2+mN$. Then $\|B\|\le w$. Since distinct values of $P$ differ by integers, for $|\lambda|\le m$ one has $\|(J-\lambda)^{-1}\|\le1/g$ when $g=h-w-m>0$. Here $g$ is only a resolvent separation.

Take $h$ large enough that $b=w^2/g<m$. The top eigenvalue of $A-B(J-\lambda)^{-1}B^\dagger$ is continuous on $[-b,b]$ and lies in that interval. It has a fixed point $\lambda$, yielding an eigenvector $\phi$ of the full Hamiltonian by block elimination. Normalize it. The exterior component has norm at most $w/g$, and the component inside $\Pi$ orthogonal to $c$ has norm at most $b/(2m-b)$ by projecting the effective equation. Hence

$$
 1-|\langle c|\phi\rangle|^2\le u=(w/g)^2+[b/(2m-b)]^2 .
$$

For sufficiently large $h$, $u<1/8$. The spectral expansion of the return amplitude gives $F(t)\ge(1-2u)^2$ for **every** time. Since $0\le C\le1$ and $c$ has condensate one, $1-C(t)\le1-F(t)\le4u$. Finally $c$ is a product across the cut, so the largest Schmidt probability is at least $F(t)$. With $d_\ell$ the left Hilbert dimension,

$$
 S(t)\le H_2(4u)+4u\log(d_\ell-1)
$$

where $H_2$ is binary entropy in nats. This proves uniform-in-time freezing at fixed size with $1-F,1-C=O(h^{-2})$ and $S=O(h^{-2}\log h)$. The constants grow with the volume. This estimate does not identify the finite-size crossover near 4 or establish thermodynamic scarring.

### Reproduction and limits

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The calculation uses sparse exponential action, checks norm preservation and verifies the initial channel count and sector uniqueness. The numerical change of behavior is a grid observation at the sizes shown. A long-cylinder bias sweep and a large-volume limit of the delayed revival remain open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
