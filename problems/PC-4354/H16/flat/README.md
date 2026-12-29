# H16 addendum · Flat boundary twists

Feng-Yuan Kuang, Huazhong University of Science and Technology

The [adjacent-sector theorem in #9152](https://github.com/OpenRSI-Foundation/physics-commons/issues/9152) extends to flat $U(2)$ hopping links. The [main proof](../PROOF.md) and [insertion estimates](../INSERTION.md) supply the constants. Here we check the dependence of those arguments on the hopping matrices.

## Statement

Take an even $L\ge10000$, $V=L^2$ and the periodic square lattice with

$$
H(A)=\frac U2\sum_x(n_x-1)^2-t\sum_{\{x,y\}:x\sim y}T_{xy}(A),\qquad
T_{xy}(A)=c_x^\dagger A_{xy}c_y+c_y^\dagger A_{xy}^\dagger c_x,
$$

where $t>0$, $c_x=(c_{x\uparrow},c_{x\downarrow})^{\mathsf T}$ and $A_{yx}=A_{xy}^\dagger\in U(2)$. Require the ordered product around each elementary square to be the identity. Products around the two fundamental cycles may be nontrivial. For example, one may put any two commuting unitaries on the respective positive-direction seams and identity links elsewhere. This includes independent scalar twists.

Let $E_q^A$ be the minimum at $V+q$ particles **over all spins**. For $u=U/t\ge2999/250$ and $1\le q\le V$,

$$
E_q^A-E_{q-1}^A=E_{-q}^A-E_{-(q-1)}^A
\ \ge\ tD(u)\ \ge\ 0.23t+0.474\max(U-12t,0),
$$

where $D(u)=0.23+[F(\max(u,12))-F(12)]/2$ and $F(s)=s+16/(s+5/s+\sqrt{(s+5/s)^2+16})$. By summation all ground states of the uncentered model at $|\mu-U/2|<tD(u)$ have $V$ particles. The result concerns fixed total number. General links can mix the two spin labels, and we make no claim for fixed spin imbalance or nonidentity plaquette products.

## Boundary twists and comparison

Flatness implies that the two cycle holonomies based at the same site commute. Their commutator is the holonomy around the boundary of a cut fundamental square, a product of transported elementary plaquettes, all equal to the identity. Parallel transport on the cut square gives site frames making all interior links trivial. The jumps at opposite sides are the two constant commuting holonomies, up to the convention for cycle orientation. A single global change of spin basis simultaneously diagonalizes both unitaries. Thus each spin species in that basis has an independent boundary phase in each direction. The on-site charge and interaction are unchanged. The bound is uniform in these spin-dependent twists and still minimizes over all spins at fixed total charge.

As pointed out in [the maintainer's comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/9152#issuecomment-8167036070), [#5875](https://github.com/OpenRSI-Foundation/physics-commons/issues/5875) already treats arbitrary scalar hopping phases at $U/t\ge14.7$. For scalar boundary twists the improvement here is the interval $11.996\le U/t<14.7$ on the indicated tori and the adjacent-sector estimate. The flat-link argument does not cover nonzero plaquette flux below $14.7$ or establish a bound at fixed spin imbalance. The hypotheses on $L$ and all constants above are unchanged.

## Proof

**Charge symmetry.** Compose particle-hole conjugation with complex conjugation in the occupation basis. The resulting antiunitary takes $c_{x\alpha}$ to $(-1)^{x_1+x_2}c_{x\alpha}^\dagger$. The two signs on a bond have product $-1$, including across seams. Anticommutation at distinct sites therefore sends $c_x^\dagger A_{xy}c_y$ to $c_y^\dagger A_{xy}^\dagger c_x$. The onsite term is invariant and the charge changes sign.

**Local frames.** Lift an embedded rectangular patch to the square lattice. Starting from a base site, propagate $G_y=G_x A_{xy}$. Plaquettes and immediate reversals generate the loop relations in a filled rectangle, so flatness gives path independence. Choose the frames on the full patch before restricting to any induced subgraph. Extend by identity outside. In the variables $d_x=G_x c_x$ all internal links are $G_x A_{xy}G_y^\dagger=I$. Second quantization implements this change unitarily and preserves every site charge and charge-pattern projection. Each insertion or box can use its own frames.

**Insertion, in units $t=1$.** Enlarge the inserted site or nearest-neighbor dimer by two lattice spacings on every side. The resulting $5\times5$, $6\times5$ or $5\times6$ patch contains the trial hopping terms and every edge incident to an old neighbor of an inserted site. For an old induced graph $R$, write $b_\tau=\sum_{j\in N}d_{j\tau}$ for one such neighbor set. In these frames

$$
[H_R(A),b_\tau]=
\frac u2\sum_{j\in N}(1-2n^{d}_{j\bar\tau})d_{j\tau}
+\sum_{k\in R}|\{j\in N:j\sim k\}|\,d_{k\tau}.
$$

Here $n^d$ denotes occupation in the local frame. The old minimizer satisfies the full eigenvector equation by total-number conservation. In trial matrix elements one moves $H_R(A)-E$ to the bra or ket, leaving just these commutators and their adjoints. In particular $\{b_{x\tau},[H_R(A),b_{y\tau}^\dagger]\}=-rI$ for the dimer, where $r$ counts edges between its two disjoint neighbor sets. The new pair is prepared in the local frame. Its singlet and symmetric doublon-holon contractions impose no spin condition on the old vector.

For $u\ge12$ this gives the inputs of [Bai, Lemmas 4–5](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L107-L227) used in Section 1 of the main proof. The auxiliary linear forms are added algebraically and require no further commutator.

For $11.996\le u\le12$ the same identity gives the collective dimer estimate in [the insertion proof](../INSERTION.md). For the four-neighbor site it gives $[H_R(A)-H_{\rm loc},b_\tau]=0$ with exactly the same collective orbital and $z^2\le20$. The difference also commutes with the adjoint and the new site, hence with the entire quadratic trial operator $Y$. This cancellation avoids any need to commute through the second shell. The five-orbital test therefore applies on its full Fock space, even for a spin-mixed environment. Inserting a maximum matching first leaves all remaining sites at full degree. The dimer slack $0.155-0.151=0.004\ge12-u$ covers both sites. Summation proves (2) of the main proof for the induced twisted energies, since each step compares basis-independent minima.

**Marked path and boxes.** Equations (3)–(5) are scalar. Each hop still changes only the two endpoint charges by opposite units. Compression at a fixed path kills every incident hop. The spectator isometry $J_c$ intertwines all even hops supported off the spectator set, including spin-changing ones. Thus (6)–(9) and the zero extension to the empty background go through with the twisted operators.

In [Bai, Lemma 9, Step 1](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L515-L545) the coefficients of each projected hop or pair deletion sum separately over the boxes containing its bond. They depend only on geometry, charge patterns and scalar weights. Substituting $T_{xy}(A)$ on both sides thus preserves the partition. The exact restricted form in each summand involves only internal bonds of one $3\times3$ box and charge projections. Apply its local frames **before** Step 2. This gives the original real form tensored with identity on spectator modes. The particle-hole reduction, blocked-site compression and spin reduction now apply in the real box. When both endpoints are formal, no exterior path blocks a site, as required by the box certificate. Each summand is consequently positive semidefinite irrespective of the frames chosen for other boxes. The scalar Riccati and final estimates are unchanged, proving the claim.

## Exact checks

Run [verify_flat.py](verify_flat.py) with Python 3.10 or later.

~~~text
python -I -B -S -O verify_flat.py
~~~

The program checks the antiunitary identity on a real basis of complex hopping matrices and all 16 two-site Fock columns. A Gaussian-integer example on an $8\times8$ torus has cycle products $i\sigma_x,\sigma_x$ and noncommuting individual links. The program checks all plaquettes, both cycles, every translate of the four patch shapes and the insertion constants. The small torus tests only the local algebra and geometry. The general result follows from the proof above and uses the [existing insertion and 2,799 box checks](../RESEARCH.md) unchanged.

See the [recorded output](check_output.txt), [work log](log.md) and [research excerpts](trace/session.jsonl). Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
