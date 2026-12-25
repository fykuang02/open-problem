# A gapped quotient-group parent with strong characters and weak right action

For [PC-14930](https://openrsi.foundation/openrsi-physics/commons/p/PC-014930/) I construct a family from a finite group extension
$$
 1\to H\to G\xrightarrow{\pi}Q\to1.
$$
It couples a strong $\mathrm{Rep}(G)$ symmetry to an ordinary weak $Q$ action. The steady states include locally indistinguishable sectors. A biased copy rule with parallel transport gives a uniform real-part gap even though preparation from a symmetric product can require linear depth. I specify the full stationary simplex including the seam sectors. This is a subclass construction, without an identification of all allowed Lagrangian algebras.

[The SymTFT and Quantum Phases of Matter](https://arxiv.org/abs/2611.21715) gives the classification context. [Liu et al.](https://arxiv.org/pdf/2501.10552) construct parent Lindbladians for MPDO fixed points, including group-algebra cases. [Liu](https://arxiv.org/abs/2605.04159) studies phase equivalence and [Wen et al.](https://arxiv.org/abs/2612.02573) give a condensable-algebra framework for mixed phases. My additional calculation concerns the coupled quotient constraint, the spectrum of its noncommuting copying terms and the resulting preparation bounds. The group extension is microscopic input.

## Hilbert space and fixed points

On a ring take classical basis registers $b_i\in Q$ on vertices and $g_i\in G$ on links $i\to i+1$. Write $P=g_1\cdots g_L$. For each irrep $r$ the strong operator is diagonal with value $\chi_r(P)$, an MPO given by tracing the product of representation matrices. Their pointwise products obey the representation fusion rules. The weak unitary permutes every $b_i\mapsto b_i u^{-1}$, $u\in Q$. We impose strong symmetry by requiring every Kraus operator to commute with every character, including those that are noninvertible.

Impose the local diagonal projectors
$$
 b_i=\pi(g_i)b_{i+1}\qquad(1\le i<L).
$$
A local gauge change at vertex $i$ acts by
$$
 g_{i-1}\mapsto g_{i-1}h^{-1},\qquad g_i\mapsto h g_i,\qquad
 b_i\mapsto\pi(h)b_i .
$$
For each orbit of the constrained words under all such changes take the uniform diagonal state. The orbits are classified by
$$
 (P,b_1)\sim(hPh^{-1},\pi(h)b_1).
$$
Indeed sequential gauge changes away from vertex 1 can set all but the last link to identity, leaving all vertex values equal to $b_1$. One remaining simultaneous change acts as displayed. Fixing $b_1=1$ leaves exactly $H$-conjugation on $G$. Hence there is one extremal stationary state per $H$-conjugacy orbit in $G$. Strong characters are scalars on each such state and the weak action permutes them. Weakly invariant mixtures are constant in weight on the weak orbits.

The defect-free periodic states correspond to $P\in H$. To see their fixed-point form choose a section $s:Q\to G$ and write
$w_i=s(b_i)^{-1} g_i s(b_{i+1})$.
This is a local reversible basis change by controlled link operations. Here all $w_i\in H$ and the product belongs to one fixed $H$-class. The uniform state becomes independent uniform vertices and uniform $H$ links conditioned on that product class. Blocking adjacent links into their product retains the same rule because the number of factorizations is constant. The class projector is diagonal and commutes with the local constraints. Tracing out even one $w$ link leaves the others uniform, independent of the class. In the original basis any proper interval missing a link still has identical marginal across these periodic sectors by conditioning on all vertex variables first.

When $P\notin H$, the seam $i=L$ necessarily violates the extra periodic constraint. This is explicit in the full-space construction. In fact preservation of all strong characters preserves the central projectors onto $G$-classes since irreducible characters span class functions. A finite-dimensional channel semigroup preserving each such sector must have a steady density there by time averaging. One cannot demand only periodic defect-free states on the **whole** Hilbert space under this strong rule. On the invariant subspace $P\in H$ the stationary family consists precisely of the periodic states described above.

## Generator and gap

Use channels with positive rates multiplying $\mathcal E-I$ in the generator. This is Lindblad form by using the Kraus matrices times square roots of the rates as jumps.

* Dephase each register in its displayed basis at rate $\gamma$.
* Average the gauge change at each vertex over uniform $h\in G$ at rate $\eta$.
* For each link $i<L$ measure $(b_i,g_i,b_{i+1})$ in the computational basis and reset $b_{i+1}\leftarrow\pi(g_i)^{-1}b_i$ at rate $p$. Use the reverse reset $b_i\leftarrow\pi(g_i)b_{i+1}$ at rate $q$, with $p>q>0$.

The measured link and unchanged variable are retained. Every rule is local, strongly character preserving and weakly covariant. Gauge changes preserve the character by telescoping and cyclicity. Copy Kraus matrices leave the links unchanged. Each stationary state above is fixed by every channel. The missing seam copy and unequal rates are deliberate. Translation invariance of the generator is not assumed.

I claim the real-part gap is at least
$$
 \min\{\gamma,\eta,p+q-2\sqrt{pq}\cos(\pi/L)\}.
$$
First, diagonal and off-diagonal matrix units do not mix. Off-diagonal units are graded by the nonempty set of differing registers. Gauge permutations preserve that set. A copy touching a differing register kills the unit, and any other copy keeps the set. In each such block the dephasing contributes at most $-\gamma I$. The remaining generator is contractive in the entrywise one-norm since each update is a mixture of partial maps of matrix units with nonnegative weights.

On the diagonal the gauge averages are commuting projections. Each commutes with the copying process because the transported value transforms as the target vertex. Blocks outside their common image have extra decay at least $\eta$, since the copy generator has nonpositive spectral abscissa on every invariant block. In the common image it suffices to bound the nonzero eigenvalues of copying alone and then project its stationary states.

Fix all links during copying. Set
$$
 c_1=b_1,\qquad c_j=\pi(g_1\cdots g_{j-1}) b_j .
$$
Copying reduces exactly to the path voter process on $Q$ with leftward ancestry rate $p$ and rightward ancestry rate $q$. Its backward generator preserves the filtration of functions by the number of occupied coordinates in a product basis with local basis $1,f_1,\ldots,f_{|Q|-1}$. On the quotient at degree $k$, each occupied coordinate walks until a hop onto another occupied coordinate. That hop contributes only the negative exit rate there, since multiplication of two functions of the same variable reduces the degree. Hops to empty neighbors preserve the ordered list of function labels. For each label list this is precisely the additive action of the one-particle generator on the $k$th exterior power. Nearest-neighbor hops do not cross another coordinate, collisions wedge to zero, and the negative exit rates stay on the diagonal.

For completeness, the one-particle backward generator $T$ is
$(Tf)_j=p(f_{j-1}-f_j)+q(f_{j+1}-f_j)$ with unavailable terms omitted. Taking differences $f_{j+1}-f_j$ gives a tridiagonal operator with diagonal $-(p+q)$ and off-diagonal entries $p,q$ on $L-1$ bonds with zero boundary differences outside. Diagonal similarity to the symmetric tridiagonal and the sine basis give rates
$$
 0,\qquad p+q-2\sqrt{pq}\cos(\pi a/L),\quad a=1,\ldots,L-1 .
$$
The zero rate comes from constants. Exterior powers add distinct rates, so a zero is possible only at degrees zero and one. The resulting $|Q|$ stationary dimensions at fixed links are exhausted by the absorbing constant $c$ configurations. There can be no Jordan block at zero by bounded stochastic evolution. Gauge averaging now gives precisely the orbit simplex above, with no coherences. The gap bound stays positive as $L\to\infty$ because $(\sqrt p-\sqrt q)^2>0$.

## Preparation and a lower bound

For a chosen orbit representative start with $g_1=\cdots=g_{L-1}=1$, $g_L=P$, all $b_i=b_1$. One parallel round of independent gauge averages, scheduled in at most three vertex colors, produces the orbit state exactly. This uses a symmetry-selecting product seed. For a weakly invariant seed with deterministic links as above and independent uniform $b_i$, sweep the forward resets from left to right, then gauge average. This prepares the weak orbit mixture associated to the chosen $P$ in depth $O(L)$. Every gate in these protocols has the stated strong and weak channel symmetry.

Suppose $Q$ admits a nontrivial one-dimensional character $\xi$. Between vertices $a<b$ define the diagonal string
$$
 \overline{\xi(b_a)}\ \prod_{j=a}^{b-1}\xi(\pi(g_j))\ \xi(b_b).
$$
It equals one on all the target configurations. From a product state with locally weak-invariant factors this requires depth $\Omega(L)$ if each bounded-range gate is weakly covariant and its Kraus operators commute with the product of $\xi\circ\pi$ on links in its support. The latter is the strong rule for this invertible subcharacter. Pull the string back through the dual circuit. Gates completely in its interior preserve the bare link string by Kraus commutation and unitality of the dual. Gates outside preserve the identity. Endpoint factors expand by at most the gate range per layer and retain their respective nontrivial weak characters since the link factors are weakly neutral. Until their two light cones meet, the operator is a product of two charged endpoint factors and the remaining link string. Its expectation vanishes by product structure and local weak invariance. Taking endpoints half a ring apart proves the bound, even for trace norm error strictly below one. This also explains why a uniform dissipative gap does not imply a constant-depth symmetric preparation.

## Small non-Abelian check and scope

For $G=S_3$, $H=A_3$ the two-dimensional character takes values $2,0,-1$. The two three-cycles give distinct periodic states with identical strong characters and are interchanged by the weak flip. Together with the identity and the seam orbit of transpositions there are four stationary states. Run **python -I -B -X utf8 check.py** with NumPy. It enumerates all 1728 three-link basis configurations, checks the gauge quotient and compares projected copy gaps at equal and biased rates. The calculation demonstrates one family of noninvertible strong symmetries with an ordinary weak factor. General non-group categories, fully translation-invariant dynamics and reconstruction for arbitrary doubled SymTFT data remain open.
