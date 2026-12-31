# Single-vacancy transport with spectator sites

Fix a square torus of even side $L\ge4$ with $V=L^2$ and the two spin states. Choose phases $u_{xy}=\overline{u_{yx}}$ of modulus one, indexed in the direction of hole motion. Thus a move from an empty $x$ towards a single $y$ moves the electron from $y$ to $x$ with coefficient $u_{xy}$ in the hopping matrix before the overall minus sign. Take any normalized state at electron number $V-h$, $d=h/V\in[0,1]$, with arbitrary spin. All statements about scalar quadratic forms extend to mixtures.

## 1. Positive bond forms

Let $H_x$ be the empty-site projector, $H=\sum_x H_x$, $D$ the double count, so $H=h+D$. Introduce
$$
 b_{x\sigma}=c_{x\sigma}(1-n_{x,-\sigma}),\quad
 T_{xy}=\sum_\sigma b_{x\sigma}^\dagger b_{y\sigma},\quad
 F_{xy}(u)=H_x+H_y-u T_{xy}-\bar u T_{yx}.
$$
Here $T_{xy}$ exchanges the empty site $x$ with the single site $y$ by the physical electron move including its fermionic sign. On the corresponding pair of occupation subspaces $F_{xy}$ measures a squared norm difference with that unitary identification. An empty site with a nonsingle neighbor pays one diagonal unit for this direction. Two empty sites pay two. Other cases contribute zero. In particular every bond form is positive. Put $F=\sum_{\langle xy\rangle} F_{xy}(u_{xy})$, counting each nearest-neighbor bond once.

## 2. A direct sum with one vacancy

The following construction lets the marker walk through all sites, including the positions of spectators, without changing the bond energy. First split the vector by its set $D_0$ of doubles. Inside a fixed such sector with $H\ge1$ also choose a set $S$ of $H-1$ spectator holes disjoint from $D_0$. For each $x\notin S\cup D_0$ take the component with empty set exactly $S\cup\{x\}$. Apply a fixed ordered product, the same for every $x$ in this section, of the operators
$$
 \prod_{s\in S}c^\dagger_{s\uparrow}\ \prod_{z\in D_0}c_{z\downarrow}.
$$
This is an isometry on the specified components. Every spectator now has a single up spin. Write $f_x$ for the resulting vector in the full space of singly occupied sites with just one vacancy at $x$. Set $f_x=0$ on $S\cup D_0$. Use the full spin spaces in subsequent transports. They do not require the dummy spins to remain fixed along the walk.

For any distinct $x,y$ and any phase $u$, with $T_{xy}$ now also denoting the unitary between the one-vacancy spaces, we have
$$
 \langle F_{xy}(u)\rangle
 =\sum_{D_0,S}\|f_y-u T_{xy} f_x\|^2. \tag{1}
$$
The norm terms count each pattern with $x$ empty once when $x$ is marked, and likewise for $y$. For a cross term both endpoints are outside the spectator set. The even hopping commutes with the entire product above, which preserves the inner product. Every allowed exchange has exactly one common choice of the other holes. Sections with no vacancy contribute nothing. In particular a hop into another empty or doubly occupied site gets exactly the required diagonal penalty. There is no additional factorial or sign.

Suppose a word of $m$ marker steps from $x$ to $y$ on the grid transposes the two endpoint labels and restores all others in a puzzle with distinct labels. On the one-vacancy spaces the product of physical moves with link factors set to one is exactly $T_{xy}$. To see the sign, write a basis state as an exterior product in the initial order of the **electron labels**. At each allowed hop the occupied orbital is replaced in its own wedge slot. The sign from contraction cancels that of inserting the new orbital back in this slot. All final orbitals in label order agree with the single direct move. This argument also applies when many spins coincide.

Let $u(P)$ be the product of the scalar link phases along the marker word. Telescope the vector differences along the word, transporting to the terminal space by the remaining unitaries. Cauchy and (1) give
$$
 \langle F_{xy}(u(P))\rangle
 \le m\sum_{e\in P}\langle F_e\rangle . \tag{2}
$$
Multiplicity on the right is essential. A zero section value at a spectator poses no problem. The [straight and diagonal construction](ROUTE.md) and [two-bend construction](COMB.md) both preserve the required transposition.

## 3. A bound from the canonical anticommutators

Choose two disjoint finite endpoint sets in a common grid chart, with weights $p_x\ge0$. Let the sums on the two sets be $a,b>0$, and write $Z=\sum_x p_x^2$. Independently choose $x$ from the first with probability $p_x/a$, $y$ from the second with probability $p_y/b$. Let $\mathcal M$ be an upper bound on the weighted mean of $m_{xy}^2$. Require that the route phase on this cross product has the form $v_x\bar v_y$, with $|v_i|=1$. The phases may depend on the translate and orientation of the chart. Suppose each translation and each square symmetry admits these same weights and route lengths, with the routes moved by that symmetry.

For one chart define $w_i=p_i v_i$ and $\Gamma=+1$ on the first set and $-1$ on the second, zero off their union. The matrix
$$
 K=\frac{w w^\dagger-\Gamma w w^\dagger\Gamma}{4ab}
$$
has cross entries $p_xp_y v_x\bar v_y/(2ab)$ and zero within each set. Thus the hopping part subtracted in $\tfrac12\mathbb E_{x,y} F_{xy}(u(P))$ is $\sum_{ij\sigma}K_{ij} b_{i\sigma}^\dagger b_{j\sigma}$. Discard the negative square in this hopping for an upper bound. For each spin take $B_\sigma=\sum_i\bar w_i b_{i\sigma}$. Then
$$
 \sum_\sigma B_\sigma^\dagger B_\sigma
 \le\sum_\sigma\{B_\sigma,B_\sigma^\dagger\}
 =\sum_i p_i^2(2-n_i).
$$
Indeed the operators on different sites anticommute and the same-spin on-site anticommutator is $1-n_{i,-\sigma}$. The estimate does not require summing opposite-spin cross terms.

Sum the half-weighted forms over all $V$ translations and average over the eight square symmetries. Their diagonal part is $H$. The preceding bound costs at most $V(1+d)Z/(4ab)$ since $\sum_i(2-n_i)=V+h$. For each step on the right of (2), translation counts every bond in its axis exactly once. Averaging the axes yields $\langle F\rangle/2$ per step. The initial half and the factor $m$ in (2) therefore give
$$
 \boxed{\frac{\mathcal M}{4}\,\frac{\langle F\rangle}{V}
 \ \ge\ \frac{\langle H\rangle}{V}-(1+d)\frac{Z}{4ab}
 \ \ge\ d-(1+d)\frac{Z}{4ab}.} \tag{3}
$$
No translation symmetry of the state or of the link field is used. In particular (3) is a finite-volume inequality whenever the chart and its routes embed. At fixed positive limiting $d$ the charts used below have bounded size independent of $L$.

## 4. A supplementary row bound

For any phases and any sequence with $h/V\to d$, one has
$$
 \liminf_{L\to\infty} \frac{\langle F\rangle}{V}
 \ge 4\left(d-\frac{\sin(\pi d)}{\pi}\right)
 \ge \frac83 d^3. \tag{4}
$$
At fixed double set, collect all amplitudes at a given empty set into one vector. Replacing that vector by its norm and taking absolute hopping elements can only increase the expectation of the hopping term with its overall minus sign removed. Allowing the holes access to the double sites enlarges the scalar hard-core space, with the original scalar vector extended by zero. The diagonal stays $4H$. The bound now follows by the [open-row argument, equation E4](../submission/ENDPOINT.md) applied to $H$ particles. In detail, a horizontal cut costs at most $L$ in operator norm. A row with $j$ hard-core particles has maximum open hopping $\sum_{k=1}^j 2\cos(\pi k/(L+1))$ by the increasing-order exterior basis. This equals $(2L/\pi)\sin(\pi j/L)+O(1)$ uniformly. Use concavity across rows and repeat for columns, giving an $O(L)$ total error. The main term is increasing with $H/V\ge h/V$, so the result survives the sector sum. For the last inequality integrate $1-\cos(\pi s)=2\sin^2(\pi s/2)\ge2s^2$ on $[0,d]$.
