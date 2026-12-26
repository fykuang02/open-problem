# PC-90777 · Uniform exclusion of extreme densities and stripe sectors

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090777/)

**Partial results.** For $6\mid L$, $N=L^2$, write $p$ for particle density and $F_d$ for the number of equal-spin bonds in one of the three unoriented directions $d$. Put $\kappa=16/117$. For every ground sector of the constrained Hamiltonian we obtain

$$
 \frac13+\frac{\kappa}{6}\le p\le\frac23-\frac{\kappa}{6},
 \qquad \min_d F_d/N\ge\kappa/2 .
$$

For finite $v=V/t>2$ the density bound holds with $\kappa_v=\kappa-54/(v/2-1)$ replacing $\kappa$. Although $F_d$ is then not conserved, the ground-state probability of $F_d/N\le\kappa_v/2-s$ is exponentially small in **volume** at fixed $s>0$. These bounds are nontrivial at sufficiently strong coupling. They apply to the normalized ground-space trace and to each ground vector separately.

The comparison state below has both orders with explicit lower bounds. The exclusions for the actual ground state are weaker than either requested long-range order milestone.

### A variational energy gain with both orders

Color by the three phases of $e^{i\mathbf K\cdot\mathbf r}$, calling color 1 the sites $A$ and the others $B,C$. Occupy $A$ fully. The induced graph on $B,C$ is honeycomb, with $N$ edges. On it take positive amplitudes proportional to $z^{|I|/2}$ for every independent set $I$. This is allowed in the zero-field problem over all number sectors. Each triangle contains an occupied $A$ and at least one empty site, so the state lies in the Ising manifold.

Let $T$ denote the sum of the dimensionless hopping terms $b_i^\dagger b_j+b_j^\dagger b_i$. For a honeycomb edge $ij$ the expectation of its term equals $2z$ times the classical probability that both closed neighborhoods are empty, in the independent-set law with weight $z^{|I|}$. Indeed, starting with this empty patch one can put the sole particle at either endpoint and exchange them. Conditioning outside the patch, its partition function is at most

$$
 Z_6=(1+z)^4+2z(1+z)^2.
$$

The first contribution leaves the two centers empty. Occupying one forbids the other and two leaves. Additional exclusions only reduce the bound. The empty configuration always has weight one. Taking $z=1/2$ gives $\langle T\rangle/N\ge 2z/Z_6=\kappa$. Thus the constrained minimum is at most $-\kappa tN$ and the finite-$V$ minimum at most $-VN/4-\kappa tN$.

The occupations of both mobile colors have common mean $u\le z/(1+z)$ by color symmetry and conditioning. The squared Fourier mean bounds $m_z^2$ below by $(1-u)^2/9$. For each mobile site the expectation of $S^x$ is $\sqrt z$ times the probability its closed neighborhood is empty, at least $\sqrt z/(1+z)^4$. Hence the total transverse squared moment in the question gives

$$
 m_{xy}^2\ge \frac{4z}{9(1+z)^8}.
$$

Averages over translations, global number rotations and particle-hole conjugation preserve both squared moments and the energy. This construction supplies only the upper bound on ground energy used next.

### Counting moves

For any configuration call an exchange of opposite neighbors good when no triangle touching either endpoint is monochromatic before or after the exchange. Write $f$ for the number of good moves and $G_\pm$ for the numbers of bonds with both spins up or both spins down. Then, pointwise,

$$
 f\le 2F_d\quad\text{for every }d,\qquad
 f\le 2G_+,\qquad f\le 2G_-.
$$

To prove this, look at one endpoint of a good move. The other five neighbors, in cyclic order avoiding the exchanged partner, must alternate. Otherwise the triangle with two consecutive equal spins fails either before or after. The two ends of this alternating string are the neighbors shared with the partner. Consequently one endpoint has three equal-spin incident bonds, the other has two. Call these types 3 and 2, respectively.

A type 3 site has a perfectly alternating neighbor ring, hence one equal bond per direction and at most one possible partner in each direction. At a type 2 site the cyclic pattern of equality to its center, starting with the chosen partner, is $001010$. The partner is the unique middle zero of the cyclic run of three. There are equal bonds in each direction except the move direction. These statements concern sites participating in good moves.

Let $f_d$ count the moves along $d$. There are at least $f_d$ distinct type 3 centers carrying an equal bond along $d$, and $f-f_d$ distinct type 2 centers also carrying one along $d$. This proves the first inequality by counting ends. Each move uses one plus and one minus endpoint. At each site the number of good moves there is at most its equal-bond degree, proving the other two inequalities.

Within the Ising manifold each move preserves all $F_d$. Indeed flipping the two spins reverses equality on the incident bonds except the central one. In the move direction one of two such bonds is equal, and in the other two directions two of four are equal. Equivalently $F_d/L$ counts equal bonds on each parallel line. To see line independence sum the one-frustration rule on each orientation of the triangles in the strip between adjacent lines. The sums over bridging bonds coincide, so the sums over the two bases agree.

### Ground sectors in the constraint

For a vector with configuration coefficients $\psi_x$, each unordered good edge contributes at most $|\psi_x|^2+|\psi_y|^2$ to $\langle T\rangle$. The good part is bounded by $\langle f\rangle$. In the constraint this is the entire hopping, and the variational result requires $\langle f\rangle\ge\kappa N$ in any ground state. Also $G_++G_-=N$ and $G_+-G_-=3(2p-1)N$ by counting spin incidences. Hence $G_+=(3p-1)N$, $G_-=(2-3p)N$. Applying the move bounds in every simultaneous number and direction sector proves the first claim.

### Bounds uniform in volume at finite coupling

Let $D$ count monochromatic triangles. Each such triangle adds two equal bonds to the triangle count, each bond being counted twice. Thus

$$
 G_++G_-=N+D,\quad G_+=(3p-1)N+D/2,\quad
 H+VN/4=VD/2-tT.
$$

For any normalized vector, the absolute contribution from all bad hopping edges is at most

$$
 2\sqrt{18\langle D\rangle\,3N}.
$$

Orient each unordered bad configuration edge from an endpoint having a defective triangle touching the move. There are at most $18D$ outgoing edges per configuration by choosing a defective triangle, one of its three sites and one of six directions. Incoming degree is at most $3N$. Apply Cauchy-Schwarz to the edge sum. No perturbative projection or gap in the constrained spectrum is assumed.

Write $H'=(H+VN/4)/t$. The preceding estimates give the following quadratic form inequalities by completing the square in $\sqrt{\langle D\rangle}$,

$$
 H'\ \ge\ -2F_d-\frac{54N}{v/2},
 \qquad H'\ \ge\ -2(3p-1)N-\frac{54N}{v/2-1}.
$$

The spin-reversed density inequality follows as well. Here $p$ denotes the diagonal density operator. Comparing to $E'=\min H'\le-\kappa N$ in each minimizing number sector proves the density claim. In particular the estimate does not rely on replacing a mixture by its mean density.

### Exponential tail despite winding changes

Set $q=\kappa_v/2$. Fix $s>0$. For any normalized ground vector $\psi$ let $P_K$ project onto $F_d\le K$ and $w(K)=\|P_K\psi\|^2$. If $K\le(q-s/2)N$, the first form bound implies

$$
 sN w(K)\le
 \langle P_K\psi,(H'-E')P_K\psi\rangle
 =-\langle P_K\psi,H'(1-P_K)\psi\rangle .
$$

Only hopping connects the two sides. Each exchange changes $F_d$ by at most four. Using $2|ab|\le |a|^2+|b|^2$ and maximum degree $3N$ bounds the right side by $3N[w(K+4)-w(K-4)]/2$. Monotonicity yields

$$
 w(K-4)\le (1+2s/3)^{-1}w(K+4).
$$

Starting at $\lfloor(q-s)N\rfloor$ we can iterate at least $\lfloor sN/16\rfloor$ times. Thus the probability that **any** direction violates the lower cutoff is at most $3(1+2s/3)^{-\lfloor sN/16\rfloor}$. The same bound holds for the normalized trace. This is a bound on the distribution of a measured equal-bond count, without assigning an exactly conserved winding to configurations with defects.

### Context and verification

The effective double-hexagon motion is discussed by [Heidarian and Damle](https://arxiv.org/abs/cond-mat/0505257), [Melko et al.](https://arxiv.org/abs/cond-mat/0505258) and [Wang, Pollmann and Vishwanath](https://arxiv.org/abs/0809.1667). These works provide simulation and variational context. The point of the counting argument is to obtain exclusions for actual minimizers, including a finite-coupling probability bound. Configurations well inside the allowed direction and density ranges can still have short-range correlations. This leaves both thermodynamic order parameters of the minimizing trace undetermined.

Run `python -B -I -X utf8 check.py`. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The calculation exhausts the neighbor-ring alternatives and evaluates the independent-set trial on the six-by-six torus using exact integers.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
