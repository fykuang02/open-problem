# Rare intervals obstruct readable labels even on an inverse-polynomial fraction of states

**PC-4542 · partial result.** [Damböck, #417](https://github.com/OpenRSI-Foundation/physics-commons/issues/417) identified a normalization issue in the question. Arbitrary spectral bits multiplied by $e^{-L}$ already satisfy the literal approximation requirement. For fixed readout resolution the [earlier proof](https://github.com/misterjac/physics-commons-pc4542/blob/7ffeeb71fa7e50c049786fbd275f322b19b3fe13/proof.md) excludes complete labeling in a disordered XX chain with local memory. I strengthen that obstruction in two respects. One may discard eigenstates, and conservation and approximation are required **only inside the selected sector**.

Use open even lengths in the same quadratic chain $H=d\Gamma(h)$ with unit hopping and independent fields uniform on $[-W,W]$, $W>4$. Take $L/2$ particles. Use any number of self-adjoint labels commuting with the sector Hamiltonian. For each label and radius $r$ suppose a spin operator supported on its radius-$r$ interval approximates it after compression to the sector, with norm error at most $Ce^{-r/\xi}$. The center is fixed per label. No action on adjacent number sectors is prescribed. A subset is readable at gap $\gamma$ if every two of its eigenstates differ by at least $\gamma$ in at least one label.

**Theorem.** Almost surely, for any fixed $C,\xi,\gamma>0$ and every $p>0$, every such subset has relative size $o(L^{-p})$ among the $\binom{L}{L/2}$ states. In fact the bound permits a resolution going to zero. With
$$
 D=\left\lfloor\frac{\log L}{1000\log\log L}\right\rfloor,\qquad
 R=\lfloor D/3\rfloor,
$$
one may use $\gamma_L=e^{-R/(4\xi)}$ for all sufficiently large lengths. This concerns uniform constants and norm approximation. It does not exclude random prefactors depending on the center, or labels with arbitrarily fine readout. For the disorder-induced memory and its robustness within the quadratic family I use #417. No stability against arbitrary positive-density interacting perturbations is claimed.

## 1. Many orbitals cannot fit in any one short interval

Write $\varphi_i$ for the one-particle eigenvectors. Almost surely all fixed-number sums are simple at every length: the discriminant is a nonzero polynomial in the fields, as seen by taking large widely separated binary-place fields. Thus every label is diagonal on the entire half-filled sector, including discarded states.

We first verify a coarse finite-volume input. Uniformly in length,
$$
 \mathbb E\sum_i|\varphi_i(x)\varphi_i(y)|\le C_W (2/\sqrt W)^{|x-y|}. \tag{1}
$$
Here is the fractional-moment argument, following the method in [Stolz](https://arxiv.org/abs/1104.2317). For $x<y$, put $a=|\varphi_i(x)|$, $b=|\varphi_i(y)|$. Bound $ab$ by $a^2(b/a)^{1/2}+b^2(a/b)^{1/2}$, interpreting products by continuity. For the first term, the ratio is the modulus of the Green function of the right restriction $[x+1,L]$ from $x+1$ to $y$, evaluated at the eigenvalue. This follows by solving the exterior eigenvector equation. Poles coinciding with full eigenvalues and vanishing interior components have probability zero by independent continuous fields and irreducible tridiagonal recurrence.

Condition on all fields except the one at $x$. Averaging the local spectral measure with weights $a^2$ costs at most $dE/(2W)$ on $[-W-2,W+2]$. Indeed the diagonal resolvent at a nonreal energy has the form $(v_x-\zeta)^{-1}$ with $\operatorname{Im}\zeta>0$ for upper half-plane energy. The integral of its imaginary part over the real field line equals $\pi$; taking the Poisson boundary limit gives the asserted measure domination. The exterior Green function is independent of $v_x$. At each successive left endpoint, elimination produces one diagonal resolvent factor times the next restricted Green function, terminating at $y$. Conditional averaging of each factor to power $1/2$ costs at most $2/\sqrt W$ by integrating $|v-c|^{-1/2}$ against the uniform law. The reverse endpoint handles the other term. This proves (1).

Choose a constant $A$ sufficiently large depending on $W$. By a union bound, Markov and Borel–Cantelli, eventually for every pair at distance at least $A\log L$ the sum in (1) is below $L^{-10}$. Center each eigenvector at a peak, of modulus at least $L^{-1/2}$. Beyond $A\log L$ all its entries are bounded by $L^{-19/2}$. At most $O(\log L)$ peaks lie within $A\log L$ of any given site, since each corresponding orbital has at least half its mass in the doubled interval and the trace of the spatial projection bounds their total mass there.

Call a mode bad if outside **every** radius-$R$ ball its norm is at least $\eta=e^{-R/(4\xi)}$. We claim there are at least $L^{1/2}$ bad modes almost surely eventually. Partition into disjoint windows of length $64D+1$, ignoring leftover sites. Call a window clean if every field has modulus at most $1/(100D)$. Its probability $(100DW)^{-(64D+1)}$ is at least $L^{-1/5}$ eventually. Binomial concentration and Borel–Cantelli give at least $L^{2/3}$ clean windows eventually.

For a clean center $x$ the one-particle wave started there has norm at least $1/4$ on
$$
 D\le |y-x|\le32D
$$
at time $D$, for large $D$. To verify this compare with the infinite clean walk. Its position has second and fourth moments $2D^2$ and $6D^4+2D^2$ by differentiating the Fourier characteristic function $J_0(4D\sin(k/2))$. Thus the probability of distance at least $D$ is at least $1/8$ by the second-moment inequality. Removing distances above $32D$ costs at most $2/32^2$ by the second moment. First set the fields inside the window to zero, at norm cost at most $1/100$ by Duhamel. For the remaining comparison use the hopping expansion in the interaction picture of the diagonal fields. Paths staying inside agree. The norm difference is bounded by $2\sum_{k\ge32D}(2D)^k/k!=o(1)$ by counting paths, also at a physical boundary. This gives the stated margin.

There is consequently a $y$ in that annulus with propagator entry of modulus at least $1/(4\sqrt{64D+1})$. Modes peaking farther than $A\log L$ from $x$ contribute at most $L^{-17/2}$. If every nearer mode were good, each would contribute at most $\eta$: no one radius-$R$ ball can contain both sites. Their total $O(\eta\log L)$ is $o(D^{-1/2})$. Hence each clean center has a bad peak within $A\log L$. A peak can serve only $O(\log L)$ centers, proving the claim.

## 2. A sector-preserving comparison

Take two bad modes $i,j$ and a common spectator configuration $S$ of $L/2-1$ other modes. Fix a label with ball $I$ of radius $R$ and let $f,g$ be the separately normalized restrictions of $\varphi_i,\varphi_j$ to the exterior. The norm-one-or-less operator $T=c^\dagger(f)c(g)$ preserves particle number. Its matrix element between $S+j$ and $S+i$ has modulus
$$
 |\langle \varphi_i,f\rangle\langle g,\varphi_j\rangle|\ge\eta^2.
$$
The restrictions need not be orthogonal. Twirl the local approximant over number rotations. Its sector compression is unchanged. It is now an even fermionic operator on $I$ under Jordan–Wigner, and commutes with $T$ even if the exterior has two components. Both preserve the sector. The matrix element of the label commutator with $T$ therefore proves
$$
 |\lambda_{S+i}-\lambda_{S+j}|\le 2C e^{-R/\xi}/\eta^2=2C e^{-R/(2\xi)}=:\Delta .
$$
The estimate holds for every label and spectator, regardless of whether the states are selected. This avoids subtracting a spectator eigenvalue in a different sector.

## 3. How many states can be retained?

Let $m$ be the number of bad modes. For a uniformly sampled half-filled configuration the count $k$ of occupied bad modes lies in $[m/4,3m/4]$ except with probability at most $2e^{-m/8}$ by sampling without replacement. Fix all good occupations, hence $k$. The remaining choices are the weight-$k$ slice of $m$ bits with swap distance. States at distance $h$ differ by at most $h\Delta$ in each label by a path through this slice. For every fixed integer $q\ge1$, eventually $2q\Delta<\gamma_L$. Therefore radius-$q$ balls around the selected states are disjoint. In a typical slice each contains at least
$$
 \binom kq\binom{m-k}q\ge c_q m^{2q}
$$
configurations. The total readable fraction is at most $2e^{-m/8}+c_q^{-1}m^{-2q}$, or $O_q(L^{-q})$. Take $q>p$. The probability-one input used only the peak and window counts, so it works simultaneously for all fixed locality constants.

For context see [the MBL review](https://arxiv.org/abs/2403.07111). Run `python -I -B check.py` for small-sector matrix elements with disconnected exterior, fixed-weight counting and the clean-walk margin. These checks are independent of the thermodynamic probability bounds.
