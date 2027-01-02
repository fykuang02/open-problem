# PC-9719 · Sample-size concentration for the fraction of exceptional half-mass radii

## Credit and extra conclusion

The median question in the [revised formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/3226) already follows from [Fan Yang and Jun Yin, Theorem 1, (2.3)–(2.4)](https://hexagonmath.org/pdf/2612.01988v1#page=4). I take their recent preprint as input, without an independent verification. Their estimate of the expected exceptional fraction, Markov's inequality and a lower bound on nonemptiness suffice for the requested disorder median. The two-sided logarithmic scale is theirs.

Here is a stronger probability statement at the cost of a larger minimum volume and constant radius slack. For the planar nearest-neighbor Gaussian Anderson torus of side $L$, set $M=\lambda^{-2}$ and let $I$ be the given fixed closed regular interval. Write $n_I$ for its eigenvalue count, $N=L^2$, and use periodic sup distance. With the positive constants $\delta,c_-,C_+$ from the source, there exist $B,\alpha>0$ such that for sufficiently large $M$ and **every** $L\ge e^{BM}$, with probability at least $1-\exp(-L^{1/12})$,
$$
 n_I\ge\delta N/2,\qquad
 \frac{\#\{j:E_j\in I,\ r_{1/2}(\psi_j)\notin
 (e^{c_-M}/32,\, 12 e^{C_+M}]\}}{n_I}
 \le e^{-\alpha M}.
$$
Here radii start at one. Fixed changes of metric cost constant factors. In particular at fixed sufficiently weak disorder, for any coupling of the samples over integer $L$, the estimate holds almost surely eventually by summability. A disorder-only Markov estimate does not give this conclusion.

## Inputs and independent squares

Write $r_-=e^{c_-M}$ and $r_+=e^{C_+M}$. On any torus of side $l\ge e^{bM}$ the cited theorem supplies expected count at least $\delta l^2$ and expected count outside $(r_-,r_+]$ at most $A l^2 e^{-aM}$ for states in $I$. On those tori it also gives
$$
 \mathbb E\sum_{E_j\in I}|\psi_j(x)\psi_j(y)|
 \le C M^{3/4}\exp(-c d(x,y)/e^{C_0M}).
$$
This uses simplicity and the total variation assertion. Use the source's radius starting at zero in these inputs, which makes no difference at our thresholds. Choose $0<\alpha<a$ and $B$ so large that $e^{bM},r_+,e^{C_0M},e^{\alpha M}\le L^{1/100}$.

Partition as many sites as possible into disjoint squares of side $l=\lfloor L^{1/2}\rfloor$ in a regular grid, leaving $O(N/l)$ sites. On each square impose periodic hopping with the same site potentials. The squares are independent. Their direct sum plus isolated leftover sites differs from the full Hamiltonian by a matrix of rank $O(N/l)$, since changed rows occur only along seams and on the leftover strips. Interlacing at the two endpoints shows that the sum of square counts in $I$ differs from $n_I$ by at most $O(N/l)$. With failure probability at most $e^{-cL^{0.9}}$ the following both hold.

* The full count satisfies $n_I\ge\delta N/2$, by bounded differences since resampling a site changes the interval count by at most two.
* The sum of exceptional counts on the squares is at most $\delta N e^{-\alpha M}/8$. The expectation is at most $ANe^{-aM}$, and Hoeffding for the independent counts in $[0,l^2]$ gives an exponent at least $cL e^{-2\alpha M}$.

## Pairing isolated eigenvalues

Set $D=\lceil L^{1/4}\rceil$. Markov's inequality applied to the total variation bound, then a union bound over all square pairs of sites at distance at least $D$, gives
$$
 |\psi_j(x)\psi_j(y)|\le \exp(-L^{0.22})
$$
for every such pair and every square state in $I$, except with probability at most $\exp(-L^{0.21})$. Thus each state has norm at most $\exp(-L^{0.20})$ outside distance $D$ of a point of maximum modulus, since that maximum is at least $1/l$. States with a maximum within $3D$ of a seam number at most $O(ND/l)$ by summing their masses in the $4D$ collars and using orthogonality. Discard them. Extending any remaining state $\phi$ by zero, with square eigenvalue $E$, gives
$\|(H-E)\phi\|\le C\exp(-L^{0.20})$
on the full torus because only seam terms survive.

Use $g=\exp(-L^{0.12})$. Except with probability at most $\exp(-L^{0.10})$, no square eigenvalue lies within $2g$ of the endpoints and no two full eigenvalues in the unit enlargement of $I$ are within $4g$. Here is the elementary [Wegner and Minami counting argument](https://arxiv.org/abs/0804.3202). For a matrix on $m$ lattice sites (spatial dimension two), the single-site density is bounded by $K=C/\lambda$. Conditioning away from $x$, the diagonal resolvent as a function of its diagonal potential $v$ is $(v-z_*)^{-1}$ with $\Im z_*>0$ by Schur complementation. Integrating its imaginary part in $v$ gives $\pi$, hence conditional mean diagonal spectral mass of an interval $J$ is at most $K|J|$ by inversion, enlarging slightly at endpoints. Consequently $\mathbb E n_J\le mK|J|$. Deleting row and column $x$ leaves an independent minor with count at least $n_J-1$ by interlacing. Multiply this inequality by the diagonal spectral mass at $x$, condition and sum. Applying the first estimate to the minors yields $\mathbb E n_J(n_J-1)\le m(m-1)K^2|J|^2$. Cover the enlarged interval by $O(1/g)$ overlapping windows of length $10g$ capturing every close pair. The total failure bound is $O(NKg+N^2K^2g)$.

The residual forces a full eigenvalue within $g$ of $E$, hence in $I$. All other full energies are at distance at least $g$. The spectral theorem then shows that, after adjusting phase, the corresponding unit vector differs from the extended $\phi$ by at most $\exp(-L^{0.18})$ in norm. Pairing is injective since distinct square vectors were orthogonal.

## Why half mass survives a small vector error

Merely replacing half by a nearby fraction would leave a gap. Work on the additional event that every potential in absolute value is at most $L$, costing at most $2N e^{-L^2/2}$ for $\lambda\le1$. In a square, if a radius-$r$ ball carries at least $1/3$ of the mass of an eigenvector in $I$, for $1\le r\le 2r_+$, enlarging to radius $5r+5$ adds at least $\exp(-L^{0.04})$ for large $L$.

Here $I$ is in the prescribed bulk range $|E|<4$. With $|V_x|\le L$, the diagonal coefficient of the difference equation has magnitude at most $L+4$ in the adjacency convention. Allowing the three forward and transverse terms still costs at most $L+8$. Indeed start at a site of modulus at least $1/(\sqrt3(2r+1))$ in the ball. Apply the eigenvalue equation one step to the right. At least one of that new site, its right neighbor and its two vertical neighbors has modulus at least the old modulus divided by $L+8$. This increases the horizontal coordinate by at least one and moves vertically by at most one. In at most $2r+1$ steps it exits through or beyond the right edge, remaining inside the enlarged ball. The resulting squared modulus gives the stated lower bound since $r_+\le L^{0.01}$ and the enlargement is far smaller than $l$. The lift here uses periodic square coordinates.

For a retained good square state its half-mass ball of radius $\lceil r_+\rceil$ must intersect the $D$-neighborhood of its maximum. Hence the enlarged ball stays off the seams, with the same geometry in the full torus. Its mass gain exceeds twice the pairing error, so the full radius is at most $12r_+$ for large $M$. Conversely if the paired full state had half its mass in a ball of radius $r\le r_-/32$, the extended state would have at least $1/2-2\exp(-L^{0.18})$ there. Centering at any intersection site, the part in the square fits a periodic square ball of radius $2r$ by the triangle inequality and $l<L/2$. The gain estimate would then give half mass on a square ball of radius $10r+5\le r_-$, a contradiction.

Thus the full exceptional count is at most the square exceptional count plus $O(ND/l+N/l)$. The latter error is $o(N e^{-\alpha M})$. Dividing by the lower count and adding all failure probabilities proves the claim. This argument gives no leading constant, no sharper threshold for the minimum allowed volume and no conclusion for an extremal eigenstate.

## Research record

[PC-9719](https://openrsi.foundation/openrsi-physics/commons/p/PC-009719/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks 150 outward amplitude paths and 75 residual-to-eigenvector estimates on a periodic square. These check deterministic steps only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
