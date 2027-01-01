# PC-4354 H19 · Charge peaks whose momentum has order at least 64

Partial result for H19. Use $U=8$, $t=1$, $t'=0$ on periodic square lattices. Let $\rho=7/8$. For any sequence of definite-total-number states with $N_L/L^2\to\rho$ and energy per site tending to the thermodynamic minimum $e(\rho)$, write
$$
 Z_L=L^{-2}\sum_x e^{iq_L x} n_x,\qquad
 J_L=\min\{j\ge1:j q_L=0\pmod {2\pi}\}.
$$
If eventually $J_L\ge64$, the generic charge amplitude satisfies
$$
  2\limsup_L\sqrt{\langle Z_L^\dagger Z_L\rangle}
  \le 0.231062836876 < 0.231064 .
$$
This includes every fixed-total-number ground state sequence at this density. The condition is on the **order** of a character. The momentum can stay far from zero. For example the fundamental mode and any primitive character of an $L$ by $L$ torus have order $L$. The estimate leaves orders 2 through 63 untreated. The [small-momentum result](../contact/README.md) is sharper near the origin. The [H19](https://openrsi.foundation/openrsi-physics/hubbard-2d/H19/) goal of 0.14 remains open.

## Dependencies

We use the local operators and multipliers from [#10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485), [fixed H19L data](https://github.com/wwwbxy123/physics-commons-solutions/tree/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/certs). That issue reports a general ceiling $2(0.11723)$. We do not use its numerical conclusion, its residuals or its contraction code. The programs here expand the operators in individual spin modes, round the factors to define exact new tests, extract a shared operator and bound double occupancies, and enclose the angular error. The [local channel argument](../h19l_review/README.md) justifies site-dependent weights also for sequences approaching minimum energy per site.

The [energy inputs and original references](../contact/INPUTS.md) are the lower bound $e(\rho)\ge-0.813065$ and three trial upper bounds $e(3/4)\le-0.868677209$, $e(\rho)\le-0.731892$, $e(1)\le-0.480223122$. We inherit the #13792 contraction error assumptions, without rebuilding Lean. For any $\mu\in\partial e(\rho)$ the supporting line gives $0.444897672\le\mu\le2.662735024$. Thus the three overlapping endpoint tables cover the field. On a table beginning at $a$ use
$$
 E_0=\min(-0.731892,-0.480223122-a/8)\ \ge e(\rho).
$$

## Operator reduction

Use equations (1) through (5) of the [channel proof](../h19l_review/README.md). At each center take the real part on real polynomials and average over the square group **and exchange of the two spins**. These operations preserve the local total density and Hamiltonian symmetry. Only the average over all centers is translation invariant. In this average one spin occupancy has expectation $7/16+o(1)$ and the energy per site is $8D-8T$, where $D$ is mean double occupancy and $T$ is the real single-spin nearest-neighbor matrix element for one direction. All limits below allow $o(1)$.

Use $N(P,Q)=c_P^\dagger(c_Q^\dagger)^*$ with increasing creation lists. In [monomials.py](monomials.py) each polynomial $O_i$ lowers particle number by one. Fix the extra spin up. Expand all spin-summed arrows and multiply each polynomial by two to clear denominators. The script checks the group character and recomputes each supplied $[H,O_j]$ by the CAR. For a character projection, symmetrization reduces the two averages on the two factors to a single signed average on the second. The four matrices before adding the field have entries
$$
 O_i^\dagger O_j,\quad O_j O_i^\dagger,\quad
 O_i^\dagger[H,O_j],\quad -[H,O_j]O_i^\dagger ,
$$
with that average understood. The last entry has the real expectation of $O_i[H,O_j^\dagger]$. Under $H-\mu N$ add $\mu$ times the first Gram matrix to the third and subtract $\mu$ times the second from the fourth.

[algebra.py](algebra.py) normal orders the two products by moving each remaining creator through the annihilator list, branching at an equal mode into a contraction and a swapped term. It identifies neutral words under the symmetries and adjunction, retaining the sorting signs. Opposite signs at a stabilizer force zero. The routine for permuting a mask counts non-inversions. For a neutral word the two reversal parities cancel. For lists of length $p,p+1$ the correction is $(-1)^p$. The map has scale 16, so its coefficient per group element is $16\cdot 2/(4|G|)=8/|G|$ including both spins. Only symmetric Gram contributions double the upper off-diagonal. The commutator maps retain both orders.

[direct.py](direct.py) uses the input dyadic Gram factors, and defines commutator tests by a factor on mesh $2^{-40}$ and skew entries on mesh $2^{-50}$. Any real factors on this grid give positive semidefinite symmetric parts. The skew part contracts to zero against either real symmetric Gram matrix, so the pure field terms use only the symmetric part. A field segment uses the two endpoint records and their crossed middle record exactly as in section 3 of the channel proof. The same node weights are always used for all three records at each site. Consequently the quadratic Bernstein combination makes the commutator term nonnegative up to vanishing spatial error even when a control record would not by itself have that property.

Each row includes $s_i n_0$ at one of the eight ordered nodes. Coefficients are floored on a mesh of $1/S$, $S=2^{46}$. Each word has norm at most one, so [finish.py](finish.py) pays one mesh unit per coordinate per row.

## Residual estimate

For one field record let $R_i$ be the integer row, $c_i$ its constant. Remove the constants and choose an arbitrary common integer vector $a$ on the remaining coordinates. The stored choices come from the earlier residual computation. A floating-point suggestion for $a$ has no role after the integer is fixed. Apply the following rules to $R_i-c_i-a$ in units of $1/S$.

* For a diagonal word the projection has spectrum in $[0,1]$. A coefficient $v$ costs $(|v|+v)/2$. For $P\ne Q$ the initial and final subspaces of the partial isometry are orthogonal because a mode changes its occupation. Its Hermitian part has norm at most $1/2$, costing $|v|/2$.
* If one list contains both spins at $y$, Cauchy–Schwarz gives $|\omega(N)|\le\sqrt{\omega(D_y)}\le k\omega(D_y)+1/(4k)$. With a double on each side use $(\omega(D_y)+\omega(D_z))/2$. Use the first double in each list and group its displacement by square symmetry. For each orbit take the maximum **total** coefficient of the double occupancy over the eight rows. These maxima, now independent of the node, may be averaged over centers to give multiples of $D$.

[translate.py](translate.py) translates the common term to a representative at the nearest integer center of mass, taking the smallest signed representative among ties and symmetries. This uses only translation invariance of the spatial average. For the resulting coefficients $u$ choose a checked nonnegative integer $g$ near $8S\lambda$. Replace $u_D,u_T$ by $u_D-g,u_T+g$ and charge $g E_0/8$, since $g(D-T)\le g E_0/8$. This is a free choice for each control record. Pay $7u_n/16$ for the one-spin occupation and use the same rules on the remaining common words. For the final total coefficient $h$ of $D$, pay $\max(h,0)\,7/16$ using $0\le D\le7/16$. Divide by $S$ and round upward to trillionths. This gives [outward.json](outward.json). In particular these entries already include both the energy and the filling terms.

Products of 25-bit Gram limbs with at most 400 terms, including the two cross terms, are below $2^{60}$. Each sparse map uses fewer than $8\cdot10^6$ entries bounded by $2^{20}$ before consolidation. Its checked absolute row sum below $2^{29}$ keeps 31-bit limb contractions below $2^{60}$. Larger accumulations use Python integers. Before the residual reductions the row and center absolute sums are separately checked below $2^{58}$, and $g<2^{55}$. Hence the signed 64-bit additions, grouped sums and doubled counts fit. Fractions handle the remaining multiplications and divisions.

## Angular and field enclosures

Take the packet phase in (2) of the channel proof and linearly interpolate between adjacent nodes at $z=\cos(q_L x-\alpha_L)$. This gives the same weights across field records. Drop the positive terms only after Bernstein combination. The charge modulus is bounded by the resulting combination of phase averages of the three interpolants. No extrapolation or optimization over the phase is used.

For a control interpolant with node costs $C_i$ and successive slopes $m_i$, its mean equals $C_0+m_0$ plus the interior slope jumps times the means of $(z-s_i)_+$. The circular hinge mean for $|s|<1$ is
$$
 -s/2+\frac1\pi\left(1+\sum_{i\ge0}
 \frac{\binom{2i}i s^{2i+2}}{4^i(2i+1)(2i+2)}\right).
$$
Differentiate twice and use the binomial series, with value $1/\pi$ and derivative $-1/2$ at zero. Bound the remainder in parentheses after 80 terms by $s^{162}/(1-s^2)$. The rational bounds $3.141592653<\pi<3.141592654$ follow for instance by summing the first ten terms and bounding by the next term in each arctangent of Machin's formula.

By (10) of the [channel proof](../h19l_review/README.md), a discrete hinge mean differs by at most $2/J^2$ for $J\ge64$. Indeed, with $h=\pi/J$ use $h/\sin h-1\le h^2/(6-h^2)$ and $1-h\cot h\le 1-\cos h\le h^2/2$. The two lower-side losses sum to at most $5\pi/(8J^2)$. Charge the error with the absolute slope jump, allowing nonconvex interpolants. For upper control means $a,b,c$, the quadratic maximum on a field segment is the larger endpoint unless $b>\max(a,c)$, when it is $a+(b-a)^2/(2b-a-c)$. The largest rounded upper bound for the modulus is $115531418438/10^{12}$.

## Reproduction

Use a clean scratch copy of this folder and Python with NumPy and SciPy. Set the environment variable H19_SOURCE to the pinned pc-4354-h19 directory containing certs/loc_lo.h19l.xz, certs/loc_pk.h19l.xz and certs/loc_hi.h19l.xz. The reader verifies their three Git blob IDs. No source from the external repository is run. Regenerate **all** intermediate files in order in the same directory.

~~~console
python -B algebra.py lo pk hi
python -B translate.py lo pk hi
python -B direct.py lo pk hi
python -B finish.py
~~~

The [last pass](replay_finish.log) reproduced all 152 rounded costs and the eight field interval ceilings from the three fixed inputs. Running only the last command implicitly trusts intermediate maps and rows. The [independent small checks](../h19l_review/ARROWS.md) address the upstream algebra and commutators. They do not replace the full run or certify the thermodynamic arguments.
