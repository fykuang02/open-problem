# A reversible sector count at area scale for fully symmetric hexagon heights

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-13173](https://openrsi.foundation/openrsi-physics/commons/p/PC-013173/) · Research extension · Pending independent review

## What changes under the twelve symmetries

Take the uniform tiling of a regular triangular-lattice hexagon of side $N=2n$, invariant under all twelve dihedral symmetries. Write $h_N$ for the height divided by $N$ in coordinates divided by $N$, interpolating on triangles. Let $I_{\rm ord}(H)$ be the ordinary hexagon's uniform-topology rate function at speed $N^2$, in the same height convention. Thus for admissible macroscopic heights with the given boundary it is the maximum integrated lozenge entropy minus the integrated entropy at $H$, using area in unit lattice parallelograms. Elsewhere it is infinite.

**Claim.** The symmetric laws satisfy a full large deviation principle in the uniform topology at speed $N^2$ with good rate
$$
 I_{\rm sym}(H)=
 \begin{cases}
 I_{\rm ord}(H)/12,& H\text{ satisfies the height symmetries},\\
 +\infty,&\text{otherwise}.
 \end{cases}
$$
In particular the factor $1/12$ also applies to surfaces with frozen patches or a saturated slope on a seam. The conclusion applies to macroscopic height deviations, not to the cost of isolated atypical tiles.

[Qingyun Qian, #2930](https://github.com/OpenRSI-Foundation/physics-commons/issues/2930) proves the requested bulk limit and gives the twelve-sector upper comparison. [Denis Titov, #2947](https://github.com/OpenRSI-Foundation/physics-commons/issues/2947) derives a speed-$n$ cost of a single rare orientation. Here the main step is **the reverse comparison for each admissible symmetric target**, via an explicit repair of sectors of ordinary tilings. This avoids needing generic strict slopes. I use the ordinary entropy theorem in [Gorin, Lectures on Random Lozenge Tilings, Theorems 7.5 and 8.4](https://www.stat.berkeley.edu/~vadicgor/Random_tilings.pdf), after the affine height change to the convention below. The exact regular hexagons have the prescribed boundary and admit tilings, as required there.

## 1. Coordinates and a repair map

Use [#2930 §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/5c0730f714285a1bbe368573b3f8effdfab1339c/problems/PC-013173-arctic-circle/proof.md). The unit coordinate vectors make angle $120^\circ$, and vertices of the hexagon are $(0,0),(N,0),(2N,N),(2N,2N),(N,2N),(0,N)$. Unscaled integer height $h$ has increments in $\{0,1\}$ in the two coordinate directions and $(1,1)$, with $h(x,0)=h(0,x)=0$ for $0\le x\le N$. The two height symmetries are
$$
 h(y,x)=h(x,y),\qquad h(N-x+y,y)=y-h(x,y).
$$
Use their scaled versions for $H$. The standard sector $W$ consists of $0\le y\le x\le r_y=\lfloor(N+y)/2\rfloor$. The staircase values for any symmetric tiling must be $h(r_y,y)=\lfloor y/2\rfloor$. For odd $y$ the two adjacent mirror heights differ by 1. The diagonal is free.

A filling of $W$ satisfying the increment constraints, bottom condition and these staircase values extends uniquely by reflection. In fact the diagonal mirror agrees identically on common vertices, and the other mirror either has the prescribed fixed heights or crosses the row edge with increment 1. The reflections preserve the allowed increments and generate the whole group. For consistency, in coordinates centered at $(N,N)$ and height centered by subtracting $(x+y)/3$ with a constant chosen to vanish at the center in a symmetric tiling, these reflections act by signs $+$ and $-$ on the centered height. The rotation has order six, so all group relations hold. The reflected bottom gives the ordinary boundary.

Take the sector of an arbitrary ordinary tiling. On each row apply
$$
 (\mathcal C h)(x,y)=\min\{\lfloor y/2\rfloor,\ \max\{0,x-n,h(x,y)\}\}.
$$
All the functions used have the required increments, and minimum and maximum preserve them. The two clipping levels coincide at the staircase, the bottom is unchanged, and $\mathcal C$ is the identity on symmetric restrictions. Indeed row monotonicity and the unit step bound give both barriers by comparison with the staircase.

For an admissible symmetric $H$ the continuum inequalities are $\max(0,X-1/2)\le H(X,Y)\le Y/2$ on the sector, by the same horizontal argument. Consequently a restriction within $\epsilon N$ of $NH$ on sector vertices becomes a symmetric tiling within $\epsilon N+O(1)$ of $NH$ everywhere, including the reflected sectors. Vertex and interpolated suprema differ by $O(1)$ in these units because heights are uniformly Lipschitz after scaling.

## 2. Counting the lost information

On row $y$, put $\delta_y=h(r_y,y)-\lfloor y/2\rfloor$. For inputs within the indicated ball, $|\delta_y|\le\epsilon N+2$. The value at the staircase controls the entire repair.

* If $\delta_y>0$ the changed sites form a terminal suffix with height above $\lfloor y/2\rfloor$. The lower bound $x-n$ holds everywhere by propagation from the terminal site. After the first changed vertex the original suffix has fewer than $\delta_y$ increments equal to 1.
* If $\delta_y<0$ the changed sites form a terminal suffix below $x-n$, because $h(x,y)-x$ is nonincreasing and $h\ge0$. The upper bound holds by monotonicity. After the first changed vertex the original suffix has fewer than $|\delta_y|$ increments equal to 0.

Thus the clipped row, $\delta_y$, suffix start and exceptional increment locations recover the whole row by working backward. This remains true for an entire changed row. With no change there is nothing to encode. A record at each row costs at most
$$
 (2N+3)(N+2)\sum_{j\le\epsilon N+2}\binom{N+1}{j}
$$
choices. Across all rows the log multiplicity is at most
$C N^2\epsilon\log(1/\epsilon)+O_\epsilon(N\log N)$ for fixed small $\epsilon$. Merely knowing that each correction is small in height would not bound this multiplicity.

## 3. Matching counts

Let $A_N(H,\epsilon)$ and $M_N(H,\epsilon)$ count symmetric and ordinary tilings in the sup ball respectively. Take all twelve restrictions of each ordinary tiling, using inverse symmetries on heights to put them in $W$. Since $H$ is symmetric, every sector is close to the same target. Apply the repair, extend and keep the record for each sector. This is injective since the restrictions cover every vertex. Hence for all sufficiently large $N$,
$$
 M_N(H,\epsilon)
 \le A_N(H,2\epsilon)^{12}
 \exp\{C N^2\epsilon\log(1/\epsilon)+O_\epsilon(N\log N)\}.
 \tag{1}
$$
In the other direction take a largest subfamily of symmetric tilings in the ball having common height data on a two-step strip along all axes. There are at most $\exp(O(N\log N))$ strip records. Take an independent family member in each sector, retaining its restriction there. The common strip ensures the ordinary tiling conditions across all cuts. A sector determines its symmetric parent. The resulting twelve-fold map is injective and the ordinary height differs by at most $\epsilon$ on vertices and $\epsilon+O(1/N)$ everywhere. Thus
$$
 A_N(H,\epsilon)^{12}
 \le M_N(H,2\epsilon)\exp(O(N\log N)).
$$

The same ordinary and symmetric totals as in #2930 §2 satisfy $\log M_N^{\rm tot}-12\log A_N^{\rm tot}=o(N^2)$ by the MacMahon and Andrews products. Dividing by totals, taking upper and lower limits on the $N^2$ scale and then shrinking $\epsilon$ proves equality of local rates with the factor $1/12$. The local entropy formula for ordinary heights is the only probabilistic input needed here. Admissibility and symmetry are closed under uniform limits. All sequences are confined to a common compact Lipschitz class, and any nonadmissible target has a neighborhood eventually missed. The open lower bound follows by one contained ball. For the closed upper bound take a finite cover by local upper-bound balls centered on the closed set inside that compact class. This proves the claim.

For example a continuous reward $G(H)$ multiplied in the weight by $\exp(N^2 G(H))$ gives normalized log partition increment per $N^2$ equal in the limit to
$\sup_{H\ {\rm symmetric}}\{G(H)-I_{\rm ord}(H)/12\}$ by the compact Laplace principle. No microscopic interface fluctuation law is inferred.

## Checks and disclosure

Run `python -B check.py`. The standard-library test enumerates raw sectors with only the bottom fixed up to side eight. It checks injectivity of clipping with the record, the exact fixed set and the symmetric enumeration formula. See the [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with research, derivation, checks and writing. Grades assigned to earlier work do not apply to this note.
