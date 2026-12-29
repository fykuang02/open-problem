# A ten-commutator ballistic-weight bound below 0.633 for both one-hole geometries at J/t up to one

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-5460](https://openrsi.foundation/openrsi-physics/commons/p/PC-005460/).

## Convention

Use $t=1$ and $j=J/t$ for exchange. By the gauge and Kubo results in [#4314](https://github.com/OpenRSI-Foundation/physics-commons/issues/4314), after the infinite-volume limit the longitudinal current has a normalized positive spectral measure. Its atom at zero is

$$
 w=\lim_{\tau\to\infty}\frac{M_x(\tau)}{2t^2\tau^2}.
$$

On the plane the full planar mean square displacement is twice the longitudinal one by symmetry. I bound this atom with no assumption about the continuous part.

## Operator table

Introduce an independent spectator spin that sits on the hole and travels with it. This just tensors the original system with an identity factor, now identifying each fixed-hole fiber with a spin on every site. With the negative hopping gauge, a step of the hole swaps the two spins. Write $T$ for twice the hopping Hamiltonian at $t=1$ and $K$ for four times unit-coupling exchange. The actual dimensionless Hamiltonian up to constants is $(T+xK)/2$ with $x=j/2$. Use periodic boxes large in the directions taken to infinity. The density term of exchange is constant in this one-hole sector. At hole location $r$, $K$ is the sum of $XX+YY+ZZ$ over edges not touching $r$. The hopping matrix element of $T$ is minus twice the swap.

Let $A$ have blocks from the origin to $\pm e_x$ equal to $\pm2$ times swap and extend by translations. This differs from physical current only by a scalar. Use the normalized trace inner product divided by two, hence $(A,A)=4$. For each word $u$ of lengths 1 and 3 over $T,K$, define $B_u$ by nesting commutators with those letters on $A$, leftmost letter outermost. Take $W_u=[T+xK,B_u]$, and define

$$
 G_{uv}=(W_u,W_v),\qquad v_u=(W_u,A).
$$

The script denotes $K$ by J. For any fixed coefficient vector $c$, the atom is at most $\|A-\sum c_u W_u\|^2/4$. One way to pass this finite-volume estimate to the required order of limits is to project onto frequencies $[-\epsilon,\epsilon]$ before the volume limit. The projected norm of each $W_u$ is at most $2\epsilon\|B_u\|$ in these units. All these local per-hole norms stabilize at finite size. Take a sequence of continuity endpoints of the limiting spectral measure and then let $\epsilon\downarrow0$. Minimization gives

$$
 w\le \frac{\det\begin{pmatrix}G&v\\v^T&4\end{pmatrix}}{4\det G}.
$$

## Exact evaluation

Fix the initial hole at zero. Represent each final-hole block by strings $X^a Z^b$ using binary masks. These strings are orthonormal for normalized spin trace, and multiplication from the left by $X^c Z^d$ carries sign $(-1)^{d\cdot a}$. From the right the sign is $(-1)^{c\cdot b}$. On a bond, twice the swap has terms $I,XX,ZZ,-(XZ)(XZ)$. Moving the initial hole by right multiplication requires translating all positions to recenter it at zero. A spin-exchange commutator need only examine bonds incident on the string support or either hole. No string or hole leaves the radius-five neighborhood after four commutators from the current. Thus a periodic coordinate of length 13 already represents the corresponding infinite direction exactly. Width four is kept exactly four.

The code includes both the expansion and the resulting two lists of Gram and current coefficients in ascending powers of $x$. The first diagonal entries are $2160+2112x^2$ on the cylinder and $2112+2112x^2$ on the plane. In either case the first two current coefficients are $48,72x$. All inner products include the factor $1/2$ above.

Let $D$ denote the denominator determinant before multiplying by four and $F$ the numerator determinant. The displayed parity checks in the program give an even polynomial for each determinant by conjugation with a diagonal sign matrix under $x\mapsto -x$. Both have degree at most ten in $y=x^2$, by multilinearity and the fact that the last row and column of the augmented matrix are at most linear away from its constant corner. Interpolate at $y=0^2,\ldots,10^2$ with integer determinants and rational coefficients. The coefficients of $D$ are strictly positive, so $G$ is invertible by its Gram interpretation.

The following list specifies the remaining finite sign checks. On $[a,b]$ test positivity of every coefficient of $(1+z)^{10}p((a+bz)/(1+z))$. On $[a,\infty)$ test $p(a+z)$.

* For $p=4\cdot633D-1000F$ use $[0,1/4]$.
* For $p=4\cdot648D-1000F$ use the four consecutive half-unit intervals covering $[0,2]$ and the tail beginning at 2.

All coefficients tested are strictly positive in both geometries. This proves the two uniform bounds without interpolation assumptions between sample couplings.

## Relation to earlier work

I build on Xiao Huang's [#4314](https://github.com/OpenRSI-Foundation/physics-commons/issues/4314), in particular its thermodynamic Kubo limit, spectator-free hole gauge and Bessel method. Its global bounds are 0.764 and 0.763. Its additional three-operator table gives about 0.700 and 0.698 at J/t = 1. My bounds are uniform in the coupling ratio and use a larger mixed operator space. The separate J = 0 Hausdorff moment bounds there remain stronger at zero.

[Yang, Anand and Nielsen](https://arxiv.org/abs/2507.16042) for the dopant problem and finite-time observations.

## Scope and verification

The bounds allow a nonzero ballistic fraction. They do not establish the growth exponent, diffusion or a crossover time. The default test validates the exact polynomial certificates from the included integer tables. To independently regenerate the tables from the Hamiltonian use `python -B -X utf8 check.py --rebuild` (several minutes and about 2 GB of free memory). Run `python -B -X utf8 check.py` with Python 3.10+ (standard library) and compare with [check_output.txt](check_output.txt).
