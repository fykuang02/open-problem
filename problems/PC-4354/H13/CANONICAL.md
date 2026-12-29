# Certified preparation of the four-column strip

The input is Jiewen Wang's [v7 strip file](https://github.com/wjw12/hubbard-2d-certificates/blob/v7/H13-energy-bounds/strips/w4_m2000.npz)
from [Physics Commons #7031](https://github.com/OpenRSI-Foundation/physics-commons/issues/7031).
The charge-block QR convention, use of an accurate leading matrix product
and fixed-point test follow the ideas in
[Wang's proof](https://github.com/wjw12/hubbard-2d-certificates/blob/v7/H13-energy-bounds/strips/proof.md).
Here we implement the preprocessing in [canonical.py](canonical.py),
use exact polar isometries to define the variational state, and obtain
a lower spectral bound for the virtual density. These estimates feed
the stationary construction in [REPAIR.md](REPAIR.md).

## 1. Interface and mathematical objects

Run from this directory with NumPy installed and the indicated file
available locally.

~~~console
python -B canonical.py /path/to/w4_m2000.npz
~~~

The script reads the bytes once, requires SHA-256
~~~text
c19158870409d5ad299f07f18815d3cfa496ff0a372d8b11e05555ef39e31485
~~~
and loads the same bytes with pickle disabled. Python with optimizations
enabled performs the same tests. The optional threadpoolctl package
is only for limiting BLAS threads.

The return value of `canonical.prepare(path)` is a triple of tensors,
right environments and the two raw gates. Here are the conventions.

* The 16 dictionaries $T[i]$ describe computed site matrices $A_i$
  mapping the bond on the right into the bond on the left times one
  four-state physical index. A key $(l,p,r)$ selects a block with row
  sector $l$ and column sector $r$. The code for $(N,J)$ is $128N+J$,
  where $J=N_\uparrow-N_\downarrow$. The site code
  $p=n_\uparrow+2n_\downarrow$ gives increments $0,129,127,256$.
  Every left and right sector is checked against its adjacent bond,
  with $|J|<64$ and $N+J$ even. The last right label is the periodic
  first label plus $14\cdot128$. The virtual spin counts at the first
  bond run from $-3$ to $4$ for up and $-4$ to $2$ for down.
* Multiplication of the file's integers by the block scales proposes
  the starting arrays. At fixed right label vertically concatenate
  their blocks in file order, compute a reduced QR and change column
  signs to make the diagonal of the triangular factor nonnegative.
  The resulting binary64 entries define $A_i$. Only their certified
  Gram defects matter. Neither the QR nor the decoded file coefficients
  must be exact. There are 2,294 blocks in all, dimension 2,000 on
  every virtual bond, largest sector dimension 222 and largest stack
  height 762, all checked.
* The 17 dictionaries $R[i]$ hold diagonal charge blocks under keys
  $(k,k)$. The last one is the file's boundary matrix $X$ in the shifted
  labels. We use $\rho=X/\operatorname{Tr}X$ as the **exact** right
  boundary with the periodic identification understood. The other
  environments result from backward propagation, so $R[i]$ is just
  before site $i$ and $R[0]$ is after a full backward cell step.
* The array of gates has shape $(2,256,256)$. The gates are returned
  without modification. Their symmetry and distance to orthogonal
  gates must be checked where they are used.

Write $\epsilon=2^{-44}$. Every computed stack satisfies
$\|A_i^\dagger A_i-I\|\le\epsilon$. Since distinct right labels have
orthogonal output supports, this is an operator norm bound on the
whole site. Define $U_i=A_i(A_i^\dagger A_i)^{-1/2}$ in exact
arithmetic. This preserves the tensor charge rule. Singular values give
$$
 \|A_i\|\le\sqrt{1+\epsilon},\qquad
 \|U_i-A_i\|\le\frac{\epsilon}{1+\sqrt{1-\epsilon}} .
$$
Let $\mathcal T_i$ be the transfer $Y\mapsto
\operatorname{Tr}_{\rm site}(U_iYU_i^\dagger)$,
$\rho_{16}=\rho$ and $\rho_i=\mathcal T_i(\rho_{i+1})$. With the full
trace norm the certified conclusions are
$$
 \rho\ge 2^{-28}I,\qquad \max_{0\le i\le16}\|R[i]-\rho_i\|_1
     \le 2\cdot10^{-12},\qquad
 \eta=\|\rho_0-\rho\|_1\le2\cdot10^{-12}.                       \tag{1}
$$
In (1), $R[i]$ means the direct sum of its blocks. In particular the
trace error from all sectors is already included. Other contractions
with the raw site matrices still require their own local polar and
rounding allowances.

## 2. Arithmetic enclosures

We assume real IEEE 754 binary64, round to nearest, gradual underflow,
no reduced-precision products and correctly rounded elementary arithmetic
and square root. Each matrix entry uses ordinary dot products in any
summation order, optionally with fused multiply-add. No fast bilinear
matrix multiplication algorithm is assumed. Write $u=2^{-53}$ and
$\zeta=2^{-300}$. Rounded scalar operations have relative error bounded
by $u$ in the normal range. An additive $2^{-1074}$ per operation suffices
to cover subnormal results.

We give the rounding details to explain the reserves in the script.
Let $P$ denote the stored value of $1.00000001$. For a real binary64
array $C$ with at most 200,000 entries, the routine `_norm`
returns an upper bound on the Frobenius norm from the rounded sum of
squares, its square root, multiplication by $P$ and addition of $\zeta$.
The largest relative error of a summand on its path through the sum
is bounded by $\gamma_{200001}$ where $\gamma_k=ku/(1-ku)$,
less than $2.3\cdot10^{-11}$. Even after taking the square root
and allowing its rounding, the factor $P$ suffices. The combined
additive error in the squared norm is below $2^{-1054}$, whose square
root is below $2^{-527}$. If the computed norm exceeds $2^{-400}$
the relative reserve absorbs this error, and for smaller norms the
addition of $\zeta$ covers it. The script rejects nonfinite norms or
rounded norms of size 128 or larger.

The other positive scalar bound expressions are also inflated by $P$.
To bound their evaluation error one can count up to 10,000 operations
along any path between inflations. In particular the cost accumulator
uses at most 2,294 matrix blocks, even counting the whole strip, and
at most 2,000 output sectors in a layer. Each collected contribution
traverses one new addition per later term. All local products, square
roots of dimensions, and terms combining the accumulated bounds
require fewer than 100 further operations on a path. The relative
error bound $\gamma_{10000}<1.2\cdot10^{-12}$ leaves a reserve well
above the cost of rounding $P$ and the inflated result. In these
scalar estimates a nonzero norm bound is at least $\zeta/2$ and the
smallest products of two such bounds times $u$ are still normal.
The binary64 constant used for $2\cdot10^{-12}$ rounds downward.

### Accurate matrix products

In `_split` let $e$ be the frexp exponent of the maximum entry
magnitude of a nonzero matrix $A$. The script checks that magnitude
in $[2^{-250},8]$. Round entries to the nearest multiple of $2^{e-20}$
by power-of-two scaling and integer rounding. Thus $H$ on this grid
has integer magnitudes at most $2^{20}$. The left scaling is upward,
so is exact even on small inputs. The residual $L=A-H$ is exact by
Sterbenz's lemma whenever $H\ne0$ entrywise, since the magnitudes are
within a factor two and the signs agree. The zero case is immediate.

Split the second factor as $B=X+Y$ in the same manner. For inner
dimension $k\le762$, the leading product $HX$ is exact because
every partial sum of the integer products is bounded in magnitude by
$762\cdot 2^{40}<2^{50}$. The common grid scale for a product is
between $2^{-538}$ and $2^{-32}$, so it costs no precision.
The remaining product $HY+LB$ uses at most $k+1$ roundings per
summand, including the addition of the two dot products. Its error
in Frobenius norm is at most
$$
 \gamma_{k+1}(\|H\|_{\rm F}\|Y\|_{\rm F}
                     +\|L\|_{\rm F}\|B\|_{\rm F})
$$
up to the underflow allowance. For the final addition one may charge
$u/(1-u)$ times the norm of the computed result $Z$. Therefore the
following expression, evaluated with upper norms and inflated by $P$,
bounds $\|Z-AB\|_{\rm F}$:
$$
 2u\left[\|Z\|_{\rm F}+(k+2)(\|H\|_{\rm F}\|Y\|_{\rm F}
                     +\|L\|_{\rm F}\|B\|_{\rm F})\right]+\zeta .
$$
Indeed the two tail products and their two additions use fewer than
$4,000$ elementary roundings per output entry and there are fewer
than $200,001$ entries. The subnormal allowance summed even over
all these operations is less than $2^{-1043}$. The $P$ reserve and
$\zeta$ cover it. Zero input matrices are handled by zero parts.

## 3. Isometry and boundary checks

For each stack the script computes its Gram matrix by the accurate
product. The Frobenius norm of the computed Gram residual plus its
product error bounds the exact operator defect. A passing residual
has diagonal entries of the computed Gram matrix within a factor two
of one, so the diagonal subtraction is exact.

The file's $X$ is checked symmetric with entries bounded in magnitude
by one. Its trace is summed as an exact rational number from the
binary64 entries. For each block the script computes a Cholesky factor
$L$ of the rounded shifted matrix $Y$ obtained by subtracting
$2^{-27}I$ from this block. This factor is merely a witness.
The verified inequality
$$
  \|X_{\rm block}-2^{-27}I-LL^\dagger\|_{\rm F}\le2^{-30}
$$
uses the product error for $LL^\dagger$, the computed residual against
$Y$ and an additional $2^{-40}$. The shift rounding is bounded by
$2u\sqrt{222}$ and the residual subtraction error is at most
$2u$ times the computed residual norm plus the subnormal allowance.
Their sum is below $2^{-40}$ even at the norm cutoff. Thus
$X\ge(2^{-27}-2^{-30})I$, independently of any accuracy guarantee
for Cholesky. The exact trace test gives $|\operatorname{Tr}X-1|
\le2^{-48}$, implying both $\rho\ge2^{-28}I$ and
$\|X-\rho\|_1\le2^{-48}$.

## 4. Propagated trace norm and fixed-point defect

At a site, the direct-sum backward map for the raw matrices adds
$A_{lpr}R[i+1]_{rr} A_{lpr}^\dagger$ into output sector $l$.
A given $l,p$ determines $r$, so at most four blocks are added
into each sector. For a computed term $Z$ with respective product
errors $e,f$ in the two matrix multiplications, the Frobenius
error is at most $f+P e$ since the second factor has operator norm
at most $\sqrt{1+\epsilon}<P$. For each such term the code adds
$8u\|Z\|_{\rm F}$ to allow for at most three additions. The exact
sum is symmetric, so projecting the computed sum to its symmetric
part does not increase the error in Frobenius norm. The code adds
$4u$ times the norm of that rounded symmetric part, plus $\zeta$,
for this operation. All Frobenius errors for a sector of size $m$
are multiplied by $\sqrt m$ to give trace norm bounds and added.
The resulting inflated bound is $\xi_i$ in `_back`. Subnormal
roundings of additions and symmetrizations are covered as for the
products.

The raw backward map has induced trace norm at most $1+\epsilon$
on Hermitian inputs. This follows by decomposing into positive
and negative parts and using the Gram bound. On an exact density
matrix its difference from $\mathcal T_i$ is at most
$$
 (\|A_i\|+1)\|A_i-U_i\|
 \le (1+\sqrt{1+\epsilon})\epsilon/(1+\sqrt{1-\epsilon})
 <1.01\epsilon.
$$
Starting at $r_{16}=2^{-48}$ the script therefore propagates
$$
 r_i=P\big[(1+2\epsilon)r_{i+1}+1.01\epsilon+\xi_i\big]
$$
with the indicated scalar reserves. This bounds
$\|R[i]-\rho_i\|_1$ without any assumption of positivity for
intermediate rounded arrays. For $\eta$ the final test adds
$r_0+2^{-48}$ to the trace norm enclosure of the blockwise
difference between $R[0]$ and $R[16]$ with the periodic shift.
Each difference uses $\sqrt m$ times its upper Frobenius norm.
The relative error of subtracting two supplied entries is covered
by the final $P$ factor, including under cancellation. This proves
(1).

For example, in our run the estimated Gram defect was below
$1.54\cdot10^{-14}$, the largest propagated bound below
$1.25\cdot10^{-12}$ and the final fixed-point bound below
$1.27\cdot10^{-12}$. Only the checked thresholds in (1) and
$\epsilon$ are used here, so a different QR implementation can
produce a different passing witness.
