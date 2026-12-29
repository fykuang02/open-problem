# H5 single-plaquette certificate

Run `python -IBSO verify_cell.py` with Python 3.10 or later. The
[verifier](verify_cell.py) uses only integer arithmetic and the standard
library. Every check runs even under `-O`.

## Statement

Use the internal hopping amplitude as the energy unit. Fix
$U_0=13173519889/5000000000$. Let $H_0$ be the isolated open
$2\times2$ cell Hamiltonian defined below, $N$ its particle number,
and $E_n=\min\operatorname{spec}(H_0|_{N=n})$. Set

$$
 \mu_0=(E_4-E_2)/2,\qquad e_0=E_2-2\mu_0=2E_2-E_4,\qquad
 K=H_0-\mu_0 N-e_0 I .
$$

The kernel of $K$ has an orthonormal basis $g_2,g_4$ of real
vectors with respective spin counts $(1,1),(2,2)$. Each is unique in
its sector up to sign. With $P$ the projection onto this kernel and
$\delta$ the least eigenvalue on its orthogonal complement,

$$
 K\ge\delta(I-P),\qquad 0.01954657<\delta<0.01954658 .
$$

For the H5 normalized local pair annihilator $B$,

$$
 PBP=\beta |g_2\rangle\langle g_4|,\qquad
 1.892170490<|\beta|<1.892170494 .
$$

All interval endpoints here are exact terminating decimals. These are
single-cell statements. They do not require an assumption about order
on the coupled lattice.

## Microscopic operators

The conventions follow `modeRank`, `bondSign`, `fockHamiltonian` and
`plaquettePair` in the [H5 specification](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H05-plaquette-order-to-range/Hubbard.lean).
Write $i=2x+y$ for $x,y\in\{0,1\}$ and use mode $k=2i+\sigma$
for spin $\sigma=0,1$. The occupation mask $m$ has eight bits.
Annihilation at an occupied bit $k$ removes it with sign
$(-1)^{\sum_{l<k}m_l}$, and vanishes on a vacant bit. Creation inserts
a vacant bit with the same sign and vanishes on an occupied bit. When
grouping cells in the full Fock space, the permutation of the ordered
one-particle basis acts on its exterior algebra with the corresponding
fermionic signs. On this reordered space the even operators below
act on a single cell without any parity string on earlier cells.

The ordered edge set $\mathcal E$ consists of the eight pairs $(i,j)$
with bitwise XOR $i\oplus j$ equal to 1 or 2. Let $\eta_{ij}=+1$
for XOR 2 and $-1$ for XOR 1. Thus each internal bond occurs in both
directions. With $n_{i\sigma}=c^\dagger_{i\sigma}c_{i\sigma}$,

$$
 H_0=-\sum_{(i,j)\in\mathcal E,\sigma}c^\dagger_{i\sigma}c_{j\sigma}
       +U_0\sum_i n_{i0}n_{i1},
 \qquad
 R=2\sqrt2 B=\sum_{(i,j)\in\mathcal E}\eta_{ij}
 (c_{i0}c_{j1}-c_{i1}c_{j0}).
$$

The expression for $PBP$ follows from the change $(-1,-1)$ of spin
counts. In particular, $PBP$ commutes with $K$.

## Isolation and full gap test

Set $S=10^{13}$. For each pair of spin counts $a,b$ in
$\{0,\ldots,4\}$, the routine `block` constructs the integer matrix
$h=S H_0|_{(a,b)}$ by applying the rightmost operator first.
The verifier checks symmetry and the partition of all 256 masks.

For an integer threshold $t$, `eliminate` counts eigenvalues of
$h$ below $t$. It uses fraction-free elimination on $h-tI$ in
increasing mask order. Write $D_k$ for its leading minor of size
$k$, with $D_0=1$. After $k$ steps the trailing matrix equals
$D_k$ times the ordinary Schur complement. Indeed, its next pivot
is $D_{k+1}$ by the block determinant formula, and the next update
$(A_{kk}A_{ij}-A_{ik}A_{kj})/D_k$ gives $D_{k+1}$ times the
next Schur complement. All divisions are checked and all pivots
are nonzero. Ordinary symmetric elimination is a congruence to the
diagonal with entries $D_{k+1}/D_k$. The sign changes therefore
count the eigenvalues below the threshold with multiplicity. No
tested threshold is an eigenvalue.

In blocks $(1,1)$ and $(2,2)$ respectively the counts are zero at
the left endpoint and one at the right endpoint of the following
intervals. The full test below rules out competing spin blocks.

| Quantity | Strict lower endpoint | Strict upper endpoint |
| --- | ---: | ---: |
| $S E_2$ | −35483922951465 | −35483922951464 |
| $S E_4$ | −25612745572427 | −25612745572426 |
| $2S\mu_0$ | 9871177379037 | 9871177379039 |
| $S e_0$ | −45355100330504 | −45355100330501 |

For this calculation one may first use the two isolated eigenvalues
as provisional $E_2,E_4$. Denote the last two intervals by
$(m_l,m_h)$ and $(e_l,e_h)$, obtained by interval subtraction.
The following integers $d_n$ give lower bounds $d_n/10^8$ on
all eigenvalues of $K$ at particle number $n$ except the two
specified zero modes.

| $n$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $d_n$ | 453551003 | 204195116 | 154839229 | 1954657 | 20242653 | 166713281 | 329517247 | 698470988 | 1112585499 |

In each of the 25 spin blocks with $n=a+b$ the threshold is

$$
 t_n=e_h+\lceil n m_h/2\rceil+S d_n/10^8
      >S(e_0+n\mu_0+d_n/10^8).
$$

The count is one for each of $(1,1),(2,2)$, where the isolated
eigenvalue is already below this threshold, and zero elsewhere. This
also checks every excitation within the two selected blocks. In each
of $(1,2),(2,1)$ the count is positive at
$e_l+\lfloor 3m_l/2\rfloor+S(d_3+1)/10^8$, which is strictly below
$S(e_0+3\mu_0+(d_3+1)/10^8)$.
Hence the least excitation occurs at charge three and lies strictly
between $d_3/10^8$ and $(d_3+1)/10^8$.

## Pair matrix element

For $n=2,4$ use the corresponding ground spin block and let $t$
be the lower endpoint for $S E_n$. The verifier computes an integer
vector $v_n$ by including a unit right-hand side in the elimination
and multiplying it by the determinant before back substitution.
It checks the identity

$$
 (h-tI)v_n=\det(h-tI)\,e_{\rm mask}
$$

directly, with mask 36 for $n=2$ and 105 for $n=4$.
Set $w_n=v_n/\|v_n\|$. On $g_n^\perp$ in this block,
$h-tI$ exceeds $S d_n/10^8$, since $t<S E_n$.
Choose the sign of $g_n$ so its overlap with $w_n$ is nonnegative.
Then

$$
 \|w_n-g_n\|
 \le 2\|(I-|g_n\rangle\langle g_n|)w_n\|
 \le \frac{2|\det(h-tI)|}{(S d_n/10^8)\|v_n\|}
 <10^{-11}.
$$

The first inequality follows by squaring and the last by integer
comparison. The routine `raw_pair` computes $z=v_2^T R v_4$ exactly.
The square of $|\langle w_2,Bw_4\rangle|$ equals
$z^2/(8\|v_2\|^2\|v_4\|^2)$, which the verifier places between
the squares of $1.892170491$ and $1.892170493$. Each of the
sixteen annihilator products in $R$ has norm at most one, hence
$\|B\|\le16$. Replacing both trial vectors by the ground vectors
changes the amplitude by at most $32\cdot10^{-11}<10^{-9}$, proving
the displayed enclosure for $|\beta|$.

## Independent integer calculation

Run `python -IBSO audit_cell.py` to use the [second verifier](audit_cell.py).
It uses cyclic site order and all up modes before all down modes.
It constructs each hopping matrix by counting occupied orbitals strictly
between the two endpoints in a spin list. It computes the characteristic
polynomial $p$ of $h$ by the Faddeev–LeVerrier recurrence and checks the
zero terminal matrix. The sign variations of $p(t-x)$ give the number
of eigenvalues below $t$. In fact Descartes' rule bounds the positive and
negative root counts above by the two sign variation counts for opposite
arguments. Their sum is at most the degree (each gap of $k$ powers
contributes at most $k$), and all roots are real and nonzero here.
Both bounds must be exact.

For the two lowest rays the program applies the polynomial
$(p(x)-p(t))/(x-t)$ at $x=h$ to basis vectors and tests the actual
residual against the same angular error budget as above. The spin-separated
singlet contraction uses
$R=2\sum_{ij}\eta_{ij}c_{i0}c_{j1}$ on directed internal bonds by
anticommutation. This checks the two-mode signs in a different basis.
Neither verifier reads numerical eigendata or imports the other.
