# First-layer seam contraction

We use the width-four, zero-shift, spin-exchanged construction of
[Jiewen Wang, Physics Commons #7031](https://github.com/OpenRSI-Foundation/physics-commons/issues/7031)
with the [v7 variational conventions, §2](https://github.com/wjw12/hubbard-2d-certificates/blob/c6812cb9dd83b0c5e3c5d40c1b7a9d349813a23e/H13-energy-bounds/strips/proof.md).
[base.py](base.py) evaluates the first layer by the following row
contractions. The two-plaquette term uses one matrix product chain
for each directed bond and spin.

## Conventions

A pair of columns has edge sites $A=(T_0,T_1)$ in the upper strip
and $B=(B_0,B_1)$ in the lower strip. The gate $g$ on $AB$ acts in
this order. The first site has the most significant digit. Each
base-four digit is $n_\uparrow+2n_\downarrow$, with doubly occupied
state $c_\uparrow^\dagger c_\downarrow^\dagger|0\rangle$.
An annihilator picks up a minus sign for each occupied earlier mode,
with up before down. Write $P_R$ for fermion parity on a region $R$.
All input density matrices are real, symmetric and even. Gates are
real and even. The lower strip density matrices have already been
spin exchanged, including the minus sign on double occupancy.

For any two pairs $A,B$ define the rearrangement
$$
 \mathcal R(X)_{aa',bb'}=X_{ab,a'b'}.
$$
This gathers entries after the Fock order has been fixed, so
there is no fermionic sign in this rearrangement. Write $X:Y$ for
the entrywise scalar product of two real matrices. For symmetric
$Y$ this equals $\operatorname{Tr}(XY)$.

## A single plaquette and the bonds going inward

Use $E=(E_0,E_1)$ for the upper strip's inward neighbors of $A$ and
$F=(F_0,F_1)$ for the lower strip's inward neighbors of $B$. The two
input plaquette density matrices have site orders
$(E_0,T_0,E_1,T_1)$ and $(B_0,F_0,B_1,F_1)$. Transpose the middle
sites in the ket and in the bra to obtain $\rho_{EA}$ and $\tau_{BF}$.
Each transposition has sign $-1$ if both exchanged sites are odd and
$+1$ otherwise.

Writing $\operatorname{vec}$ in row-major order, set
$$
 \operatorname{vec} R_A(X)=\mathcal R(\rho_{EA})^{\mathsf T}
                    \operatorname{vec} X,\qquad
 \operatorname{vec} R_B(Y)=\mathcal R(\tau_{BF})
                    \operatorname{vec} Y .
$$
Thus $R_A(I)$ and $R_B(I)$ are the two edge marginals. In the order
$E,A,B,F$, an inward directed hop on the upper strip is
$(c_{E_i s}^\dagger P_E)\otimes c_{T_i s}^{AB}$, with the first
field defined on $E$ and the second on $AB$. The lower one is
$((c_{B_i s}^{AB})^\dagger P_{AB})\otimes c_{F_i s}$.
Identities are implicit. The parity strings are on the **right**
of the creator. The gate acts only on $AB$. Since the state is
real, the reverse hop has the same expectation. Hence the local
contribution is
$$
\begin{aligned}
 &(g^{\mathsf T}H_{AB}g):(R_A(I)\otimes R_B(I))\\
 &-2\sum_{i=0}^1\sum_s
 (g^{\mathsf T}c_{T_i s}^{AB}g):
      (R_A(c_{E_i s}^\dagger P_E)\otimes R_B(I))\\
 &-2\sum_{i=0}^1\sum_s
 (g^{\mathsf T}(c_{B_i s}^{AB})^\dagger P_{AB}g):
      (R_A(I)\otimes R_B(c_{F_i s})) .
\end{aligned}
$$
Here $H_{AB}$ has the four internal bonds and the four on-site terms
at $U=8$. The two strip inputs are in a product before the gate.

## Two adjacent plaquettes

Use $C,D$ for the next two pairs, in the same order, with gate $h$.
The edge density matrices $\rho_{AC},\tau_{BD}$ each contain four
consecutive sites of one edge. To change the input order $ACBD$ to
$ABCD$, one crosses $B$ with $C$. Denote basis parities by
$|a|,|b|,\ldots$ in $\{0,1\}$. For a hop from the first site of the
right plaquette to the last site of the same row of the left one,
at fixed spin, put
$$
 L=g^{\mathsf T}(c_\ell^{AB})^\dagger P_{AB}g,\qquad
 R=h^{\mathsf T}c_r^{CD}h.
$$
The bare contraction in the old strip order carries the sign
$(-1)^{|b||c|+|b'||c'|}$. On every nonzero summand, evenness of
$\rho_{AC}$ gives $|a|+|a'|\equiv |c|+|c'|\pmod2$, and oddness
of $L$ gives $|a|+|a'|+|b|+|b'|\equiv1\pmod2$. It follows that
$$
 |b|+|b'|+|c|+|c'|\equiv1\pmod2,\qquad
 |b||c|+|b'||c'|\equiv|b||b'|+|c||c'|\pmod2.
$$
For the second identity the difference modulo two factors as
$(|b|+|c'|)(|b'|+|c|)$, whose two factors have opposite parity.
Thus multiply column $bb'$ of $\mathcal R(L)$ by $(-1)^{|b||b'|}$
to obtain $L'$, and row $cc'$ of $\mathcal R(R)$ by
$(-1)^{|c||c'|}$ to obtain $R'$. Summing the four indices of each
density matrix gives the energy contribution including the reverse hop
$$
 -2 L':\big(\mathcal R(\rho_{AC})\,R'\,
                  \mathcal R(\tau_{BD})^{\mathsf T}\big).
$$
There are four such terms (two rows and two spins) per link. Summing
the one-plaquette and link contributions for starting columns 0 and
2 includes the link to the next cell. This gives $F(U)$ **per
16-site cell**. Subtract $F(I)$ to obtain the first-layer correction.
The bare strip energy and the corrections for stationary windows
are handled separately in [BUDGET.md](BUDGET.md).

## Binary64 evaluation

This section treats the supplied binary64 arrays as exact inputs.
Assume each edge density matrix has Frobenius norm at most
$b=1.00001$ and each gate has operator norm at most $b$. The Frobenius
norm of a gate is then at most $16b$. Errors between input data and
physical density matrices or exactly orthogonal gates are separate.
The parity identities require the parity-forbidden entries to vanish.

Use round-to-nearest binary64 and conventional sums of products
(in any order, possibly with fused multiply-add), without reduced
precision, fast approximate arithmetic or fast matrix multiplication
algorithms such as Strassen's. The code uses NumPy matrix products,
elementwise operations and two successive axis sums for each scalar
product. The integer site matrices, signed permutations and parity
factors are exact. Let $u=2^{-53}$ and
$\gamma_k=ku/(1-ku)$. Distributing products over sums shows that
each exact monomial acquires a product of rounding factors. If the
number of factors per monomial is at most $k$, the absolute error
is bounded by $\gamma_k$ times the expression with all scalar inputs
and coefficients replaced by absolute values. In multiplying two
computed quantities we **add** the two previous counts.

A matrix product with inner dimension 256 costs at most 256 factors,
and a scalar product with two successive length-256 reductions costs
at most $1+255+255=511$. On a local term the gate sandwich costs
$2\cdot256$, and the two inward contractions and tensor product cost
$2\cdot256+1$. On a link the two sandwiches and the two additional
matrix products cost $6\cdot256$. In either case add 511, at most one
scaling by two and fewer than 40 final scalar additions. A common
bound is 2200 factors.

For the absolute-value expression, rearrangements preserve Frobenius
norm. The entrywise absolute values of a local annihilator or a
parity-modified creator have operator norm one, and those of $H_{AB}$
have operator norm at most 40 by the row and column sums (32 on site,
at most eight possible hops). Hence after absolute values a dressed
operator has Frobenius norm at most $(16b)^2$ times its bare absolute
operator norm. Each inward contraction has Frobenius norm at most
$4b$ by Cauchy-Schwarz, using $\|I_{16}\|_F=4$ and
$\|c\|_F=\sqrt8$ on two sites. On a link use submultiplicativity of
the Frobenius norm with the two rearranged density matrices. Thus
the absolute sum over one cell is bounded by
$$
 2\left[(40+2\cdot8)(16b)^2(4b)^2
               +2\cdot4(16b)^4 b^2\right]<1.51\cdot10^6 .
$$

For a conservative underflow allowance, compare the computed array
with the same arithmetic using the same relative factors and omitting
additive errors at most $2^{-1074}$. A length-256 dot product has
additional error at most $512\cdot2^{-1074}$ at fixed inputs, even
for arbitrary summation order. Group operations into layers of matrix
products, tensor products, row or column reductions, scaling and final
summation. There are fewer than 16 successive layers, counting a
matrix product as one. The absolute bounds above also bound each
intermediate entry by $2^{24}$, including relative rounding.
On inputs of magnitude below $2^{25}$, each layer amplifies the
largest input error by less than $2^{40}$, by the triangle inequality
on at most 256 products with two perturbed inputs. Thus induction
bounds the additional error by $16\cdot2^{640}\cdot512\cdot2^{-1074}
<10^{-12}$ and keeps all intermediates within range.

Consequently the absolute error in each $F$ is at most
$1.51\cdot10^6\gamma_{2200}+10^{-12}<3.8\cdot10^{-7}$ per cell.
The subtraction of the two values costs at most
$u(2\cdot1.51\cdot10^6+1)+10^{-12}$ before division by 16.
An allowance of **$5\cdot10^{-8}$ per site** therefore covers
evaluation of $(F(U)-F(I))/16$.
