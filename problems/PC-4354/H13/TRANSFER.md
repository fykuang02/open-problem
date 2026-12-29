# Contracting a strip in the occupation basis

In the strip of [CANONICAL.md](CANONICAL.md) site $4x+y$ is in
column $x$, at height $y=0,1,2,3$. Order spin up before spin down.
Write $P=\operatorname{diag}(1,-1,-1,1)$ in the order empty, up,
down, double. The local annihilators in [transfer.py](transfer.py)
include the minus sign in removing a down electron from a double.
Full annihilators also include the parity of every earlier site.

## Reading a word

Let $A_p$ be the real matrix of a site with outgoing physical index
$p$, with rows on the left and columns on the right. When the
physical observable at this site is $O$, the forward step on a
left environment $L$ is
$$
 L\longmapsto\sum_{pq} O_{pq} A_p^\top L A_q.
$$
The backward step on $R$ is $\sum_{pq}O_{pq} A_p R A_q^\top$.
These steps are transposes for the entrywise pairing, including
for nonsymmetric operators. The code applies them before meeting
in the middle or simply walks forward. The reference boundary is
an identity on the left, by isometry, and the propagated right
environment just after the rightmost site of the word. When the
word extends into the next cell, the right boundary is supplied by
that cell. Its virtual labels are increased by $14\cdot128$.
There is no extra propagation through a cell beyond the support.

The onsite contribution of a strip is eight times the double
probability. For $i<j$ in the strip, the word for
$c_{is}^\dagger c_{js}$ has $c_s^\dagger P$ at $i$, $P$ in the gap,
and $c_s$ at $j$. The two directions contribute minus twice its
real expectation. The positive displacements are one step in $y$
unless at $y=3$, and one column in $x$ for every site. This gives
$16$ site terms and $12+16$ bonds in the bare cell. The unlinked
product of strips has zero expectation for hopping between strips.

## Four retained sites and a possible external creation operator

For an ordered set $S$ of four sites, write $E_{pq}=|p\rangle
\langle q|$ in its own Fock space, embedded as a fermionic operator
in the full strip. A returned matrix has entries
$$
 D_{pq}=\langle E_{pq}\rangle
 \quad\text{or}\quad
 D_{pq}=\langle c_{ds}^\dagger E_{pq}\rangle
$$
with $d$ an inward neighbor inside the span of $S$ in the second
case. An observable $O$ contracts as $\sum O_{pq}D_{pq}$.
This convention matters for the second matrix, which need not be
symmetric. An entry vanishes unless the spin counts of $p$ minus
those of $q$ are zero or, with the insertion, minus one electron
of spin $s$. The total observable is always even on this support.

Here is a sign derivation for the recursion. For a closed site $j$
let $A_j(p)$ be the parity of retained sites strictly before $j$.
First order the complement before the retained sites. Moving the
complement there contributes on the bra and ket the respective
sign exponents $\sum_j e(r_j)A_j(p)$ and $\sum_j e(s_j)A_j(q)$,
where $r,s$ are the complementary occupation words and $e$ denotes
parity. With a creator present, the odd matrix unit carries the
parity of the entire complement. The creator cancels this string
strictly to the left of $d$, leaving $c_s^\dagger P$ at $d$ and
$P$ to its right. Including the permutation signs gives the rules

* At an ordinary closed site use $P$ to power
  $A_j(p)+A_j(q)+[d<j]$ modulo two. The last summand is absent if
  there is no insertion.
* At the insertion use $c_s^\dagger P^{1+A_d(p)+A_d(q)}$ and a
  further sign $(-1)^{A_d(p)}$. The latter is accumulated at the
  retained sites preceding $d$.
* At each retained site fix the single indicated matrix unit.

For a right-to-left walk the parity of the already traversed suffix
equals the needed prefix at an ordinary closed site because the
whole word is even. At the creator the two parities differ by one.
This gives the extra backward bit in the power in `four`.
Only matching charge differences of virtual blocks can meet.
Every environment for a fixed word has one such difference by the
site charge rule. This permits grouping by a single representative
key and omitting unmatched terms exactly.

## Matrix inventory

Use a reference seam with strip heights 3 and 0 giving its upper
and lower rows. The lower strip has the spin exchange applied, with
a minus sign for a double. An inserted spin there must be exchanged
as well. A cell is four columns wide.

| Key | Retained positions from starting column $r$ |
|---|---|
| up, low | Two columns and the two heights next to the seam, in strip order |
| topE, botE | Four columns on the indicated seam row |
| t, b | Same four columns with an additional creator one step inward, at relative column 1 or 2 and spin 0 or 1 |

The suffix for the first two rows is $r=0,2$. The last row uses
a two-digit suffix for column and spin, computed separately for
both origins $r=0,2$. The count is eight even matrices and sixteen
with one creator. Windows for origin 2 in the four-column case
cross the cell boundary. [ROUNDING.md](ROUNDING.md) bounds all
24 contractions. The exact even matrices are symmetric, so averaging
each with its transpose is contractive in trace norm. The additional
roundoff in this step is below $16\cdot4u\cdot1.0001+10^{-200}$
since the Frobenius norm before averaging is below $1.0001$.
We use a common trace error $8.5\cdot10^{-8}$. No symmetrization
is performed on a creator matrix.
