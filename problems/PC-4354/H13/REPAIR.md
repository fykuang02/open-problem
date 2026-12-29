# Exact stationarity and density from a nearly invariant strip boundary

This note gives a variational construction for the strip data of
[Jiewen Wang, #7031](https://github.com/OpenRSI-Foundation/physics-commons/issues/7031)
([strip conventions](https://github.com/wjw12/hubbard-2d-certificates/blob/v7/H13-energy-bounds/strips/proof.md)).
It replaces the finite strip segments and the correction of the mean
particle number. One may use **one cell** per step when a lower
eigenvalue bound on the virtual density is available. A second form
works with no eigenvalue bound, even for rank-deficient densities.
Neither form needs a mixing rate for the transfer operator.

## 1. Input and windows

Use the virtual Hilbert space $\mathcal B$ at a cell boundary and a
physical cell $\mathcal C$ of $n=16$ sites (four columns of width four).
Order sites by column and use the fixed spin order at each site.
Let $V\colon\mathcal B\to\mathcal B\otimes\mathcal C$ be an **exact**
isometry, emitting one cell from right to left. Its output virtual
space is to the left of that cell. The transfer on density matrices is
$T(X)=\operatorname{Tr}_{\mathcal C}VXV^\dagger$. For each spin $s$
the virtual charge $B_s$ and the physical electron count $N_s$ obey
$$
 (B_s\otimes I+I\otimes N_s)V=V(B_s+Q_s I),\qquad Q_s=7.          \tag{1}
$$
For the indicated strip file the virtual labels $(N,J)$ at the
first site have $B_\uparrow=(N+J)/2$ in $[-3,4]$ and
$B_\downarrow=(N-J)/2$ in $[-4,2]$. The label increments over a cell
are $(14,0)$. These facts are directly checkable from the tensor keys.
For general data the needed condition is that the spectral width of
$B_s$ is at most $M\min(Q_s,n-Q_s)$, where $M\ge1$ is chosen below.

Take a positive matrix $\rho$ of trace one commuting with both
charges and suppose
$$
 \|T(\rho)-\rho\|_1\le\eta.
$$
All distances here use the full trace norm. The *reference window*
of one or two consecutive cells starts with $\rho$ at the boundary
immediately to its right, applies the corresponding one or two
isometries, then traces out the remaining virtual space. Windows
need not be marginals of one consistent reference state. In
particular, when computing the expectation of a term supported within
one cell, we use the one-cell window. For a term that straddles a
cell boundary we use the two-cell window. For the second layer
use the entire four-column contraction support to choose a common
window, as in [BUDGET.md](BUDGET.md). This can give a two-cell
reference even for an individual summand on fewer sites.
The estimates below apply to either choice of enclosing window.

## 2. A channel with an exact invariant density

Fix $M$ and write $V_M$ for $M$ successive isometries with the
physical tensor factors in left-to-right order. Set
$$
 \rho'=T^M(\rho),\qquad D_+=(\rho'-\rho)_+,\qquad
 D_-=(\rho-\rho')_+,\qquad d=\operatorname{Tr}D_+=\operatorname{Tr}D_-.
$$
Contractivity of $T$ on Hermitian matrices gives $2d\le M\eta$.
Define
$$
 S=\rho+D_+=\rho'+D_-,\qquad \widehat S=S/(1+d),\qquad
 K=\sqrt\rho\,S^{-1/2},
$$
where the inverse is zero on the kernel. Since $S\ge\rho$,
$K^\dagger K\le I$ and $KSK^\dagger=\rho$. All these virtual
operators commute with both charges. For $d>0$ let $\chi$ be a
physical density on $M$ cells diagonal in the occupation basis.
Use the channel
$$
 \mathcal E(X)=V_M K X K^\dagger V_M^\dagger+
 \operatorname{Tr}[(I-K^\dagger K)X]\,
               (D_-/d)\otimes\chi.                              \tag{2}
$$
Both summands are completely positive, the second being a measurement
followed by preparation. Their traces add to $\operatorname{Tr}X$.
On input $S$ they have traces $1,d$, with virtual marginals
$\rho',D_-$, respectively. Consequently $\widehat S$ is exactly
stationary. If $d=0$, use $\mathcal E(X)=V_M X V_M^\dagger$ directly
and $\widehat S=\rho$.

The first summand at $S$, of trace one, emits mean spin count
$M Q_s+\Delta_s$ by (1), where
$$
 \Delta_s=\operatorname{Tr}B_s(\rho-\rho')
          =\operatorname{Tr}B_s(D_--D_+).
$$
Since each $D_\pm$ has trace $d$, the absolute value is at most
$d$ times the spectral width of $B_s$. Thus for $d>0$ choose
$\chi$ with mean counts $M Q_s-\Delta_s/d$ in $[0,M n]$.
Such a diagonal state exists by independently rounding each mean
between the two adjacent integers and choosing an occupation pattern
with the resulting pair of counts. A site may carry both spins.
Dividing the total mean by $1+d$ gives **exactly** $M Q_s$.
For $d=0$ the same assertion follows directly from (1).

Iterate (2) starting with $\widehat S$ and discard the leftmost
virtual space. The marginals on whole blocks are consistent under
discarding the left block by trace preservation and under discarding
the right block by stationarity. They define a state on the infinite
strip, periodic by $M$ cells. Equation (1) intertwines charge
rotations up to a scalar phase, which cancels in a density matrix.
The measurement and preparation term is also covariant under these
rotations. Thus the state on every interval commutes with both total
spin counts and is even. This argument permits an auxiliary virtual
space carrying charge offsets of either sign. It does not require
the auxiliary channels to be physical number-conserving gates.

In the ordered occupation representation the even algebra of a
contiguous interval acts without a parity string to its left, and
odd expectations vanish. Tracing out the rest therefore gives the
same state on the interval's fermion algebra. For smaller, possibly
disconnected sets inside that interval one must restrict using the
fermionic embedding, including parity signs. The trace-distance
bounds apply to this restriction because every embedded observable
has its original norm. Multiple strips are combined by the even
product state. On a finite union of strip intervals, put each
strip's modes together first, form the tensor product of the even
density matrices, then use a fermionic permutation to the required
order. This gives compatible restrictions, including vanishing
expectations for products odd on an individual strip. All norm
estimates are invariant under that change of basis.

## 3. Disturbance of local windows

Let
$$
 b=\| (I-K)\sqrt S\|_{\rm F}
   =\|\sqrt S-\sqrt\rho\|_{\rm F}.
$$
The equality uses $\operatorname{supp}\rho\subseteq\operatorname{supp} S$.
By operator monotonicity of the square root and $S\ge\rho$,
$\operatorname{Tr}\sqrt S\sqrt\rho\ge\operatorname{Tr}\rho$, so
$b^2\le d$. If $\rho\ge\lambda I$ with $\lambda>0$, the stronger
estimate is
$$
 b\le \frac{d}{2\sqrt\lambda}.                                  \tag{3}
$$
Indeed, with $A=\sqrt S-\sqrt\rho$ one has
$\sqrt S A + A\sqrt\rho=D_+$. Taking the Hilbert-Schmidt inner
product with $A$ gives $2\sqrt\lambda\,\|A\|_{\rm F}^2
\le\|A\|_{\rm F}\|D_+\|_{\rm F}$, and $\|D_+\|_{\rm F}\le d$.
Use $b=0$ when $d=0$.

For any one- or two-cell window contained inside one block, the trace
distance from its reference is at most
$$
                       (M-1)\eta+2d.                           \tag{4}
$$
Indeed the normalized output is a mixture with second weight
$d/(1+d)$. The first branch starts its $M$ isometries at $\rho$.
If $j$ cells of the block are to the right of the window, its input
is $T^j(\rho)$, within $j\eta$ of $\rho$. Discarding left cells costs
nothing.

For two cells across a block boundary, the trace distance is at most
$$
                    (M-1)\eta+3d+2b.                               \tag{5}
$$
To see this, start at the right block with the unnormalized input
$S$. Compare two applications of (2) to the ideal two-block output
from $\rho$ without filters. The right block's second branch costs
$d$ in trace norm, including its subsequent evolution. The first
branch gives a joint density $\Omega$ of trace one on the virtual
space and the right block, with virtual marginal $\rho'$. In the
left block its second-branch weight is at most $d$ since
$\rho'\le S$ and $\operatorname{Tr}[(I-K^\dagger K)S]=d$.
Writing $K$ also for $K\otimes I$, the norm of the remaining
difference before $V_M$ is bounded by
$$
 \|K\Omega K^\dagger-\Omega\|_1
 \le (\|K\sqrt\Omega\|_{\rm F}+\|\sqrt\Omega\|_{\rm F})
                 \|(K-I)\sqrt\Omega\|_{\rm F}
 \le 2b.
$$
The last estimate uses $\rho'\le S$. Normalizing the actual
two-block output costs another $d$. Restricting to the two cells
at the cut leaves the ideal window with input $T^{M-1}(\rho)$.
Changing this to the reference input $\rho$ costs at most
$(M-1)\eta$, proving (5).

Thus $(M-1)\eta+3d$ is a common allowance per strip, with a
surcharge $2b$ only for a window crossing a block boundary.
For $M=1$ one may instead use $2d$ for all single-cell windows and
$3d+d/\sqrt\lambda$ for two-cell windows. When different strips
occur in a local term, their trace distances add by telescoping
the tensor product. A one-strip window of $k$ cells for $M=1$ costs
at most $(k+1)d+2(k-1)b$. For this extension telescope
the difference of joint outputs by applying the actual channel
to the right blocks first, replacing the current block's channel,
and applying ideal isometries on its left. In the first (rightmost)
block the actual output from $S$ differs from the ideal one from
$\rho$ by $d$. Every subsequent replacement acts on the **actual**
joint input whose virtual marginal is exactly $S$, so the bound
above becomes $d+(1+\sqrt{1+d})b$. The first term accounts for
the second branch, and the two factors in the filter estimate
now have norms $1$ and $\sqrt{1+d}$. Add $d$ for normalizing and
divide the whole estimate by $1+d$. Since
$(1+\sqrt{1+d})/(1+d)\le 2$, the stated bound follows.

## 4. A per-site allowance for aligned seam gates

For the original aligned four-column cells (zero shift), use disjoint
two-by-two gates across strips on the two successive pairs of
columns in each cell. Spin exchange and the gates preserve the
required mean counts. After conjugation, each Hamiltonian term has
support within at most two strips. All terms are contained in a
single cell per strip except horizontal hopping across a four-column
boundary. This support count applies to the **actual dressed**
Hamiltonian. If the reference computation first adds the full
undressed strip energy then subtracts its edge contributions, use
identical reference windows for cancelling terms.

The on-site operator $8n_\uparrow n_\downarrow$ can be centered by
subtracting $4I$ when comparing normalized states. Each hopping
operator summed over spin has norm at most two. The sum of centered
norms per site is therefore at most eight, and multiplication by
the number of strips costs at most another factor two. On a block
boundary the four horizontal hoppings involve at most six strip
windows in total, since the two middle rows each involve just one
strip and the two edges may each involve two. There is one such
boundary per $16M$ sites. Thus if $h_{\rm ref}$ is the energy per
site evaluated with the exact reference windows, the final
translation-averaged energy per site satisfies
$$
 h\le h_{\rm ref}+16[(M-1)\eta+3d]+\frac{3b}{2M}.               \tag{6}
$$
For illustration, if $\eta\le 2\cdot10^{-12}$, then $M=512$ and
$b\le\sqrt d$ suffice to make the extra cost less than
$1.08\cdot10^{-7}$. With $\rho\ge2^{-28} I$, $M=1$ instead gives
a cost below $1.24\cdot10^{-8}$. These are conditional estimates,
separate from numerical errors in $h_{\rm ref}$. For other circuits,
count the actual strip windows in their conjugated Hamiltonian and
use (4) and (5) with those multiplicities.

If the input tensors are nearly isometric, the following conversion
can be made before applying the lemma. For a single stacked matrix
$A$ with $\|A^\dagger A-I\|\le\epsilon<1$, its polar isometry $U$
respects the same charge rule and
$\|U-A\|\le\epsilon/(1+\sqrt{1-\epsilon})$. Telescoping an $n$-site
product bounds the operator difference between the exact cell
isometry and the computed one by
$$
 c=n(1+\epsilon)^{(n-1)/2}\epsilon/(1+\sqrt{1-\epsilon}).
$$
Applied to a normalized density their transfer maps therefore
differ in trace norm by at most $[1+(1+\epsilon)^{n/2}]c$.
If the unnormalized positive input $\rho_0$ has trace error at most
$\tau<1$ and the defect with the uncorrected transfer is at most
$\eta_0$, use $\rho=\rho_0/\operatorname{Tr}\rho_0$ and
$$
 \eta=\frac{\eta_0}{1-\tau}+[1+(1+\epsilon)^{n/2}]c.
$$
The analogous conversion for reference-window observables must
also be included in the numerical error budget.

## 5. From mean density to exact spin counts in boxes

Average the infinite state over translations of its finite period,
including the alternation of strip spins. The result has mean
density $7/16$ per spin and energy density $h$. Take an open square
of side $\ell$ divisible by four and write $p_{ab}$ for its
probabilities of spin counts $(a,b)$. Write $E_\ell(a,b)$ for the
lowest energy at these counts. Commutation with both particle numbers
and the missing wrap bonds imply
$$
 \sum_{ab}p_{ab}E_\ell(a,b)\le
 \langle H_\ell^{\rm open}\rangle\le h\ell^2+4\ell,\qquad
 \sum_{ab}a p_{ab}=\sum_{ab}b p_{ab}=7\ell^2/16.
$$
In a square of $m^2$ such boxes, assign
$\lfloor m^2p_{ab}\rfloor$ boxes ground states at $(a,b)$.
The remaining number of boxes $r$ is at most $(\ell^2+1)^2$.
For each spin separately the remaining required number of electrons
is an integer between zero and $r\ell^2$, so the two counts can
be filled simultaneously by occupation states. Their energy is at
most $8r\ell^2$ and the cost of discarded fractional pieces is at
most $4r\ell^2$ since $E_\ell(a,b)\ge-4\ell^2$. Cross-box hopping
has zero expectation by the separate number constraints.

This gives the upper bound $h+4/\ell$ in the large-size limit.
For arbitrary sides divisible by four use the largest inscribed
square of $m^2$ boxes and fill the remainder by four-by-four cells
with seven electrons per spin. Their fraction vanishes for fixed
$\ell$. The same limiting bound holds on tori since the two added
seams have norm at most four times the side. Letting $\ell$ grow
gives the desired variational bound at exact spin counts, hence
also at fixed total number. No continuity assumption on the
fixed-density energy is needed.
