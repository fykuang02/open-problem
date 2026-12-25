# PC-8342 · Off-path correlations and the cost of contracting a measured strip

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/). I give a support rule for generic independently varying qubit gates on a fixed finite measurement pattern, an explicit four-layer violation of single-path propagation, and a lower bound on the dimension of any exact linear spatial transfer valid for all such strips. The lower bound allows the matrices to vary with position. It does not rule out algorithms that inspect the entire circuit before choosing a contraction.

## Rotated propagation and normalization

Number sites by integers. In layer $k=0,\ldots,T-1$ the gates start at $j\equiv k\bmod 2$. Propagate a spin operator from the bottom to the top, i.e. take the question's $U^\dagger$ as the forward circuit. Taking adjoints and reversing layer order gives the other convention. Write $G_{cd,ab}$ for a gate with inputs $a,b$ and outputs $c,d$ and set
$$
 R_{bd,ac}=G_{cd,ab}.
$$
This is the spatial unitary (up to index order). Use the question's unnormalized Bell tensor $M=|u\rangle\langle u|$, $u=|00\rangle+|11\rangle$, for which $R=I$. Other maximally entangled records give a product of two unitaries. Literal normalized projectors instead give a factor $1/4$ per measurement in the doubled contraction, which cancels in conditioning.

Contract columns $j$ in increasing order. Column $j$ acts on levels $0,\ldots,T$, by the disjoint $R$ gates on $(k,k+1)$ of parity $j$. The internal levels $1,\ldots,T-1$ are the memory. When 0 or $T$ participates it receives an identity and is traced immediately, with an input or output insertion on the appropriate boundary leg. Use normalized traces. Indeed the left pair of indices at every vertex is $(a,c)$, the right pair $(b,d)$, and the same pairing holds on the conjugate copy. Every boundary site contributes one identity contraction except the two insertions. On a finite strip with identity side data the factors from the boundary traces and internal normalized trace are fixed by the all-identity contraction, which equals one. Equivalently use a large open physical chain with SWAP padding and untouched identity legs at its ends. Take only finitely many measurements and extend the padding beyond their and the insertions' finite time cones. The unused side contractions then consist of identities. With ordinary trace-one $\rho$ and denominator $\mathrm{Tr}(1)$ a transmitted Pauli component of $\rho=(1+X)/2$ thus contributes $1/2$ for $\sigma=X$. Dividing instead by the signal with $\sigma=I$ gives 1.

For a bottom left leg at site 0 and top right leg at site $x>0$, use columns $0$ through $x-1$ with $x\equiv T\bmod 2$. Insert the traceless input component at level 0 before column 0 and test the output Pauli after the last column. Other parities just change which leg carries an insertion. An output-leg insertion multiplies the departing identity test on that leg. A right-to-left contraction uses the inverse gates. A signal cannot cross the strip in fewer than $T$ columns. The contraction gives actual values with at most $4^{T-1}$ memory coordinates between columns for qubits.

## Support

Write one bit per wire for identity versus traceless Pauli span. On a measurement the pair of bits stays fixed. On any other gate the possible transitions are
$$
00\to00,\quad10\to01,11,\quad01\to10,11,\quad11\to10,01,11 .
$$
Unitarity preserves identity and trace. For a single occupied input the same-side single output vanishes by unitarity in the other direction. Explicitly, tracing out $d$ in the output for an insertion $F$ on $a$ sums $G_{cd,ab}\overline{G_{cd,a'b'}}F_{aa'}$ over $a,a',c,d$. This yields $\delta_{bb'}\mathrm{tr} F$. The other side uses the row identity. Reject histories that emit a traceless bit into an unmarked trace. Start and finish with empty internal wires. With a nonzero traceless component at each insertion a connecting history is necessary.

It is also sufficient for **generic independent gate choices** in the qubit family of arbitrary local dressings of $\mathrm{SWAP}\exp(-i\theta Z\otimes Z)$ in space. The family is dual unitary since exchanging the two lines with a diagonal phase has unit-modulus entries on a permutation in both directions. Local dressings preserve this. Each allowed transition can route a single Pauli tensor exactly. SWAP handles the unbranched cases. A controlled NOT followed by SWAP sends $X\otimes I$ to $X\otimes X$ and $X\otimes X$ to $I\otimes X$. Reversing control and target covers the other two cases. Controlled NOT is locally equivalent to the controlled phase, obtained at $\theta=\pi/4$ with one-site phases. Dressings align axes independently at every occupied leg, including compensating known fixed Bell rotations. In a run of measurements with no intervening adjustable gate, transport the axis through their product. For a direct insertion-to-insertion path with **only** fixed one-site rotations the final overlap must additionally be nonzero. The conclusion holds for Pauli probes and, by alignment, traceless Hermitian qubit inputs and tests with nonzero norm. Thus a feasible history with adjustable axes has a witness with nonzero amplitude. The contraction is real analytic on this connected parameter space and consequently nonzero off a measure-zero set. This argument tests support without treating Pauli histories as positive weights.

## An off-path example

Set $T=4$, $x=8$. Use $M$ at $(j,k)=(3,3),(4,0)$ and
$$
 D|a,b\rangle=|a\mathbin{\oplus}b,a\rangle
$$
at $(2,2),(5,1)$. All other gates are SWAP. Both $D$ and SWAP have identical physical and reshuffled arrays. With $X$ at entry the occupied levels after columns 0 through 7 are
$$
 \{1\},\{2\},\{2,3\},\{1,3\},\{1,2\},\{2\},\{3\},\{4\}.
$$
All occupied factors equal $X$. This gives $c(8,4)=1/2$. With dressed SWAPs everywhere except the same two measurements the bit at level 2 moves to 3 at column 2, is reflected at 3, moves down to 2 at 4, to 1 at 5 and is lost to the bottom at 6. No axis choice repairs that path. Hence the correlation lies outside the transfer path selected by that measurement geometry for dressed SWAPs. It persists on an open set of gates. Conditioning is essential and there is no superluminal signaling.

## A rank obstruction

Take $m=T-1\ge2$ internal wires. Inject $X$ by SWAP at the first bottom contact. At every later external contact use $M$ to close the boundaries until extraction. Perform $2m$ alternating internal layers starting on the first internal bond. With all SWAPs this restores the labels. To see it, label 1 walks right at unit speed, idles at the end, walks back and idles at the start. Each label follows a time translate or reflection of this reflected walk. On the outward sweep label 1 meets each other label once, since it crosses $m-1$ labels while moving from first to last and no label it passes can catch it on that sweep.

Replace any subset of these first $m-1$ crossings by $D$. Label 1 retains $X$, and a copy of the Pauli **factor** appears on exactly the chosen partner labels. This is operator conjugation. After the permutation restores, the $2^{m-1}$ words are mutually orthogonal. Append one identity column of Bell replacements to align the parity for reversal. For suffix choice $v$, invert the layers of prefix $v$, with the same closed boundaries, then route internal wire 1 by SWAPs to the top while other wires are either traced or left for the final identity contraction. The external test is $X$. The inverse maps a mismatch to a Pauli string different from the single required $X$ by Hilbert–Schmidt orthogonality. Thus the matrix of correlations indexed by prefix and suffix equals $I/2$ of size $2^{m-1}$. All choices have the same measurement positions.

Any left-to-right linear transfer with dimension $d$ across that cut factors this matrix through $d$ coordinates. Therefore $d\ge2^{T-2}$. The minor stays nonzero under sufficiently small independent perturbations of the gate choices, keeping shared prefixes and suffixes shared. A fixed number of bounded-dimensional local channels or a single bounded-width linear propagation cannot cover arbitrary depth. I make no lower-bound claim for nonlinear preprocessing, tied homogeneous gates or a growing number of auxiliary channels.

## Checks and context

Run python -I -B check.py with NumPy. [Output](output.txt) compares direct nine-site physical evolution with the rotated computation. The unused outside partners of sites 0 and 8 at odd layers may be omitted: the left wire has only identity data and the rightmost signal arrives only at the final layer. The script also checks all pairs of stored words for small widths.

[Claeys, Henry, Vicary and Lamacraft](https://arxiv.org/abs/2207.00025), especially Eqs. (4)–(10), treat dressed measurement edges. [Bertini et al.](https://arxiv.org/abs/2505.11489) review space-time duality. I use their spatial viewpoint. The separated reflections, support test and prefix-suffix dimension obstruction above address the unrestricted edges.
