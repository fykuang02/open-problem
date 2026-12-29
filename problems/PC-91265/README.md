# Sharp Ising-chain CNOT time for two noncoplanar changes at one end and one change at the other

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91265](https://openrsi.foundation/openrsi-physics/commons/p/PC-091265/) · Partial result for review

## Claim

Use the interaction frame of the problem and time in units $1/J$. Write the drift as
$$
 \tfrac{\pi}{2}(a(t)\cdot\sigma_1+c(t)\cdot\sigma_3)b(t)\cdot\sigma_2
$$
with unit vectors. Allow arbitrary measurable middle control, arbitrary measurable sign reversals of either end vector, and arbitrary initial and final local gates. Count only changes of the **unoriented line** at an end.

Suppose one end changes lines twice with its three directions linearly independent in $\mathbb R^3$, and the other changes at most once. Any final unitary factoring as an entangling gate on the ends times a unitary on the middle requires time at least $\sqrt{3/2}$. Interleaved and simultaneous changes are allowed. In the enlarged class allowing also zero or one switch at either end this is attained for CNOT by the known middle-driven gate. The proof needs no lower bound on the magnitude of the nonzero scalar triple product.

## Opposite middle drives

On a fixed pair of lines, condition on the two endpoint eigenvalue labels $x,y=\pm1$. The resulting four middle propagators are in $SU(2)$. The $(++ ,--)$ and $(+-,-+)$ pairs each see opposite drives, with one pair idle while the other moves. The same description works for a prescribed history and its sign flips, since a simultaneous flip of all labels negates the drive.

Use Yu's [opposite-drive bound, Section 5](https://github.com/hmyuuu/OP/blob/927a888952b657e066d0cffae6490b397e30e1b0/problems/pc-091265-three-qubit-ising-chain-cnot-time/proof.md). From $(I,I)$, generators $\mp i\pi u\cdot\sigma$ with $|u|\le1$ need at least $\sqrt{3/2}$ to end at scalar matrices of opposite sign. The reduction there uses the maximum principle to get a uniformly rotating optimal control. In the noncommuting case three rotation lengths in units of $\pi$ are integers $m,n,k$ with $m+n$ odd, $|m-n|\le2k\le m+n-1$, and $T^2=(m^2+n^2)/2-k^2$. Hence $m+n\ge3$ and $T^2\ge3/2$. The collinear case gives mutually inverse endpoints.

Here is the comparison we need from the one-switch argument. On a prefix consider four histories obtained by independently flipping **all** labels used so far at each end. Write their middle products as $M_{xy}$, with signs now indexing flips. If
$$
 M_{+y}=s_y M_{-y},\qquad s_y\in\{1,-1\},\qquad s_+s_-=-1,
$$
that prefix costs at least $\sqrt{3/2}$. Indeed concatenate the active time of $(M_{++},M_{--})$ with the inverse drive, in reversed time and with reversed sign, for $(M_{-+},M_{+-})$. The final pair is $(s_+I,s_-I)$ and the two active times sum to the prefix length. Measurable idle sets can be removed by parametrizing by accumulated active time. The comparison also works with the ends exchanged.

## A parity lemma for many changes

For an arbitrary finite sequence of changes denote by $X=(x_0,\ldots,x_m)$ and $Y=(y_0,\ldots,y_n)$ the successive eigenlabels at the two ends. A label is retained through changes on the other end. Suppress intervals of duration zero. Write $M(X,Y)$ for the time-ordered product of the conditional middle propagators. Overlaps between endpoint eigenbases only enter as scalar path amplitudes. They are nonzero for genuine changes of line.

Suppose **every** path has $M(X,Y)=s(X,Y)L$ for a fixed $L\in SU(2)$ and a sign $s$. If $T<\sqrt{3/2}$ then the sign factors into a function of $X$ times a function of $Y$.

To show this, for any $i,j$ we prove that the product of signs over the four choices obtained by flipping the individual bits $x_i,y_j$ equals one. These multiplicative mixed differences commute. Work by induction on $i+j$.

* If the two label intervals do not overlap in positive time, cut between them. The middle product is then $H(y_j)F(x_i)$ with all other labels fixed, or the reversed order. Taking the sign ratio for the earlier label cancels the later factor. The mixed difference is one.
* Otherwise cut just at the earlier of the two ending times. Suppose the $x_i$ interval ends there. Consider flipping the **prefixes** $x_0,\ldots,x_i$ and $y_0,\ldots,y_j$ independently. For fixed second flip the suffix does not depend on the first flip, even when both intervals end at the cut. Hence the prefix matrices for opposite first flips differ by the ratio of the corresponding final signs. By the previous comparison the product of the four final signs is one. When $y_j$ ends first, exchange the ends.
* The mixed difference for two prefix flips is the product of the elementary mixed differences over the index rectangle $[0,i]\times[0,j]$, evaluated at suitably flipped strings. This follows by telescoping each prefix one bit at a time. All except the last are one by induction, for every assignment. The last is therefore one too, for every assignment.

All mixed differences being trivial implies the claimed factorization by successive bit changes from any reference strings. Consequently, summing path amplitudes gives a product gate on the ends, because the remaining scalar overlaps factor by end. In particular the lemma applies to arbitrary finite switch counts under the separate-path hypothesis.

## Why two interfering paths separate

Take the first end to have three lines with chosen unit representatives $a_0,a_1,a_2$. Fix the incoming and outgoing eigenlabels at both ends, retaining the same label at the second end if it has no switch. There are exactly two paths, labeled by the intermediate eigenvalue at the first end. Apart from a common nonzero overlap on the second end, the corresponding middle block is
$$
 z_+ M_++z_- M_-,\qquad
 z_\pm=\langle f|P_\pm|i\rangle,\qquad P_\pm=(I\pm a_1\cdot\sigma)/2,
$$
where the input and output spinors at the first end have Bloch vectors $u=\pm a_0$, $w=\pm a_2$. Since $P_++P_-=I$,
$$
 \operatorname{Im}(z_+\overline{z_-})
 =\operatorname{Im}\operatorname{Tr}(P_w P_+ P_u)
 =w\cdot(a_1\times u)/4\ne0.
$$
The two scalar coefficients are thus independent over the reals. Final factorization makes the block a complex multiple of the common middle unitary $L$, normalized to determinant one. Multiply on the left by $L^\dagger$. Every $L^\dagger M_\pm$ is a real linear combination of $I,iX,iY,iZ$. Vanishing of each Pauli coefficient in the sum forces the corresponding two real coefficients separately to vanish. Thus both paths give signs times $L$. This holds for every choice of exterior labels, regardless of switch order. With fewer switches each allowed block has just one path. The parity lemma now proves the time obstruction.

For attainment in the class including zero changes, add $\tfrac{\pi}{2}(-Z_2+\sqrt{5/3}X_2)$ to the drift with fixed $Z$ axes. In time $\sqrt{3/2}$ the three conditional rotation lengths for endpoint sums $2,0,-2$ are $\pi,\pi,2\pi$. The result is $-CZ$ on the ends, equivalent to the required CNOT by free local gates.

## Scope, comparisons and reproduction

This rules out one additional class of speedups. A coplanar triple of axes with two switches, more general interference from repeated changes, and smooth end controls are outside the unconditional restricted theorem. The full-control infimum remains open.

I use the setting of [#11316](https://github.com/OpenRSI-Foundation/physics-commons/issues/11316), the sharp opposite-drive lemma of Yu in [#12291](https://github.com/OpenRSI-Foundation/physics-commons/issues/12291) and the sign-pair concatenation in [#13048](https://github.com/OpenRSI-Foundation/physics-commons/issues/13048), which treats at most one change per end. The weaker support bound in [#12361](https://github.com/OpenRSI-Foundation/physics-commons/issues/12361) is separate. Here two interfering histories are separated by a nonreal overlap ratio, followed by a parity argument for all prefixes.

For the indirect gate problem see [Khaneja et al.](https://arxiv.org/abs/quant-ph/0605071) and the attaining middle-driven protocol of [Carlini et al.](https://arxiv.org/abs/1009.5968).

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy. Compare with [check_output.txt](check_output.txt). The script checks the two-path phase identity and the rank of the parity constraints over the binary field for different switch orderings.
