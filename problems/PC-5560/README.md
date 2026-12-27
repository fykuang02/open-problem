# PC-5560 · A periodic minor test and logical dephasing bound for matrix biclique products

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005560/) · Partial obstruction to Conjecture 3.3 of [Lin, Wang and Hsieh](https://arxiv.org/abs/2411.03115).

## Restricted theorem

Use periodic cubes with $L=Q-1$, $Q=q^s$, fixed field $\mathbb F_q$, fixed square edge matrices $F,G$ over Laurent polynomials and uniformly bounded check penalties. Write the phase-error complex, choosing transposes according to index ordering, as

$$
\partial_1=(F\otimes I,\ I\otimes G),\qquad
\partial_2=\binom{I\otimes G}{-F\otimes I}.
$$

This is the square product in equations (10)–(14) of the proposal. Work modulo $x^L=y^L=z^L=1$. At a character $a\in(\mathbb F_Q^*)^3$ call it a common zero if both determinants vanish.

1. If **either** matrix has corank one at even one common zero, the minimum logical barrier is $O(\log L)$. In particular a common zero of this kind over the algebraic closure rules out a uniform linear barrier on all large periodic sizes. The argument applies along the subsequence with the character in the splitting field.
2. If **both** have corank one at every common zero on the given sizes, *all* logical phase classes have polynomial-length implementations at that barrier. Under the local thermal model below, passive storage starting in the ground space then has at most polynomial lifetime at each fixed temperature for any fixed entanglement fidelity threshold above one half.

This does not settle the allowed nonperiodic boundaries, a size sequence avoiding these periods, or common defects with both coranks higher. The conjectured distance is not evaluated.

## Building a logical operator

Over the splitting field the periodic ring is a product of fields by evaluation, since $L$ is prime to the characteristic. At a character, the first homology is

$$
(\ker F\otimes\operatorname{coker}G)
\oplus(\operatorname{coker} F\otimes\ker G).
$$

Indeed split each matrix into its invertible part and zero part by row and column basis changes. Tensor summands with an invertible factor are contractible. Thus only common zeros contribute. For $f=\det F$ set

$$
B=(1-f^{Q-1})\operatorname{adj}F.
$$

Then $FB=(f-f^Q)I=0$ by Frobenius and the periods. At a corank-one zero the columns of $B$ span the kernel, since some cofactor is nonzero. Place each column tensored with a coordinate vector of the $G$ target into the first block of the error complex. At least one of these phase cycles is nonzero in homology at the designated character because $\operatorname{coker}G\ne 0$. This proves nontriviality already over the base field. Interchange factors for the second block.

Under the two-sided corank condition these cycles **and their translates** span all phase homology. Their periodic-ring span after extension evaluates surjectively at each character by the preceding calculation. The ring contains the character idempotents after extension, so these pointwise surjections are simultaneous. Extension of a finite-dimensional vector space preserves dimension, hence the original translates span over $\mathbb F_q$. The test also works replacing $(\operatorname{adj}F,f)$ by any fixed polynomial pair $(A,d)$ with $FA=dI$ whose columns span the kernel at the points in question, for instance after canceling a common divisor. This may handle some higher coranks.

## Path cost

A column of the adjugate tensored with a fixed target vector is a bounded-size pattern $v$ with syndrome $f e$ for one coordinate $e$. At level $j$ construct $v_j=f^{q^j-1}v$, starting with $v_0=v$. Its final syndrome $f^{q^j}e$ has bounded weight independently of $j$, since Frobenius only dilates monomials. To build the next level use

$$
v_{j+1}=(f^{q^j})^{q-1}v_j.
$$

Run a bounded number of translated and field-scaled level-$j$ paths in series. At any instant the previous finished copies cost only a bounded total number of defects in addition to the current path. Thus the peak defect count is $O(1+j)$ and the path length at most exponential in $j$. Build $v_0-v_s$ to obtain the claimed cycle. Identically zero determinants simply give the local pattern. Field scalings are allowed as single-spin Pauli exponents, or each such update can be expanded in a fixed prime-field basis at constant extra cost. Concatenating at most the physical dimension in field coordinates of these zero-final-syndrome paths preserves the peak bound and polynomial length.

## A storage consequence without full thermal mixing

Take commuting check penalties for violated checks, plus independent single-spin Pauli jumps resolved by energy difference. Use reversible rates depending only on the syndrome and the proposed local step, with every required step of rate at least $r>0$ at fixed temperature. Assume negative steps available as well, no extra coherent terms except the check Hamiltonian and syndrome functions. On any ground-space input, possibly entangled with a reference, this gives a mixture over accumulated Pauli errors: on each error translate of the code space, energy projectors and no-jump rates are scalar, and a jump acts there as a Pauli times a scalar. Hence the classical walk on phase-free error labels $e$ starts at zero and has reversible law $\pi(e)\propto\exp[-\beta E(e)]$.

Let $H$ be generated by our phase cycles, $P$ uniform averaging over its translations. Both the walk and $\pi$ are invariant under these translations. For each $h\in H$ there is a fixed path from zero of length at most $D=\operatorname{poly}(L)$ with every prefix $u$ violating checks of total penalty at most $b=O(\log L)$. For an arbitrary starting error $e$, $E(e+u)-E(e)\le b$ since only these checks can change. Telescoping and Cauchy–Schwarz give

$$
\begin{aligned}
\|(1-P)g\|_\pi^2
&=\tfrac12\mathbb E_{h\sim U(H),e\sim\pi}|g(e+h)-g(e)|^2\\
&\le D^2 e^{\beta b}\mathcal E(g,g)/r ,
\end{aligned}
$$

where $h$ is uniform independently and $\mathcal E$ is half the $\pi$-weighted sum of rate times squared differences. Indeed each step after translating the starting error to the current vertex costs at most $2e^{\beta b}\mathcal E/r$ before the telescoping factor $D$ and sum over steps.

Apply the resulting restricted gap to the evolving density relative to $\pi$. Its noninvariant part has norm at most

$$
\pi(0)^{-1/2}\exp(-rt e^{-\beta b}/D^2).
$$

Since the prefactor has logarithm $O(L^3)$, polynomial time makes the error law arbitrarily close in total variation to its $H$ average. This average first applies a uniform logical phase twirl, hence complete dephasing in a logical basis by the spanning result, and then the random Pauli noise. It is entanglement breaking on the code. No readout can therefore achieve Bell fidelity above $1/2$ plus that variation error for even one stored qubit. No equilibration of the syndrome distribution was required.

## Context and check

The proposal itself discusses periodic degeneracy in Remark 3.5 and scalar self-similar paths in §3.5. The step here is to close a matrix path by the Frobenius projector, certify nontriviality or spanning via minors, and compare only the logical translations. [Temme](https://arxiv.org/abs/1412.2858) treats general thermalization bounds by Pauli paths. The present comparison only needs a generating set for dephasing. The question permits other boundaries and does not prescribe this bath.

Run `python -I -B -X utf8 check.py` for the [finite check](check_output.txt). It checks spanning directly in physical coordinates over $\mathbb F_2$ at $L=3,7$ for

$$
F=\begin{pmatrix}1+x&y\\z&1+z\end{pmatrix},\qquad
G=\begin{pmatrix}1+y&x\\z&1+z\end{pmatrix}.
$$

Subtracting determinants forces $x=y$ and then $x=1+z$ on their common zero set. Both matrices have rank one there, predicting $2(L-1)$ encoded qubits. The check independently builds one recursive path and records its peak weight.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
