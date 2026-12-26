# PC-3590 · A certified missing weight for nearest-neighbor dimers on 36 kagome sites

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003590/) · [Research log](log.md)

**Result.** For the 36-site symmetric kagome torus let $P$ project orthogonally onto the span of **all** nearest-neighbor spin-singlet coverings, and let $Q$ project onto the exact spectral subspace of $H/J=\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j$ below or at $-499/32=-15.59375$. Then

$$
\|P Q\|^2\le 59/64.
$$

Every normalized state in this entire low-energy subspace, even an arbitrary superposition, has at least $5/64$ of its squared norm outside that dimer space. The threshold includes the 183 singlets in the question using the published ground energy per site $-0.438377$ and triplet gap $0.16419J$ ([Waldtmann et al., Table I and text](https://arxiv.org/abs/cond-mat/9802168), [Singh and Huse](https://arxiv.org/abs/0801.2735)). This identification uses numerical spectroscopy. The projector bound itself is independent of those input energies.

A separate numerical comparison finds **68** projected levels, with multiplicity, within $0.16419J$ of the projected ground state. [Mambrini and Mila](https://arxiv.org/abs/cond-mat/0003080) already studied short-range dimer spectra through this size. The new test here uses the exact second Hamiltonian moment on the dimer columns to bound their overlap with the physical spectral subspace. [Yao, Umrigar and Elser](https://arxiv.org/abs/2004.01107) motivate comparisons to enlarged and dressed spaces, which the bound does not address.

## 1. A polynomial that tests the full low-energy space

Put $J=1$, $F=H+499/32$, $a=3/16$. Pointwise on the real spectrum,

$$
Q\le (I-aF)^2.
$$

Indeed the right side is at least one for $F\le0$ and nonnegative elsewhere. Let $V$ have the dimer states as columns, and write $G=V^\dagger V$, $X=V^\dagger H V$, $Y=V^\dagger H^2 V$. The finite certificate below proves positivity of

$$
B=2a(X+499G/32)
-a^2(Y+499 X/16+(499/32)^2G)-5G/64. \tag{1}
$$

It follows that $\langle u,Q u\rangle\le(59/64)\|u\|^2$ on the dimer span. The adjoint identity $\|QP\|=\|PQ\|$ gives the claim for arbitrary low states. Including the exact $Y$ matters because applying $H$ can break nearest-neighbor dimers. Replacing it with $XG^{-1}X$ would omit positive contributions and could yield a false certificate.

## 2. Integer matrix elements

Take triangular primitive vectors at $60^\circ$ and identify translations by $(2,2)$ and $(-2,4)$. The twelve triangular vertices are hexagon centers. Put a kagome site on each triangular edge and connect sites sharing a triangular face. The check enumerates all 8192 perfect matchings by choosing a remaining site and trying every available partner. Orient each singlet by cycling through the three edge axes $(1,0),(0,1),(-1,1)$. Point operations either preserve all cyclic orientations or reverse all 18 simultaneously, so they act by pure permutations on these columns.

Superpose two matchings $A,B'$ and follow loops using alternating edges, counting doubled edges as loops. If there are $l$ loops, the overlap is $2^{l-18}$ times a sign. Each loop has just two compatible staggered spin assignments. Along a traversal assign $u_i=+1$ at the starting end of an oriented singlet and $-1$ at its terminal end. Each successive pair of steps, first along $A$ from $i$ and then along $B'$ from $j$, contributes $-u_i^A u_j^{B'}$ to the sign by expanding the two singlets. The two spin assignments give the same product. For the Hamiltonian element the overlap is multiplied by $3/4$ times the signed number of lattice bonds within the same loop, positive for even and negative for odd path separation. This follows by using $3 S^z_i S^z_j$ between singlets and averaging over the two assignments independently per loop.

Each covering has 18 triangles with a dimer, on which the triangle Hamiltonian acts as $-3/4$. The six remaining triangles contribute 18 bonds. Using $\mathbf S_i\cdot\mathbf S_j=P_{ij}/2-I/4$, with $P_{ij}$ the spin swap, gives

$$
H|A\rangle=-18|A\rangle+\tfrac12\sum_{\text{18 remaining bonds }ij} P_{ij}|A\rangle .
$$

Each swapped ket is again a matching with transported arrows, potentially on longer bonds. Apply the same loop rule to $\langle P_{ij}A|H|B'\rangle$ to obtain $Y$. Thus $2^{21}(G,X,Y)$ have integer entries. The implementation stores rows only at 67 representatives of the full space group, reconstructing all others by a common permutation.

## 3. Blocks and proof of positivity

Use characters on translations in units of $2\pi/6$, reflection $\sigma(x,y)=(x+y,-y)$ and, where it fixes momentum, inversion $I_\pi(x,y)=(-x,-y)$. The four momentum representatives and star sizes are given below. The two point signs refer only to this commuting subgroup. They need not label full irreducible representations of $D_6$.

| Momentum | Star | $I_\pi,\sigma$ | Dimension | Lowest projected $E/J$ | Count in window per momentum |
|---|---:|---|---:|---:|---:|
| $\Gamma=(0,0)$ | 1 | $+,+$ | 189 | −15.157371 | 4 |
| | | $+,-$ | 189 | −15.185832 | 3 |
| | | $-,+$ | 173 | −15.092381 | 2 |
| | | $-,-$ | 173 | −15.076556 | 1 |
| $M=(0,3)$ | 3 | $+,+$ | 177 | −15.096788 | 2 |
| | | $+,-$ | 177 | −15.123153 | 2 |
| | | $-,+$ | 161 | −15.066038 | 1 |
| | | $-,-$ | 161 | −15.059729 | 1 |
| $K=(4,2)$ | 2 | $\cdot,+$ | 355 | −15.115071 | 4 |
| | | $\cdot,-$ | 355 | −15.111594 | 4 |
| $Q'=(2,1)$ | 6 | $\cdot,+$ | 335 | −15.119880 | 2 |
| | | $\cdot,-$ | 335 | −15.153831 | 2 |

For each subgroup $G_0$ and character $\chi$, use columns $|G_0|^{-1/2}\sum_g\chi(g)g|A\rangle$, one per orbit when the stabilizer acts trivially under $\chi$. All other orbit sums vanish. Covariance leaves one sum over $g$ for matrix elements. The star-weighted dimensions total 8192. In these coordinates $G,X,Y$ have entries $(u+i\sqrt3 v)/2^{22}$ with integer $u,v$, since all characters are sixth roots of unity. Thus (1) has denominator $2^{40}$.

The [check](check.py) takes a numerical Cholesky factor of $B-2^{-10}I$ solely as a candidate generator. It rounds to $L=(R+i\sqrt3 S)/2^{20}$ with integer matrices. It then forms the exact integer matrices $D,E$ from

$$
2^{40}(B-LL^\dagger-2^{-10}I)=D+i\sqrt3 E.
$$

The maximum row sum of $|D|+2|E|$ is below $2^{30}$ in every block. This proves positivity by the Hermitian norm bound, regardless of the accuracy of the candidate generator. The script checks integer overflow bounds before matrix products. The loop contractions themselves use at most $2^{18}$ for the unnormalized overlap and at most $3\cdot72$ for the signed bond factor, well within signed 64-bit arithmetic even after summing swaps and up to 48 character terms.

The table's spectral data come separately from floating-point generalized diagonalization of $(X,G)$. The projected ground energy per site is $-0.42182866J$. The 68th and 69th gaps counting the ground as level one are $0.1621169J$ and $0.1682984J$, bracketing either $0.164J$ or $0.16419J$. The 183rd gap is $0.3330401J$. The window has been shifted to the projected ground to remove a common variational offset.

## 4. A distinct 48-site selection test

Consider generating excitations solely by linear combinations of individual oriented triangle scalar chiralities acting on a symmetry eigenstate at $\Gamma$ with both point signs positive. At $\Gamma$ translation averaging leaves just the sums over up and down triangles. Inversion about a hexagon center interchanges these and preserves cyclic orientation. Thus the inversion-odd subspace of the two sources has dimension one before taking any matrix elements. It has at most one reflection sign, since inversion and the reflection commute. Energy filtering cannot recover the missing symmetry sector.

[Läuchli, Sudan and Moessner, Table I](https://arxiv.org/pdf/1611.06990#page=7) report a $\Gamma(+,+)$ ground state and **both** inversion-odd $\Gamma$ reflection signs at $-21.036569782J$ and $-20.980603362J$ in the even-spin data, below the available triplet estimate. A single triangle-chirality source cannot populate both. This selection rule does not restrict composite chirality excitations. The table reports spin parity, so identifying all even levels as singlets would require additional spin information.

## Reproduction and limits

Run `python -B -I -X utf8 check.py` with NumPy, SciPy and Numba, setting BLAS and OpenMP thread counts to one. See [saved output](check_output.txt). The projector test applies to the 36-site torus only. Neither the missing weight nor the shifted count identifies the true excitations. Dressed dimer descriptions, multiparticle states, complete symmetry-resolved spectra and the large-size growth law remain open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numba 0.67.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
