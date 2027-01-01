# Independent checks of the H6 spin and hopping reductions

This audit covers [project.py](../h6star/project.py) and the two-site part of
[pairs.py](../h6star/pairs.py) for corner tables 4 and 5. The normal-ordered
coefficients in those input tables are assumed. The global interpolation and
the derivation of the input coefficients require separate arguments.

## Spin projection

Use increasing order in **both** halves of the neutral word
\(M_{PQ}=c_P^\dagger c_Q\). Doubly occupied sites in each half are singlets.
Among the other slots, creation up and annihilation down have positive
magnetic weight, with their partners of negative weight. There are \(h\) of
each sign. A real rotation about \(y\) acts identically on creation and
annihilation spinors. Keeping weight zero requires \(m\) flips of each sign.
The sign is \((-1)^{\#\text{flipped down slots}}\), independent of the
rotation convention since \(2m\) is even. Flipping an isolated spin preserves
the slot order because the two modes of each site are adjacent.

The spin-0 and spin-1 weight-zero components are selected by averaging with
\(1+3\cos\theta\) in the middle Euler angle and uniformly in the two azimuths.
Indeed, the weight-zero diagonal matrix element of spin \(j\) is
\(P_j(\cos\theta)\), and Legendre orthogonality gives coefficient 1 for each
of \(j=0,1\) and 0 for higher \(j\). With \(z=\cos^2(\theta/2)\) uniform, each
choice of flips has signed coefficient given by the sign above times

\[
\int_0^1 (6z-2) z^{h-m}(1-z)^m\,dz
=\frac{4h+2-6m}{(h+1)(h+2){h\choose m}}.
\]

For an independent integer check, put \(C=\mathrm{ad}(S^-)\mathrm{ad}(S^+)\).
On weight zero its eigenvalues are \(j(j+1)\). For \(h\ge2\) the polynomial
\[
\left(1+\frac{h-1}{h+2}C\right)
\prod_{j=2}^{h}\left(1-\frac{C}{j(j+1)}\right)
\]
has the required values at every eigenvalue, by telescoping at \(C=2\).
For \(h\le1\) use the identity. The tensor-slot implementation includes the
dual minus sign in each ladder action on an annihilator. A second check
applies commutators directly to Fock matrices using the number of sites
as a bound on \(j\). All 72 canonical single-slot spin configurations
through six sites (11,905 nonzero images), all 4096 masks for removal of
doubles, and all \(4+36+400\) neutral words on one through three sites passed.
The common weight denominator is 420.

## Sectors, rounding and arithmetic

Taking the adjoint reverses two lists of equal length \(k\), with total
sign \((-1)^{k(k-1)}=1\). The code folds real parts before rounding. Each
normalized coefficient \(w\) becomes \(v/D\) for \(D=2^{52}\) by nearest
rounding with half ties upward. Each Hermitian part has norm at most 1,
so adding \(\sum|w-v/D|\) suffices after projection. For spectators \(U\)
disjoint from \(P\cup Q\) the transition \(Q\cup U\to P\cup U\) has sign
\[
(-1)^{k(k-1)/2+\sum_{i\in P\triangle Q}|\{u\in U:u<i\}|}.
\]
This follows by removing in decreasing order and creating in decreasing
order. Both orientations are added, including twice on the diagonal, with
denominator \(2D\). For \(n\le6\) all \((n+1)^2\) spin-number sectors have
dimension \({n\choose N_\uparrow}{n\choose N_\downarrow}\le400\).

The two tables each have 189,299 terms with one scalar matching the earlier
peak file. Independent support enumeration yields 41, 134, 299, 231 and 113
groups of sizes 2 through 6. Allowing 48 placements per word (eight square
symmetries and up to six images of a fixed site), there are at most
\(L=48\sum_{\rm words}{2h\choose h}\) slots before merging. For nonconstant
input coefficients \(\alpha\), the total absolute projected weight is bounded
by
\[
 B=\sum_{\rm words}|\alpha|\sum_{m=0}^{h}
 \frac{{h\choose m}|4h+2-6m|}{(h+1)(h+2)} .
\]
Averaging placements has unit total weight. Thus \(2\sum|v|\le2DB+L\)
bounds every absolute integer row sum and every intermediate fill. The
respective upper integers are 10,244,604,818,418 and 5,752,033,218,366,
both below \(2^{45}\). Coefficient preparation uses unbounded Python integers.

For the integer matrix \(M\), weighted row bounds use positive diagonal
similarity. With \(U\) the absolute row maximum, the checks
\(U\max r<2^{62}\) and \(1\le r_i\le10^6\) protect the signed integer
products and ceiling additions. The second method adds the positive
matrix \(YY^T\) to \(2M\), using scale \(2^{54}=2(2D)\).
The bound \(\dim(M)\max|Y_{ij}|^2<2^{61}\) protects dot products, with
extrema converted to Python integers before absolute values. The fill guard
\(2\sum|v|<2^{60}\) protects the addition. The check
\(\dim(M)\max|(2M+YY^T)_{ij}|<2^{62}\) protects the final signed row
calculation. Floating point only proposes weights or factors. Independent
rational Schur elimination checked both caps on 32 three-site blocks from
two signed examples, including placement signs and error bounds.

## Conditional hopping and collective Cauchy bound

For \(P=R\cup\{i\}, Q=R\cup\{j\}\), the differing labels are the same spin
on distinct sites. Here \(R\) consists of opposite-spin labels at either
end. Set \(m=|R|\). Moving the two differing operators to the ends of their
halves costs \(\#(R>i)+\#(R>j)\) exchanges. Moving \(c_i^\dagger\) across
the \(m\) common annihilators costs \(m\) more, and reducing
\(c_R^\dagger c_R\) to \(\prod_{r\in R} n_r\) costs \(m(m-1)/2\).
Consequently
\[
 M_{PQ}=(-1)^{\#(R>i)+\#(R>j)+m(m+1)/2}
            c_i^\dagger c_j\prod_{r\in R} n_r .
\]
The **plus** in the triangular number is necessary. For a fixed spin,
let \(P_{x0}=1-n_{x\bar\sigma}\), \(P_{x1}=n_{x\bar\sigma}\) and
\(d_{xa}=c_{x\sigma}P_{xa}\). A common label requires channel 1 at
that end. An absent label allows both channels by \(P_{x0}+P_{x1}=1\).
The adjoint reverses the displacement and exchanges the channels. Each
orientation receives the signed \(v/(2D)\).

Apply positivity to the original positive translation- and square-symmetric
state **after projecting the observable**. The signed spin average alone
has no general state positivity guarantee. For each fixed spin,
\(\{d_{xa},d_{yb}^\dagger\}=\delta_{xy}\delta_{ab}P_{xa}\).
Set \(p_a=\omega(P_{0a})\). Normalize the Gram entries by
\[
 F_{ab}(x)=\omega(d_{0a}^\dagger d_{xb})/\sqrt{p_ap_b}.
\]
When \(p_a=0\) the unscaled row and column vanish by positivity and
Cauchy, so extend by zeros. The direct and reversed Gram forms show
\(0\le F\le I\) on every finite principal restriction. From \(F^2\le F\),
\[
 \sum_{x\ne0,b}|F_{ab}(x)|^2
 \le F_{aa}(0)-F_{aa}(0)^2\le1/4.
\]
Use disjoint nonzero displacement orbits \(t\) with cardinalities \(M_t\)
equal to 4 on axes or diagonals and 8 elsewhere. Include the adjoint in
\(K_{tab}\) before orbit averaging. Cauchy applied to
\(\sqrt{p_a} F_{ab}(x)\) and \(\sqrt{p_b}K_{tab}/M_t\), summed over all
displacements and channels at once, gives
\[
\left|\sum_{t,a,b}\sum_{x\in t}
 \frac{\sqrt{p_ap_b}}{M_t} F_{ab}(x)K_{tab}\right|
 \le \frac12\sqrt{\max_b\sum_{t,a}|K_{tab}|^2/M_t}.
\]
Here \(\sum_a p_a=1\). Add the two spin bounds separately. The argument
uses distinct lattice displacements, as in the infinite lattice or a
sufficiently large torus.

Direct two-site CAR matrices on all 16 occupations verified all 36 neutral
words, including 16 directed conditional-hop patterns. Both corners passed
an explicit displacement reconstruction for each of the bare and
conditional methods, with 82 and 274 folded hopping coefficients respectively.
The checks include rational Schur bounds on every leftover long-range pair
block and the \(10^{-16}\) upward square-root grid. The conditional costs
in units of \(10^{-6}\) are approximately 0.950370 and 1.162829.

## Reproduction and scope

Run from this directory with the adjacent source and data directories.

~~~text
python -IBO audit.py
python -IBOS inputs.py
python -IBO channels.py
~~~

See [projection output](checked.txt), [input output](inputs.txt) and
[channel output](channels.txt). NumPy is required for the matrix checks.
The scripts read selected source functions without JIT decorators. They
exercise the original arithmetic alongside independent exact constructions,
including the original rounded pair coefficients for the displacement test.
The checks exclude a complete rerun of the large compiled contraction,
a rederivation of the corner data and any claim of a final H6 temperature.
