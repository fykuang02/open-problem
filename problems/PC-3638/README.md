# PC-3638 · Real range-five blockade densities passing the local cubic condition

I obtain a complete **computer-assisted classification of the projected Reshetikhin condition in the stated 14-dimensional ansatz**. The list below is up to an additive scalar, equality of total charges on the allowed space, and nonzero real rescaling. It includes an isolated splitting interaction with a nonvanishing range-eight third charge. I also identify a class where the range-five test is vacuous and give a commuting hierarchy on a dressed branch. A full determination of Yang–Baxter integrability for the list remains open here.

The convention follows [Corcoran, de Leeuw and Pozsgay, Appendix A, Eqs. (181)–(191)](https://arxiv.org/pdf/2405.15848) and the range-three comparison uses their §6. See also the [later discussion of the constrained boost construction](https://arxiv.org/pdf/2605.28946). The coordinates below specify actual matrix elements, avoiding ambiguous subscript placements in a Pauli expansion.

## 1. Coordinates for the total Hamiltonian

Use $n_i=1$ for a down spin, $0$ otherwise. Throughout, a move is included only if both initial and final strings are allowed, and is included with its reverse. The diagonal part is
$$
 \sum_i (a n_i + b n_i n_{i+2}+2c n_i n_{i+3}
             +d n_i n_{i+4}+e n_i n_{i+2} n_{i+4}).
$$
For the off-diagonal matrix elements take translates of these moves.

| Move | Amplitude |
|---|---|
| Flip site $i$ | $x+y(n_{i-2}+n_{i+2})+z(n_{i-3}+n_{i+3})+w n_{i-2}n_{i+2}$ |
| Exchange 10 and 01 at $i,i+1$ | $2t+u(n_{i-2}+n_{i+3})$ |
| Exchange 100 and 001 | $r$ |
| Exchange 000 and 101 | $s$ |
| Exchange 010 and 101 | $v$ |

Here $z$ denotes a distance-three spectator amplitude, unrelated to the spectral parameter or any shape parameter of a previously known model. In particular the factors of two on $c,t$ are intentional.

These coordinates can be derived as follows. A compatible local transition has fixed endpoints if the endpoint could otherwise change from 0 to 1 with an exterior neighboring 1. Hermiticity forbids the reverse as well. Its changed sites therefore lie in the middle three positions. For a fixed nonempty pattern of changes, sites adjacent to a change but themselves unchanged are forced to be empty. On the remaining spectator sites, occupation monomials on independent subsets are a basis by Boolean inversion restricted to the downward-closed set of allowed subsets. A single flip has the four possibilities in the table after reflection and translation. For a nearest hop only one of the extra spectators can fit per five-site density. For changes across three positions there are no extra spectators. For diagonal words the nonempty independent subsets up to translation give exactly the five entries displayed above.

**What range means here.** I count the support of a compatible density, including the projectors required to enforce the blockade, for both $h$ and the unknown correction. This is the convention in which the lower-range test in [Eqs. (107)–(110)](https://arxiv.org/pdf/2405.15848) is nontrivial. Dropping compatibility for the correction and only projecting its sum globally would be a different test. For instance an unguarded two-site skew hop becomes a four-site guarded hop after global projection, enough to cancel the pure PXP boost even in the nominal range-three test. Sections 1–4 treat compatible corrections. The appendix solves the larger local test for corrections that can acquire range six or seven this way.

**Density convention.** In the code a word uses $n,p$ for the projectors onto 1 and 0, $+,-$ for creation and annihilation, and a dot for identity. Take the 14 seeds below in the order $a,b,c,d,e,x,y,z,w,t,u,r,s,v$. Include each distinct reflected, transposed and reflected-transposed word once, preserving the indicated padding.
```text
..n.. .n.n. n..n. n...n n.n.n .p+p. np+p. n.p+p np+pn p+-p. np+-p p+p-p p+p+p p+-+p
```

The boost part $B=\sum_i\sum_{j=1}^4[h_i,h_{i+j}]$ is real, skew under transpose and odd under reflection. If any correction works, projection onto these three symmetries gives another one. For the most general compatible correction we can thus use five seeds $A,B',C,D,E$ with signs reversed under each individual operation of reflection and transpose. Count only distinct words **after stripping exterior dots** for the summed correction. The variable $B'$ is called B in the code.
```text
np+p. n.p+p p+-p. np+-p p+p-p
```

Indeed the single flip now needs a signed left-right difference. Nearest and next-nearest hops give two and one odd directions, respectively. Pair creation and the split are each invariant under reflection. Diagonal monomials vanish in the skew part.

Shifting a shorter seed by one place within the five sites only changes the boost by a correction of range at most five. In the ordered-pair sum a moved occurrence crosses only the ties at its old and new positions, where the two supports fit in a common five-site window. Equivalently replacing $h_i$ by $h_i+g_{i+1}-g_i$ for $g$ of range four gives the same conclusion by telescoping. Such changes exhaust the placement freedom because the occupation basis above is independent after summation. This also permits working with an exactly reflection-symmetric representative.

## 2. Classification

**Every solution has $z=0$.** All omitted entries below vanish. Each row is normalized separately. Free real parameters are unrestricted except for the stated conditions and nonzero denominators. The $x$ used as a free parameter in row 11 can take either sign or vanish.

| Row | Nonzero or free entries |
|---|---|
| 1. Diagonal | $a,b,c,d,e$ arbitrary |
| 2. Bare flip | $x=1$, $a,b,c$ arbitrary |
| 3. Dressed golden | $x=-1,\ y=2,\ w=-4,\ b\ne0,\ a=1/b-b$ |
| 4. Exclusive-or flip | $y=1,\ w=-2,\ a,b$ free, $2c=d=-a-b$ |
| 5. Nearest hop | $t=1,\ a,b$ free |
| 6. Double golden | $t=1,\ y\ne0,\ y^2\ne4,\ x=4/y-y,\ a=-x^2/2-8y/x,\ b=-2+(20y-y^3)/(2x),\ c=2y/x$ |
| 7. Split | $v=1,\ y=-(1+\sqrt5)/2,\ 4t^2=-1-y,\ x=-1-y,\ w=1-y,\ s=2ty,\ a=2ty+4t,\ b=e=-2ty,\ d=4ty-2t$ |
| 8. Distance-two hop | $r=1,\ a,b$ free, $2c=b$ |
| 9. Assisted | $r=1,\ y\ne0,\ b=2y^2,\ a=-2y^2-2$ |
| 10. Blocked hop | $u=1,\ t=-1/2,\ a,b$ free |
| 11. Mixed | $u=r=1,\ s=-1,\ v\ne0,\ x$ free, $2y=v-1/v,\ w=1/v,\ 4t=v^2-1,\ 2c=1,\ a=-v^2-2xy-3,\ b=3-x/v$ |

The two real signs in row 7 are equivalent by conjugation by $(-1)^{\sum n_i}$ followed by overall sign reversal. The split term changes particle number, while the pair term changes it by two. In the correction convention above one can take
$$
 (A,B',C,D,E)=(-3ty,-ty,y,0,t^2).
$$
The coefficient of the reduced transition `n.np+p+p` in the resulting third charge is $y\ne0$. Its range is eight. A range-five correction cannot remove it. This distinguishes this model from the vacuous branch below. The check file gives a particular correction for every row, not a claim that the correction is unique.

## 3. Elimination certificate

The [exact computation](check.py) is part of the proof. It generates the equations, derives the necessary restrictions below and verifies sufficiency by direct substitution. Only the independent ring check uses floating point.

**From operators to equations.** Multiply compatible local words as matrix units. A final pair of neighboring occupied sites in either input or output kills the matrix element. Retain a $p$ on an unchanged neighbor of a change and expand every other $p=1-n$. Strip identity padding only when taking a translation sum. Repeatedly applying these rules gives a unique sum of reduced words. To see independence on arbitrarily large periodic chains, fix a single change pattern far from the seam, then vary all free spectators. The resulting polynomial in the spectators is unique by the same independent-set inversion as above. For diagonal words evaluate on finite occupied sets and invert over their subsets. Finite patterns at fixed range have no translational stabilizer on a sufficiently long ring. Thus vanishing of every reduced coefficient is equivalent to the local identity. No assumption about a numerical test length is necessary.

The first bracket in the script uses only positive shifts and keeps the five-site padding until the bracket has been formed. The second sums over all overlapping shifts, since it is a commutator of two translation sums. This yields 442 word equations of rank 113 as rational linear combinations of monomials. Weight a Hamiltonian variable by one and a correction variable by two. Every polynomial has weight three before normalization.

**Excluding the distance-three spectator.** Row reduction gives
$$
 (r-s)[2(r-s)t-su-v^2+z^2]=0.
$$
If $z\ne0$, normalize $z=1$, scaling the correction quadratically. In the first branch substitute $r=s$. In the second adjoin the bracketed polynomial and its products with each Hamiltonian variable. For each branch carry out the following operation twice. Row-reduce using the descending weighted order in the script. Multiply every resulting polynomial of weighted degree below four by each remaining Hamiltonian variable, and each of degree at most two also by the correction variables. Adjoin these consequences and row-reduce. The last ranks are 2,082 and 2,519 respectively. **Both contain the row 1.** This is a unit-ideal test by rational row operations, without any generic pivot on a coupling.

**Triangular branches at $z=0$.** All subsidiary row-span checks and lexicographic ideal memberships are given explicitly in the function `necessity()`. In particular the checks performed with $z$ still a free indeterminate remain valid on this hyperplane.

* If $u\ne0$, set $u=1$. With $v=0$ one round of the same linear extension implies $x=y=w=z=0$. The lex calculation forces row 10. With $v\ne0$ the rows imply $v(r+s)=0$, then after $r=-s$ they imply $v(s+1)=ev=d=0$. The remaining linear and quadratic relations give row 11.
* If $u=0,\ r\ne0$, set $r=1$. The row span forces $v=w=z=0$. The remaining conditions include $t=s=x=d=e=0$, $b-2c=2y^2$, $y(b-2y^2)=y(a+2y^2+2)=0$. This gives rows 8 and 9.
* At $u=r=0,\ v\ne0$, set $v=1$. One obtains $y^2+y-1=0$, $4t^2+y+1=0$ and the remaining coordinates of row 7. Only the negative $y$ root is real-compatible. At $v=0$ the test with $s=1$ gives the unit ideal, hence $s=0$.
* At $u=r=v=s=0,\ t\ne0$, set $t=1$. One gets $w=d=0$ and $yR=(x-y)R=0$ with $R=xy+y^2-4$. At $x=y=0$ the extra relations $c^2=e-2c=0$ give row 5. Otherwise $R=0$ and $cx=2y$ exclude $x=0$ or $y=0$. Solving the linear equations for $a,b,c,e$ gives row 6.
* At $u=r=v=s=t=0,\ y\ne0$, set $y=1$. Then $x(2x+1)^2=0$ and $w=8x^2+4x-2$. The $x=0$ case gives row 4. The other case after rescaling to $x=-1$ has $d=e=0$, $a^2b-a-b^3+b+4c=0$ and both $a$ and $a^2-ab+b^2-1$ annihilate $ab+b^2-1$. If the latter were nonzero one would have $a=0,\ b^2=1$, a contradiction. This gives row 3. Finally at $y=0,\ x\ne0$ we get row 2. At $x=y=0$ nonzero $w$ is excluded, leaving row 1.

To check sufficiency the script substitutes the Hamiltonian and a correction for each row into **all** the original word equations, simplifying rational functions or reducing by $4t^2+y+1=y^2+y-1=0$ in row 7. Hence only necessary polynomial consequences of the Gröbner calculations are used. No implicit assertion about taking radicals or ignoring singular parameter values is needed.

## 4. Hierarchy versus local condition

* For row 2 the tested third charge can be identically zero. Indeed take $(-b,-2c,-1,0,0)$ for the correction. This includes the pure PXP point. Passing a padded range-five test has a different implication from passing the minimal-range-three test. In particular it cannot certify Yang–Baxter integrability. The diagonal row also has a zero third charge with the obvious correction.
* For row 3 let $U=(-1)^{\sum_i (n_i+n_i n_{i+2})}$. Its action on a single flip is multiplication by $-(-1)^{n_{i-2}+n_{i+2}}$, exactly the amplitude of this row. The undressed Hamiltonian is Eq. (113) of [the source](https://arxiv.org/pdf/2405.15848) with parameter $b$. Conjugate every transfer matrix of its off-critical golden hierarchy by this same $U$. This gives a commuting family with the correct logarithmic derivative, and local charges remain local because these diagonal gates commute and extend support by at most two sites on either side. This identifies the full commuting hierarchy, without requiring a new minimal auxiliary space. The same hierarchy applies on the corresponding undressed line in row 2.
* Row 5 is the constrained nearest-neighbor XXZ hopping model with an independent chemical potential, and row 6 reproduces twice the double golden density up to a scalar with original parameter $-y/2$. For the latter see also the [separate commuting-transfer construction for PC-3636](https://github.com/OpenRSI-Foundation/physics-commons/issues/7878). Row 11 has the structure of the off-critical higher-charge combination in Eq. (191) after changing normalization. These correspondences do not supply general range-five intertwiners.
* In particular the nonzero range-eight charge of row 7 still leaves the Yang–Baxter construction undecided. The table is a list of solutions of one local identity. It is not a list of eleven inequivalent Yang–Baxter systems.

## Appendix · What if the correction can violate the blockade before projection?

Keep $h$ and its density convention as in §1. Now allow **any** correction on five consecutive sites before applying the global projection to its sum. This larger problem also has a complete answer at the level of Hamiltonians. Take the union of the preceding table with the following two spaces, allowing zero entries and overlaps.

| Additional space | Coordinates allowed to vary independently, all others zero |
|---|---|
| Uniform flip plus all diagonal terms | $a,b,c,d,e,x$ |
| Uniform flip and nearest hop plus shorter diagonal terms | $a,b,c,x,t$ |

Both spaces admit a **zero third charge**. For instance $x=t=1$ with all other entries zero now passes, though it fails the compatible test. These extra possibilities do not by themselves provide commuting hierarchies.

### Projected words and the highest ranges

The new part of the certificate is the function `extended()`. The pre-projection word basis on at most five consecutive sites uses identity, $n,+,-$. Among these words discard any with an inadmissible input or output. Projection forces an unchanged neighbor of a change to be empty, so replace the corresponding identity by $p$ and insert an exterior $p$ wherever necessary. These guards are inserted **before taking commutators**. This rule represents $\Pi q\Pi$ on the constrained space. It is valid here because $H$ preserves that space. Strip outer identities and collect reflection-odd, transpose-skew orbits. This gives 23 coefficients, five of the old type, ten with guarded width six and eight with guarded width seven. The same independent-set argument as in §1 proves completeness.

Let $K$ denote the bracket of the total Hamiltonian with the enlarged correction. In the reduced word basis the original equations have width at most eight. If at least one of
$$
 d,e,r,s,u,v,w,z
$$
is nonzero, normalize that coordinate to one. In **each** chart the width-ten equations of $K$ force all eight width-seven coefficients to vanish. These statements are linear row-span tests on the products of couplings and correction variables after the normalization. They never divide by an unspecified coupling. In the four charts $z,r,s,u$ normalized to one, the width-nine equations now force all ten width-six coefficients to vanish as well. For that implication the code includes the products of these rows with the remaining members of the displayed list. This reduces those charts to the compatible classification.

### Remaining charts

Take $z=r=s=u=0$. The width-six coefficients below refer to the following oriented seeds, numbered from zero, with coefficient $+1$ on the displayed word, opposite signs under either individual reflection or transpose.
```text
0 p+-+-p   1 p+-+pn   2 p+-p.n   3 p+p+-p   4 p+p+pn
5 p+p-+p   6 p+p-pn   7 p+p..n   8 p+pn.n   9 p+pp-p
```

* If $v=1$, width nine leaves only seed 0 with coefficient $F$, and gives $dF=eF=wF=0$. For $F\ne0$ substitute $d=e=w=0$ in the full system including that seed. The lex basis contains 1. Hence the compatible test suffices.
* If $v=0$ and $(w,d,e)\ne(0,0,0)$, normalize the first nonzero entry of this triple to one. The width-nine rows imply that only seeds 4, 6, 7, 8 can occur, with coefficients $F(w,w,d,e)$ in that order. For $w=1$ the enlarged system implies $F=0$. In the other two charts it implies $t^2=y^2=0$. They therefore belong to the first additional space.
* If all eight genuine range-five coordinates vanish, the Hamiltonian has range at most four. At $y=1$ the original equations have width at most seven. Width nine forces the seven-site correction to vanish. Width eight, including the consequences obtained by multiplication by $c,t$, then forces the six-site correction to vanish. At $y=0$ the remaining parameters are exactly those of the second additional space.

Finally, on the two additional spaces every surviving word of the **boost alone** fits on five sites after removing only the exterior $p$ guards. There are 18 and 22 oriented words respectively, verified by direct substitution of the vanishing coordinates before any corrections are included. Strip those guards, take the negative of that sum as the raw correction, then project. This cancels the boost identically. This proves sufficiency and explains why allowing larger effective support changes the answer. The argument does not say that every possible correction on these spaces gives a zero charge.

## Reproduction

Use `python -B -I -X utf8 check.py` with SymPy and NumPy. [Output](check_output.txt) includes the ranks, ideal tests and a direct 11-site check on row 7. This last test constructs the full periodic matrices from the original five-site words and their shifts. It checks the commutator both at the stated point and with a detuned spectator amplitude.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
