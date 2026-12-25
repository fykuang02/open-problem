# A quadrupole obstruction in the spin-one XY scar chain

For [PC-9483](https://openrsi.foundation/openrsi-physics/commons/p/PC-009483/) write $E_\pm=S^\pm$, $Z=S^z$ and
$$
H=\sum_{i}\sum_{d\in D_*} j_d\sum_{a=\pm1} E_{a,i}E_{-a,i+d}
       +\sum_i(hZ_i+D Z_i^2).
$$
Here $j_1=J/2\ne0$ and $D_*=\{1\}$ or $\{1,3\}$ with $j_3=J_3/2\ne0$ in the latter case. The ring has $N$ sites. No translation or internal symmetry is imposed on the charge.

**Result.** For the nearest-neighbour chain with $N\ge4$, every conserved operator of range at most $\lfloor N/2\rfloor$ is a linear combination of $I,\sum_i Z_i,H$. At range one omit $H$. This holds for all real $h,D$. With nonzero third-neighbour exchange as well as nearest-neighbour exchange the same classification holds throughout $k\le\lfloor N/2\rfloor$ for $N\ge11$, with $H$ omitted at $k<4$. For $4\le N\le10$ with both exchanges the exceptional rings, coupling conditions and minimum nontrivial ranges are

| Ring size | Couplings | Minimum range |
|---|---|---|
| 4 | $J_3=-J$ | 1 |
| 5 | $J_3=J$ | 2 |
| 6 | $2J_3=J$ | 3 |
| 8 | $J_3=J$ | 3 |

All other rings in this interval obey the same absence of extra charges up to half the ring. Here the Hamiltonian sums over all oriented starts for each positive step as displayed above, even when two terms produce the same physical bond. None of the finite exceptions yields a new local charge at fixed range as the ring grows.

The motivation is the [PXP nonintegrability work](https://arxiv.org/pdf/2403.02335). See also [the bilinear-biquadratic analysis](https://arxiv.org/pdf/2411.04945) and [Sengoku and Watanabe](https://arxiv.org/pdf/2608.17548), who explicitly distinguish the case with all quadrupolar couplings zero after listing their six patterns. I use the leading-length commutator method. The step below keeps four transverse amplitudes, allowing alternating and charged candidates, and eliminates them with a single family of rank-two projections.

## 1. Local basis and leading length

Use a complex basis consisting of the identity, the three spin letters $E_\pm,Z$ and five traceless quadrupoles
$$
P(E_+,E_+),\ P(E_-,E_-),\ P(E_+,E_-),\
P(Z,E_+),\ P(Z,E_-),\qquad
P(A,B)=\tfrac12(AB+BA)-\tfrac13\operatorname{Tr}(AB)I.
$$
The last five have distinct magnetic weights $2,-2,0,1,-1$. They span an invariant subspace under commutation with spin letters, by the product rule and $Z^2+\frac12(E_+E_-+E_-E_+)=2I$. They are independent of the spin letters, as is also immediate from the three-dimensional spin matrices. Use $[Z,E_a]=aE_a$ and $[E_a,E_{-a}]=2aZ$.

Expand $Q$ in tensor words, using the minimal containing interval and traceless endpoint letters. Write $m$ for the largest endpoint separation, so the largest range is $m+1$. In the following assume $m\ge1$ and write $d=\max D_*$. For $d=1$, $m+d\le N/2$. For terms of span $m+d$ the only potential ambiguity of interval orientation is at equality. The boundary commutators have a nonidentity interior letter at the old endpoint, so an interval going the other way between antipodes cannot contribute. Shorter terms have unambiguous orientation. For $d=3$ the supporting gap argument at the end handles the half-ring cases, including $m+d>N/2$.

Let $Q_i$ be the span-$m$ coefficient tensor starting at $i$. The span-$m+d$ equation is a sum of its right extension and the left extension of $Q_{i+d}$. A right extension replaces the last letter $U$ by
$$
\sum_c [U,E_{-c}]\ I^{d-1}\ E_c ,
$$
where juxtaposition denotes successive sites and $I^s$ is a string of identities. The left extension is the mirror operation. We divide out $j_d$. These maps are injective on traceless endpoint letters, since a matrix commuting with both $E_\pm$ is scalar.

The opposite extension always has a transverse outer letter. Projecting the other outer endpoint onto its nontransverse complement and using injectivity shows that **both ends** of $Q_i$ are transverse. Fix their signs $a,b$. Write $R_i$ for the tensor of the $m-1$ intervening sites. Equating extensions gives
$$
b R_i Z I^{d-1}+a I^{d-1} Z R_{i+d}=0 . \tag{1}
$$
Iterating forces $R_i$ to be supported on the length-$m-1$ prefix of the infinite repetition of $I^{d-1}Z$. Indeed the right-padded word extended by any number of copies of $ZI^{d-1}$ has to begin with that many copies of $I^{d-1}Z$. Matching its first appended $Z$ at position $m$ also forces $d\mid m$. Consequently $m=rd$ and on the stride-$d$ sites the only candidate is
$$
C_i E_a Z^{r-1}E_b,\qquad b C_i+a C_{i+d}=0. \tag{2}
$$
Here $C_i=C_i^{ab}$ and all omitted sites are identities.

## 2. Eliminating every $r\ge2$

Project the span-$m$ equation onto words with identities off the stride, numbering the stride sites $1,\ldots,r+1$ from $i$. For $d=3$, an extension by only one or two sites using a third-neighbour bond leaves the previous outer endpoint on a non-stride site, so gives zero. A nearest-neighbour extension by one leaves a traceless commutator there and also gives zero. The internal nearest-neighbour action on (2) necessarily inserts an off-stride letter. Thus the projected calculation uses just (2), its on-site commutators and the full stride extensions of span-$m-d$ terms. Those shorter terms must also have identities at all intermediate non-stride sites. The same description holds immediately for $d=1$.

Fix $a,b$. At span $m$ inspect the following output words. For $l=1$ take
$$
P(E_a,E_{-b})\,E_b\, Z^{r-2}\,E_b .
$$
For $2\le l\le r-1$ take
$$
E_a\, Z^{l-2}\, P(Z,E_{-b})\,E_b\, Z^{r-l-1}\,E_b .
$$
Each has a quadrupole at $l$ followed by a transverse letter at $l+1$. The last letter is always $E_b$. A superscript zero on a string means the empty string.

For $l<r-1$ let $u_l(i)$ be the coefficient in the shorter tensor of the word obtained by deleting the last $Z$ immediately before the final $E_b$. Set $u_{r-1}(i)=0$. The following equations result, with the second line used only when $r\ge3$:
$$
\begin{aligned}
0&=b C_i+2b u_1(i),\\
0&=b C_i+2b u_l(i)+2a(1+{\bf1}_{l=2,\ a=-b})u_{l-1}(i+d)
\qquad(2\le l\le r-1).
\end{aligned}\tag{3}
$$

Here are the individual contributions to $[Q,H]$, after dividing out $j_d$.

* The only internal bond that can give the displayed two-letter defect is $(l,l+1)$. With $U=E_a$ or $Z$ at $l$ and $Z$ at $l+1$, the term of the tensor commutator with a quadrupole on the left is $P(U,E_{-b})\otimes[Z,E_b]$. This gives $b C_i$. For $l=1$ the magnetic weight of the displayed quadrupole fixes $a$ once $b$ is fixed. On-site terms cannot simultaneously produce the two altered letters.
* Right extension into $Z E_b$ requires $[E_b,E_{-b}]=2b Z$, and no other basis letter gives a $Z$ component. At $l=r-1$ the required ending is $E_b E_b$. No $[U,E_{-b}]$ has an $E_b$ component, so there is no shorter term on this end.
* Left extension cannot produce the first word, whose first letter is a quadrupole. For $l>2$ it requires $[E_a,E_{-a}]=2a Z$. For $l=2$ the unique possible source quadrupole is fixed by magnetic weight, and
  $$
  [P(E_a,E_{-b}),E_{-a}]
    =2a(1+{\bf1}_{a=-b})P(Z,E_{-b}).
  $$
  This proves the third contribution including the factor of two for equal letters inside the quadrupole.

If $r=2$, (3) already forces $C_i=0$. Otherwise the first equation yields $u_1(i)=-C_i/2$. Using the shift rule (2), the following equations successively require
$$
u_l(i)=-\tfrac12(l+{\bf1}_{a=-b}) C_i\quad (2\le l\le r-1).
$$
The terminal value is zero, so every $C_i$ vanishes. This rules out a leading term of span $m\ge2d$.

## 3. The residual short terms

Only $m=d$ remains if the charge is not one-site. On the bond $(i,i+d)$ look at the output with a quadrupole on the first end and $Z$ on the second, identities elsewhere. The same-bond commutator gives
$$
\sum_{a,b}2b C_i^{ab}P(E_a,E_b)\otimes Z .
$$
On-site commutators acting on a transverse end of (2) leave the other end transverse. Commutators of one-site terms with the exchange similarly have a transverse end. Shorter extensions for $d=3$ are excluded as in Section 2. The three independent quadrupoles here force $C_i^{++}=C_i^{--}=0$ and $C_i^{+-}=C_i^{-+}=c_i$. By (2), $c_{i+d}=c_i$.

At $d=1$ subtract $(c_i/j_1)H$. At $d=3$ we must first lock the coefficients on different strides. A span-two term would give span five under third-neighbour extension. The span-three term cannot contribute there, since all its third-neighbour extensions from its only two occupied sites have span six or stay on that bond. Equation (1) with $m=2,d=3$ therefore excludes span two.

For span four the contributions are the extensions of the span-one part by third neighbours and of the span-three part by nearest neighbours. Consider the output on sites $i,i+1,i+4$. The left two original sites with unknown span-one tensor are extended to the right, and the known bond starting at $i+1$ extends to the left. Right extension by the third-neighbour exchange is injective. Its unique cancelling tensor on $i,i+1$ is
$$
(j_1/j_3)c_{i+1}\sum_a E_{a,i} E_{-a,i+1},
$$
as follows also from antisymmetry of the commutator on these two bonds. The same span-one tensor extending to the left instead requires the coefficient $(j_1/j_3)c_{i-3}$. Thus $c$ has periods four and three and is constant. Subtract $(c/j_3)H$. The size restriction $N\ge11$ ensures the span-five and span-four equations here cannot wrap into another interval.

In both cases only an on-site sum and a scalar remain. On each nearest-neighbour bond, commutation requires each site's commutators with $E_\pm$ to be transverse. The quadrupole component must therefore commute with both generators, hence vanish. Of the spin letters only $Z$ can occur, and the two coefficients of $Z$ on a bond must agree. These uniform sums indeed commute with the on-site field and anisotropy. This concludes the classification.

## Half-ring ranges in the presence of third-neighbour exchange

For $d=3$ assume $N\ge11$ and write $p=\lfloor N/2\rfloor$. We can allow every $m\le p-1$. For a word with at least two nonidentity letters, a gap means the positive circular distance between successive such letters. Its span is $N$ minus the largest gap. An input word of span at most $m$ needs a gap at least $N-m$.

A nonzero commutator with a bond already occupied at both ends cannot increase the support. If only one end is occupied, a nonzero commutator adds the other end and retains the old end, since a one-site commutator is traceless. Thus in any output of span greater than $m$ we can list every possible source by deleting a single site bonded to a remaining site and testing the input span.

Take a right extension from $A=0,B=m$ to $m+3$, in oriented coordinates. The exterior gap has length $g=N-m-3\ge4$. If all other gaps are strictly smaller, the span is $m+3$ and the containing interval is unique. The final step has length three, so the only potential rival gap of size at least $g$ is inside the initial interval of length $m$. This requires $m=p-1$ and the following sparse input supports.

* At odd $N$, $g=m$ and the support must be $\{0,m\}$.
* At even $N$, $g=m-1$ and the support must be $\{0,m\}$, $\{0,1,m\}$ or $\{0,m-1,m\}$.

All of these support sectors vanish before imposing the leading tensor equation.

1. For $\{0,m\}$ examine the output $\{0,m,m+1\}$ from nearest-neighbour exchange. Its gaps are $m,1,N-m-1$, all strictly below $N-m$. Its only exchange bond is $(m,m+1)$, since $m\ge4$. Deleting $m$ leaves separation $p>m$. Thus the unique source adds $m+1$ from $m$. Its coefficient map is injective because $j_1\ne0$ and only scalars commute with both $E_\pm$.
2. For $\{0,1,m\}$ at even $N$ examine $\{-3,0,1,m\}$ from third-neighbour exchange. The cyclic gaps are $3,1,p-2,p-2$, all below $p+1=N-m$. The only exchange bonds are $(-3,0)$ and $(0,1)$, using $p\ge6$. Deleting $0$ gives maximum gap $\max(4,p-2)$, deleting $1$ gives maximum gap $p-1$, and $m$ has no incident bond. Thus only deletion of $-3$ works. Injectivity with $j_3\ne0$ eliminates this support. Reflection eliminates $\{0,m-1,m\}$.

The same argument covers left extensions. On a formal interval of length $m+3$ in bond units, any extension whose exterior gap fails to be uniquely largest therefore has zero input coefficient. This holds separately for each extension into such an output. For all other outputs the interval is uniquely determined and only full third-neighbour extensions of span-$m$ inputs can reach its two ends. Consequently the same right-plus-left tensor equation holds on each formal interval, including its zero components, and gives (1).

For (3) the tested words have internal gaps exactly three and exterior gap $N-m>m$. A shorter source can only add one of the two outermost sites, as deletion of an interior site leaves span $m$. Each endpoint has just its inward stride neighbour as an available bond partner on the support. A source already of span $m$ must have the established stride form, so the internal-bond calculation is unchanged. In the residual calculation at span three, the maximal third-neighbour extension has gap at least $N-6\ge5$ against internal gaps at most three. Its span six is unique. The same applies to the span-five and span-four tests on the shorter terms. This justifies the classification for all $N\ge11$ and $k\le\lfloor N/2\rfloor$.

### An exceptional small ring

At $N=8$ with $J_3=J\ne0$ the sixteen distinct exchange bonds form the complete bipartite graph $K_{4,4}$ between the even and odd sites. The transposition of sites $0$ and $2$ preserves this weighted graph and both uniform on-site sums. Its unitary swap is conserved with range three. Its matrix element between states differing by $|+,-\rangle\leftrightarrow|-,+\rangle$ on those two sites is one, whereas the identity, total longitudinal spin and $H$ have zero matrix element there. This finite-ring exception does not produce a fixed-range charge for growing $N$.

## Rings of four through ten sites

This appendix uses $u=j_1\ne0$ and $v=j_3\ne0$ in the convention of the main argument and takes the maximum allowed span $m=\lfloor N/2\rfloor-1$ throughout. Write $Q_S$ for the component supported exactly on $S$, traceless at each of its sites. For example $024$ denotes the support $\{0,2,4\}$. Translations and reflections of each argument apply independently of any symmetry of $Q$.

Begin with all supports of sizes two through $m+1$ and span at most $m$. Form every extension to an output $W$ of span larger than $m$. If only one ordered bond $(a,b)$ is available to produce $W$ from a still viable support $W\setminus\{b\}$, eliminate that support by injectivity at $a$. Repeat to exhaustion. Equivalently, for each $W$ try each deletion and count the bonds to the deleted site from the remainder, ignoring eliminated remainder supports. Only supports of size at least two need be included since the tested outputs have at least three sites. Duplicate physical bonds at $N=6$ count once with coefficient $2v$. The following finite list is reproduced by $\texttt{small\_survivors}$ in the script.

| $N$ | remaining supports up to translation |
|---|---|
| 5 | 01 |
| 6 | 01, 02 |
| 7 | 01, 02, 012 |
| 8 | 01, 02, 03, 0123 |
| 9 | 01, 03 |
| 10 | 01, 03, 024, 0124, 0234 |

Useful observations follow directly from the local basis. Commuting with both $E_\pm$ at any occupied site kills a support sector. A traceless letter whose commutators with both $E_\pm$ are transverse must be proportional to $Z$. Indeed, its quadrupole part has commutators in the quadrupoles, so it must itself commute with both generators and vanish. The $E_\pm$ coefficients would generate $Z$ and hence vanish too. Also a tensor commuting with $E_{\pm,i}+E_{\pm,j}$ that is transverse at $i$ must vanish. Project its commutator onto $Z_i$ to see this for each sign.

### Sites 8, 9 and 10

For $N=10$ the last three supports $S$ in the table each have these two tests. The output $S\cup\{5\}$ can only arise by adding $5$ on bonds from $2,4$. Likewise $S\cup\{9\}$ uses bonds from $0,2$. Hence $Q_S$ commutes with $vE_{\pm,2}+uE_{\pm,4}$ and $uE_{\pm,0}+vE_{\pm,2}$. Taking opposite-sign commutators gives a nonzero multiple of $Z_2$, then both $E_{\pm,2}$. This kills the sector.

For $N=8$ suppose $u\ne v$. Set $S=0123$. The tests adding $5$ and $6$ give commutation of $Q_S$ with $E_{\pm,0}+E_{\pm,2}$ and $E_{\pm,1}+E_{\pm,3}$ respectively. The output $01234$ arises from $0123$ by adding $4$, or from $1234$ by adding $0$. In the second case site $0$ is transverse. Projecting to the other letters at $0$ in the first contribution shows that each
$$
 [Q_S,vE_{\pm,1}+uE_{\pm,3}]
$$
is transverse at $0$. Each commutes with $E_{\pm,0}+E_{\pm,2}$ and therefore vanishes. Combined with the unweighted sum this gives commutation with $E_{\pm,1}$, eliminating the support.

After those eliminations (with $u\ne v$ at size eight), supports $01,03$ must be transverse at both ends. Indeed the output $014$ only uses $01$ and $14$, by adding $4$ and $0$ respectively via site $1$. Projection of either outer end onto its nontransverse complement and injectivity on the middle site give the assertion at those ends. Use reflections for the others. Now project the two-site equations onto a quadrupole and $Z$ as in Section 3. No longer words remain and the extra support $02$ at size eight has no internal bond. Thus each bond term has the exchange form with some weight $c_{ij}$. In the output $012$ project onto $Z_1$. This forces the two neighbouring exchange weights equal by antisymmetry of the shared-site commutator. Any term on $02$ would add a transverse letter at $1$. The output $014$ then forces the same ratio of charge to Hamiltonian weight for all third-neighbour bonds and nearest neighbours. Subtract this multiple of $H$. At size eight the residual $02$ must commute with $E_{\pm,0}+E_{\pm,2}$ from adding $1$ and with $vE_{\pm,0}+uE_{\pm,2}$ from adding $3$. Hence it is zero. Only the one-site equations remain.

### Sites 5, 6 and 7

At $N=7$ the $012$ support must commute with $E_{\pm,0}+E_{\pm,1}$ and $E_{\pm,1}+E_{\pm,2}$ by adding $4$ and $5$. The overlapping-site commutator eliminates it. At output $024$ the only sources are $02$ adding $4$ from $0$ and $24$ adding $0$ from $4$. The latter term is transverse at $0$, so the $02$ component must have a letter at $0$ whose commutators with both spin generators are transverse. This forces $Z_0$, and reflection gives $Q_{02}\propto Z_0Z_2$. Test output $013$ and project onto $Z_3$. The $01$ term adds a transverse letter at $3$, and among contributions from $13$ only the one adding $0$ from $1$ retains $Z_3$. Thus $Q_{13}=0$, and then the remaining source $01$ also vanishes.

At $N=6$ the same output $013$ has only $01$ adding $3$ from $0$ or $13$ adding $0$. Thus the commutators at $0$ in $Q_{01}$ must be transverse. As above $Q_{01}\propto Z_0Z_1$, using also reflection. On the physical diameter $03$ no support $03$ is allowed. Only one-site terms can contribute to precisely this support, since the other two-site words cannot create a different two-site word. Hence the on-site letters must be proportional to $Z$. In the nearest-neighbour pair equation the commutator of $Z_0Z_1$ with exchange has a nonzero quadrupole-times-transverse projection, with no other such contribution. Thus $Q_{01}=0$. The remaining $02$ sector commutes with $E_{\pm,0}+E_{\pm,2}$ from adding $1$ and $2vE_{\pm,0}+uE_{\pm,2}$ from adding $3$. This forces zero unless $2v=u$.

At $N=5$ the $013$ test gives commutation of $Q_{01}$ with $E_{\pm,0}+E_{\pm,1}$. At output $012$ the source $12$ adds a transverse letter at $0$. Therefore $[Q_{01},vE_{\pm,0}+uE_{\pm,1}]$ is transverse at $0$. If $u\ne v$, subtract the collective commutator to see that $[Q_{01},E_{\pm,1}]$ is transverse at $0$. The nontransverse part of $Q_{01}$ at site $0$ then commutes with both $E_{\pm,1}$, so vanishes. A tensor transverse at $0$ and commuting with the collective pair is zero.

The exceptions $u=v$ at $N=5,8$ and $u=2v$ at $N=6$ have uniform exchange graphs $K_5,K_{4,4},K_{3,3}$ respectively. Swaps within a class of equivalent sites give extra charges, using $01$ for five sites and $02$ for the bipartite graphs. The same matrix element as in the eight-site example distinguishes these operators from the trivial span, since a single exchange changes either site's spin by only one. On four sites the effective nearest-neighbour coefficient is $u+v$. Its vanishing leaves a sum of one-site terms and conserves $Z_0$, otherwise the nearest-neighbour proof applies.

For the minimum ranges in the table, whenever the exchange graph is connected and nonzero the one-site argument leaves only total $Z$ and the identity. At eight sites even for equal couplings, if the range is at most two, $014$ has only the source $01$ adding $4$. Hence this two-site support vanishes. At six sites the argument excluding $01$ was independent of the ratio of the two nonzero coefficients. Thus both bipartite examples first allow an extra conserved operator at range three. At four sites when $u+v=0$, the individual $Z_i$ are conserved independently of both on-site couplings.

For completeness, if the same oriented formulas are applied to $N=2,3$, only the one-site question arises. For $N=3$ the step-three exchange becomes a uniform one-site term proportional to $2I-Z^2$, leaving the nearest-neighbour one-site proof intact. For $N=2$ both steps give the same exchange, so the two-site graph is connected unless $u+v=0$, in which case individual $Z_i$ again qualify.

## Reproduction

The support check enumerates all inputs translated to start at zero for $11\le N\le29$, tests both reflected sparse probes and verifies the eight-site graph. The proof for arbitrary $N\ge11$ is the gap argument above.

[check.py](check.py) uses exact spin matrices to check the projections and explicitly tests the resulting elimination matrices through $r=16$. See [output](output.txt). The proof uses the symbolic recurrence for arbitrary $r$.

Run **python -I -B -X utf8 check.py** with SymPy to reproduce the [local checks](output.txt).
