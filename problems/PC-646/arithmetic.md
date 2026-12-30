# Finite certificates and error bounds

This is the numerical part of the [two-copy comparison](README.md). All inputs are specified rationals or integer lists. The computed quantities test sufficient inequalities on finite graphs. They do not estimate an infinite-volume critical temperature from finite-size data.

## Inputs and replay

Use Xinyi Bai's [certificate.json at the fixed revision of #8404](https://raw.githubusercontent.com/wwwbxy123/physics-commons-solutions/60de687e474c616cc0d6d96372c62b27e7dae640/pc-646/certificate.json) as an input file. Only its first list of shapes, boxes and branching data is used. Its SHA-256 is
~~~text
841689f1249b1fe20abe8b867debc5fe8f93e8a30cd5d78ac0b6756bba5ebce1
~~~
The interval, periodic model and two-copy test are specified here. No numerical assertion from the upstream checker is read. Use Python 3.11 or later with NumPy. The second run checks the rectangular inequalities with arbitrary-size integers and can take considerably longer.

~~~text
python -I -B -OO verify.py certificate.json
python -I -B -OO integer_boxes.py certificate.json
~~~

The scripts read the file and perform no network access. [verify.py](verify.py) uses binary64 for the rectangle step alone and exact integer enclosures on the patches and torus. [integer_boxes.py](integer_boxes.py) shares the combinatorial inputs, symmetry checking and prefix indices. It uses a separate fixed-point interval implementation of the transfer. The latter also accepts a list of pair names after the path for partial replay.

## Rectangles

Write $D_{ij}$ for the displacement $(i,j)$ with $0\le i\le j\le3$, $j\ge1$. Put the lower point at $(\lfloor(W-1-i)/2\rfloor,\lfloor(L-1-j)/2\rfloor)$ in the rectangle $[0,W-1]\times[0,L-1]$. Enumerating all translated orientations through the first point and retaining those through the second gives the full list. The coordinate minima of each orientation are set to zero. A pair shape contributes $2c_Q$ to the mixed difference. Each larger shape contributes $c_Q$ times the unanimity indicator of the remaining sites $T$.

Use the input seeds and full binary trees. At a node let $a,d$ be the sites assigned plus and minus. The checker verifies coverage of all seed patterns by rectangle symmetries preserving the pair, site list as a set, seed set and weighted residual list, together with sign reversal. Each internal node assigns an unassigned site both ways in preorder, plus subtree first. A mixed $T$ contributes zero. Count all remaining weights in an upper bound $U$. A partly assigned $T$ with plus assigned can pay only when every free site in $T$ is plus. For an opposite demand on a common free site, remove equal amounts from these two demands and reduce $U$ by the amount removed from **one** demand. Each piece of weight is used at most once. This bounds the sum for every completion, irrespective of pairing order.

Write $D(m)$ for the mixed log difference of the single-layer partition function with the other sites in $m$ at zero field and all remaining other sites at $2\beta$. Use fields zero and $2\beta$ at the two test sites in forming the difference. GHS gives $D(a)+D(d)$ as a lower bound for the two terms of $D_{xy}M_P$ at every completion since either copy's zero-field set can only grow. Skip $U=0$ by FKG. The exact coverage counts with strictly positive right hand side are as follows.

| Pair | Box | Distinct masks | Tested leaves | Equal subdivisions |
|---|---|---:|---:|---:|
| D01 | 7 by 8 | 48246 | 28444 | 2 |
| D02 | 7 by 9 | 21664 | 13533 | 5 |
| D03 | 7 by 8 | 364 | 202 | 10 |
| D11 | 8 by 8 | 86427 | 51415 | 3 |
| D12 | 8 by 9 | 6821 | 3601 | 9 |
| D13 | 8 by 8 | 77 | 50 | 12 |
| D22 | 7 by 7 | 203 | 242 | 12 |
| D23 | 7 by 8 | 9 | 5 | 6 |
| D33 | 8 by 8 | 48 | 28 | 5 |

At $q=\exp(-2\beta)$ normalize each partition function by the weight of the all-plus configuration. Its remaining terms are $q^k$ where $k$ counts disagreements, including plus boundary bonds, plus twice the number of down spins at high-field sites. The normalization cancels in the mixed difference. A row word $w$ has ones at down spins. Its horizontal cost is the number of set bits of $w\mathbin{\rm xor}(2w)$, including both ends. If $z$ marks the sites with zero field, add twice the number of ones in $w$ outside $z$. Top and bottom cost one per down spin. Across a cut apply $W$ two-by-two matrices with diagonal $1$ and off-diagonal $q$, one per bit. The two halves include one test site each. Sorting common row prefixes from the two outsides avoids recomputing identical positive sums. The cut bond matrix is included on the first half only. Taking four dot products allows both field choices at the two sites.

### A closed interval from convexity

Write $D=\log P-\log Q$ with $P=Z_{00}Z_{11}$ and $Q=Z_{01}Z_{10}$. Both logs are convex in $\beta$ by the positive exponential sums. On a subinterval $[u,v]$ of length $h$ take samples at $u-h,u,v,v+h$. Denote the four numerator samples by $L,A,C,R$, and the two central denominator samples by $B,D'$ respectively. Use the chord upper bound for $\log Q$. For $\log P$ use the continuation of the left exterior secant on the first half and of the right one on the second half. Taking both endpoints of each affine difference gives
$$
 e^{2D(\beta)}\ge
 \min\left\{\frac{A^2}{B^2},\frac{C^2}{(D')^2},
 \frac{A^3}{LBD'},\frac{C^3}{RBD'}\right\}.                    \tag{4}
$$
This avoids both logarithms and derivatives in the certificate. Use the table of subdivisions on the **whole** interval $[43627/100000,4366/10000]$. For each leaf the product of (4) for its two masks must exceed $\exp(2U)$.

### Arithmetic on the rectangles

For the integer replay use units $2^{-80}$. Enclose $q$ by the exponential routine below, rescaled outwards. Form the two tables of powers by multiplication and directed rounding. Round down or up after each row multiplication and after multiplying by $q$ in a cut matrix. All operands are nonnegative and all additions exact. Dot products use unshifted integers with common denominator $2^{160}$. Each product of two partition functions thus has the same denominator, which cancels in (4). Evaluate every fraction with numerator rounded down, denominator rounded up and the final quotient floored in units $2^{-80}$. Multiply both lower bounds and the lower bound for $\exp(-2U)$ and compare with one, by integer cross multiplication.

For the fast replay use ordinary binary64 addition, subtraction, multiplication and division rounded to nearest. Set $\eta=2^{-52}$ and count one factor $(1+\eta)^{\pm1}$ per rounded positive operation. The rational check on $q$ gives relative error at most $\eta$ by bounding the positive series for $e^{2\beta}$ through order 34 with tail smaller than the last term. Allow two factors per initial $q$. A path through a partition sum has at most $4WL+W+L\le305$ powers of $q$. Allow three factors per power including construction of the row tables, 72 factors for additions in cut matrices, 11 for row and dot-product multiplications and 256 for the final sum. Positive sums inherit the larger of the input budgets plus their own rounding. Fewer than 1,300 factors suffice for each partition function. All nonzero partial path weights exceed $(1/3)^{305}$ before rounding. Partial sums are bounded by $2^{72}$, and the normalized full sums are at least one. Intermediate ratios and products in (4) stay many orders of magnitude inside the normal range, even using the crude bounds on the full sums. Allow 16,000 factors for (4), and 33,000 for the product of two masks.

The exact argument $2U$ lies in $[0,1/2]$ and is dyadic. Positive Horner evaluation through order 16 has a budget of 48 factors, and the tail is below $2(1/2)^{17}/17!<2^{-63}$. The extra multiplier $1+2^{-34}$ on its value exceeds these combined relative errors, including the final rounding. The test is strict. The smallest displayed surplus of the fast replay exceeds $1.42\cdot10^{-6}$.

## Integer exponentials and energies

In units $2^{-120}$ we need a lower integer for $\exp(-x)$ with error at most two units. For $x\ge120$ use zero. Otherwise divide $x$ by 512 to obtain $y\le1/4$. The positive Taylor sum for $\exp y$ through degree 36 and that sum plus its last term bound the answer by the geometric tail estimate. Invert by directed integer division, square nine times with outward rounding at 140 bits, and drop 20 bits outwards. The width is checked on every call.

For $\exp(-n/d)$ split $n$ into bytes and multiply precomputed lower bounds for each byte in its position. All factors are at most one. A factor costs at most two units, a floor multiplication at most one. At most ten bytes are allowed. The patch computation uses at most seven bytes for one part and a single additional exponential and floor multiplication. **32 units per configuration** suffice throughout.

Represent the 12 boundary bits first, then 13 interior bits, in lexicographic order within each set. Here a one denotes a plus spin. Generate all nonempty intersections of translated shapes with the patch that have at least two sites. Use the side subtraction in the proof. The signed powers of two that multiply $c_Q$ are exact in binary and have denominators dividing $2^{16}$. Thus the list of unanimity terms has integral weights in units $2^{-48}$. The sum of absolute combined weights is checked below $2^{48}$, so the signed 64-bit subset sums cannot overflow. For a fixed boundary word, keep a term on the plus list if its boundary support is all plus, and on the minus list if all minus. For each list sum over all interior support subsets of the word or its complement respectively. This is the elementary subset transform, adding the zero-bit half into the one-bit half in each coordinate. It gives the exact energy $Y$ due to the hyperedges.

Shift the first exponent by $-36b-1$ and the second by $-20$. These constants are independent of all spins. Use $\exp[-b(36-\sum_e\sigma_e)]\exp[-(1-Y)]$ for the first and $\exp[-(20-\sum_eK_e\sigma_e)]$ for the second. Orbit sums have absolute values at most eight and all $K_e<1/2$. The exponents are nonpositive. The two patch sums over 8,192 configurations have error at most $E=8192\cdot32$ each in the stated units.

## Sign test and torus

The square symmetries and global sign identify 298 boundary classes. The same simultaneous operations on the flip pattern $t$ and support $S$ reduce (1) to 297 nonconstant flip representatives, each with 1,024 even supports of odd intersection. Complementing the flips leaves the constraint unchanged for even supports. The Walsh transform uses addition and subtraction on integer products. The character convention agrees with spin products on even supports. In every row subtract
$$
 4096 E\,(\max W_{\rm lo}+\max V_{\rm lo}+E)
$$
from each required coefficient and add it to the empty coefficient when normalizing. The smallest certified normalized value exceeds $9.0902\cdot10^{-12}$, at masks 1633 and 4071. The original mixed-difference test fails at boundary base word 4 with bits 0 and 1 variable, by cross multiplication with the opposite bounds. This is also an indexing check on the separation between the two tests.

For the torus use coordinates $(x+y,x-y)$ modulo six with matching parity. The 18 vertices have 36 bonds represented by the six patch orbits, translating the coordinate origin with the patch. For each endpoint record the two floor quotients before reduction. A twist changes the sign according to the parity of the difference of the selected quotients. Pin one spin by symmetry and sum all $2^{17}$ words for each twist. The same exponent shift $-20$ works. Subtract the three upper twisted sums from the lower untwisted sum and divide by the upper untwisted sum. The result exceeds $1.4033866\cdot10^{-7}$.

## Choice of the candidate

Starting with the first published shape family, we evaluated the new signs with the previous planar couplings. We then linearized the sign tests and the torus surplus in the six couplings and the slab endpoint, adding violated constraints to a small linear program. Rounding inwards produced the seven rationals in the main text. Optimization, its precision and any claim of optimality play no role in the verification.
