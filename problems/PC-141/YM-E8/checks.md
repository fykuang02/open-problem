# Verification protocol

Run [verify.py](verify.py) to execute three independent tests of the mathematical claims on finite models. The last two use a common routine for interval matrix powers. The [complete output](check_output.txt) records the inputs identifying each case. No gauge ensemble or continuum data are used.

## 1. Exact sums over paths

[verify_slab.py](verify_slab.py) uses three levels and a cyclic label of order 2 or 3. The neutral kernel is a mixture of a global refresh, a refresh within the partition into the first two and the last level, and the identity. Its eigenvalues are $1,1/4,1/8$. Label retention is possible only between the first two levels. The leading charged modulus therefore varies across levels. The order-three case tests conjugate complex characters.

- At $M=5$ the script sums all $6^5$ and $9^5$ rooted cycles, then compares every prefix probability through two steps with the closing formula.
- At $M=128$ it uses exact matrix powers and enumerates every prefix of length $s=0,1,2$. It checks all 18 combinations of group, slab and filter degree $k=1,2,3$ against (9). All 18 bounds are below 1. The short-period estimates can exceed 1 and are left uncapped in the output.
- Both runs check detailed balance, the eigenbases, character sums, the variance and coefficient bounds, and the real endpoint identity. All comparisons are rational. The square root in (9) is handled by squaring the nonnegative part after subtracting the first term. Decimal output in this section is for orientation only.

## 2. Very long periods

[verify_chain.py](verify_chain.py) tests the chain of [§1](examples.md) with two labels, $h=2$, $s=0$, $b=1/(16n^2)$, $a=1-1/n-b$, $z=b/a$, $M=1/p_n$. The latter is the integer geometric sum with ratio $16n^2-16n-1$ through power $n$. This was the first example used to test the order of the one-slice obstruction. It differs from the optimized construction in §3. All six cases satisfy $H(2)<1.5$.

For a nonnegative matrix encode each entry on a grid with denominator $2^B$, rounding down and up. For powers up to period $M$ we use $B=2\,\mathrm{bitlength}(M)+96$ or choose the bit length of the individual power where indicated in the code. All products are monotone in nonnegative entries. At each binary powering step the two full dot products are computed with unbounded integers and rounded outwards once. Induction encloses every entry. The normalization divides lower diagonal bounds by the upper trace and conversely. Widths are checked after rescaling and before printing. The printed intervals are rounded outwards.

At $n=4,6$ the code also constructs the full signed kernel directly, verifies its projected heat trace and compares the labeled diagonals and distances with the sector calculation. For $n=4,6,8,12,16,24$, strict signs of every level excess prove that the level-zero event attains total variation in these finite tests.

## 3. A positive-length slab near the optimizing energy

[verify_sharp.py](verify_sharp.py) tests $D=2,8$, $h=2$, $n=4,9,16$ and $s=2n$. Set $z=1/(64n)$, $a=1-3/(8\sqrt n)$, $b=az$. The script brackets the root $C_D$ of $C\exp(1+C)=D-1$ by 74 rational bisections. Every branch uses the Taylor series through degree 44 with a geometric upper bound on the remaining positive terms. With the lower endpoint $C_-$ it takes $M=\lfloor(1+C_-)/(az^n)\rfloor$. The finite tests use a rational approximation to the optimizing parameter. The analytic construction uses the exact root and works for every large period.

Write $S$ for the mixed neutral matrix and $A$ for the mixed nontrivial block padded by zero. For equal labels put $B_j=S^j+(D-1)A^j$, and for different labels put $B_j=S^j-A^j$. These are $D$ times the corresponding transition entries. At each ordered level pair $i,l$ and label relation of multiplicity $m$ (1 or $D-1$), the contribution to twice the variation is

$$
 \frac{m}{D}B_s(i,l)\left|B_{M-s}(l,i)/Z(M)-p_i\right|.
$$

This follows by summing over the starting label in the closing identity. All subtractions use opposite interval endpoints. The script checks the sign inside the absolute value at every pair, separately for both label relations. The only positive excess is at equal labels with $i=l=0$, proving equality with the event of (16) in the six tests. Event and total variation are both enclosed after multiplication by $M/(2n+s)$. This scaling is a diagnostic of the two contributions in (16). The leading coefficient in (2) is asymptotic and need not bound these finite rescaled numbers.
