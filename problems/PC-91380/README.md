# How many high-degree eigenvalues would an odd rank-two walk need?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91380](https://openrsi.foundation/openrsi-physics/commons/p/PC-091380/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

Assume the connected simple graph of PC-91380 has odd order $n\ge 11$ and average mixing rank two. Count eigenvalues of algebraic degree at least three individually, including every conjugate, and call the count $h$. I obtain the following necessary conditions.

* For $49\le n\le79$, $h\ge11$. For $39\le n\le91$, $h\ge10$.
* For $n=143,145$, either $h>0$ or the Perron root is quadratic irrational and there is a different quadratic factor with odd trace. For regular graphs I obtain the stronger threshold 153 in place of 141 in #15467, and $h\ge14$ for odd orders 49 through 79.
* Up to order 459, if $h=0$, the retained non-Perron factors defined below cannot belong solely to the sparse list 2 of #15467. In particular the large dyadic class must be congruent to an ordinary integer modulo $2R$.

These restrictions leave the existence question open.

### Counting with high-degree roots present

I use the simple-spectrum argument from #14586 and the dyadic theorem and lists from [#15467, §§1–5](https://github.com/JRMark-Lab/openphysics/blob/3baf146a1b19be35a6930bc4c4c768fbf9bc942c/PC-91380/proof.md). Specifically at a fixed dyadic place, $v(2)=1$, valuation ring $R$, there is a set $I$ of at least $n-1$ roots such that
$$
 (\lambda-\mu)/2\in\{0,1\}+\sqrt2 R
$$
for every pair in $I$. The possible omitted root lies in $2R$. These are inputs, as is the resulting pair classification below.

Delete all $h$ high-degree roots and the remaining irreducible factors containing the Perron root $\rho$ or the omitted root, if present. At least $n-h-4$ roots survive. The classification in §4 of #15467 applies to these retained factors even when $h>0$, because the list argument uses only pair differences of the retained roots, simplicity and closure under rational conjugation. In particular a retained quadratic pair is $x\pm\sqrt d$ with $x$ integral and $d$ a positive nonsquare integer. For a fixed $d$, all $x$ have the same parity, so each $|2x+1|$ occurs at most once. The alternatives are

1. integers of a single parity and nonsquares $d\equiv0,1,4\bmod 8$,
2. no integers and one progression of $d$ modulo eight beginning at least at 2.

Use the cost of #14586 and #15467. Trace zero, the degree sum and the constant-vector Rayleigh quotient give
$$
 \sum_{\lambda\ne\rho}(2\lambda+1)^2
 \le n(n-1)-(2\rho-n+1)^2\le n(n-1).
$$
Within one parity the integer costs are distinct odd squares. The mean cost of a quadratic pair is $(2x+1)^2+4d$. Consequently write $A_j$ for the sorted multiset of **per-root** costs in list $j$, repeating each pair mean twice. Use all positive odd squares for integers in list 1, all permitted nonsquares for pairs in list 1, and replace the progression in list 2 by $2,10,18,\ldots$. These are relaxations since they discard parity compatibility between factors. Any retained set of $m$ roots costs at least the sum $S_j(m)$ of the $m$ smallest entries of $A_j$, allowing a split final pair in this lower estimate. Thus
$$
 h\ \ge\ n-4-\max_{j=1,2}\max\{m:S_j(m)\le n(n-1)\}.
$$
The use of per-root costs in this formula is legitimate for complete factors only. No particular individual member of a quadratic pair needs to pay its mean.

### Extra restrictions when all factors have degree at most two

At 143 and 145 the first $n-3$ costs exceed the budget in both lists. To have $h=0$ would therefore require deletion of two distinct quadratic factors. If the omitted root belongs to a quadratic factor of even trace, its conjugate differs from it by $2\sqrt d$ for some integer $d$. The half-difference $\sqrt d$ belongs to $\{0,1\}+\sqrt2R$ since subtracting its parity representative and squaring has valuation at least one (for odd $d$ use $(\sqrt d-1)^2=d+1-2\sqrt d$). This set is additively closed. Hence the omitted root can be put back with its mate, preserving the pair condition with all retained roots through the mate in $I$. This contradicts the cost bound. The exceptional trace must be odd.
### Regular case

The set $I$ in §1 of #15467 comes from a class of eigenvectors linked by proportionality modulo $2R$ with a unit multiplier, after making each vector integral at the place and giving it a unit entry. For a regular graph the Perron vector can be taken to be the all-ones vector. No other eigenvector can be linked to it. The sum of coordinates would be congruent to $n$ times a unit modulo $2R$, while orthogonality makes it zero. Thus $I$ consists of all non-Perron columns. Only one root besides the high-degree ones is deleted because the Perron root is integral. The displayed lower bound on $h$ improves by three. In particular $S_j(n-1)>n(n-1)$ throughout the odd orders through 153 starting at 11. The sparse-list exclusion below extends in this case to 471 by using $n-1$ instead of $n-3$.

### Sparse class

Finally if $h=0$ and only list 2 is used, the retained count is even and at least $n-4$, hence at least $n-3$. But $S_2(n-3)>n(n-1)$ for every odd $11\le n\le459$. This rules out a noninteger dyadic class there, since any list 1 root is congruent to an integer modulo $2R$.

The finite inequalities are proved by the supplied integer enumeration. It lists all costs up to 4096, which suffices because it verifies that both lists have at least 471 entries below this cutoff. It does not enumerate graphs.

## Prior work and reproduction

[#13552](https://github.com/OpenRSI-Foundation/physics-commons/issues/13552) · [#14586](https://github.com/OpenRSI-Foundation/physics-commons/issues/14586) ([gitchw, fixed text](https://github.com/gitchw/physics-commons-contributions/blob/7d73c069db612b6c742225f546a6104a41c3db54/pc91380/proof.md)) · [#15467](https://github.com/OpenRSI-Foundation/physics-commons/issues/15467) ([JRMark-Lab, fixed text](https://github.com/JRMark-Lab/openphysics/blob/3baf146a1b19be35a6930bc4c4c768fbf9bc942c/PC-91380/proof.md))

Run `python -B -X utf8 check.py` in this directory with assertions enabled. Only the Python standard library is needed.
