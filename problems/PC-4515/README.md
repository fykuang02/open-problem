# An exact neighbourhood of the binary triangle boundary at every symmetric Finner point

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4515](https://openrsi.foundation/openrsi-physics/commons/p/PC-004515/). Related discussions include [#3244](https://github.com/OpenRSI-Foundation/physics-commons/issues/3244) · [#3268](https://github.com/OpenRSI-Foundation/physics-commons/issues/3268) · [#3257](https://github.com/OpenRSI-Foundation/physics-commons/issues/3257) · [#3270](https://github.com/OpenRSI-Foundation/physics-commons/issues/3270).

Let $p,q,r$ be the probabilities of a chosen sign on one specified party, both of a specified pair and all three respectively, assuming permutation symmetry of the data only. For the plus sign they are $(1+E_1)/2,(1+2E_1+E_2)/4,(1+3E_1+3E_2+E_3)/8$. Put $w=q-r$.

**Result.** Fix any $0<a<1$. In some open neighbourhood of $(p,q,r)=(a^2,a^3,a^3)$ a physical law is classical if and only if
$$
 r\ \le\ S^{3/2}+3uS+3u^2-2u^3,\qquad
 u=\frac{w}{1-p},\qquad S=p-2u+u^2 . \tag{1}
$$
Thus at fixed $p=a^2$ the top at small $w\ge0$ has slope $-3a/(1+a)$ in $w$. This top contains full-support points. Below I prove a slightly stronger statement without permutation symmetry of the data.

Equation (1) uses the complement, after relabeling, of the GHZ-side construction (B1) in [da Silva, Pozas-Kerstjens and Parisio](https://arxiv.org/abs/2503.16654). The construction is theirs. The issue is its local extremality against **all** hidden models. [Titov, #3244](https://github.com/DTitovAI/physics-commons-research/blob/d7af33236930333f5ca8d28c3247b012a54d9d7c/pc-4515-triangle-boundary/proof.md) gives an exact general elimination rule and a counterexample to a different, W-side test, also examined by Zhang and Cui in #3268. My aim is a closed elementary patch and a proof that no other finite tables improve its surface near the stated curve. The forbidden-pair and opposite-zero results on PC-11107 ([#3257](https://github.com/DTitovAI/physics-commons-research/blob/422504472d6e8e39d8ca543bae64599e78761e6b/pc-11107-six-cubics/README.md), [#3270](https://github.com/DelicateNorman/pc-11107-dice/blob/bb9e54a9ed4c552cc6e3b446f20245fc4e884eb6/README.md)) concern other restrictions. I make no claim about the size of this neighbourhood or about the rest of the GHZ surface.

## Coordinates and construction

Label **sources** by $1,2,3$. Draw their letters independently. Write $A_{ij}\in\{0,1\}$ for the chosen-sign indicator at the party seeing sources $i,j$. Indices in a triple $i,j,k$ are always distinct. Set
$$
 p_{ij}=\mathbb E A_{ij},\quad
 w_i=\mathbb E[A_{ij}A_{ik}(1-A_{jk})],\quad
 r=\mathbb E[A_{12}A_{23}A_{31}].
$$
These seven numbers determine the output law, since the corresponding pair moments are $w_i+r$. Write $z$ for the six $p_{ij},w_i$. For physical data sufficiently near $z_0=(a^2,a^2,a^2,0,0,0)$ define
$$
 u_i=\frac{w_i}{1-p_{jk}},\quad
 S_{ij}=p_{ij}-u_i-u_j+u_i u_j,\quad
 c_i=\sqrt{S_{ij}S_{ik}/S_{jk}}.
$$
Then $u_i\ge0$, $c_i>0$, $c_i+u_i<1$. Give source $i$ three types $U,C,Z$ of masses $u_i,c_i,1-u_i-c_i$. Join two letters (output one) if either is universal $U$ or both are core $C$. This is called the template below. It realizes exactly $z$: $c_ic_j=S_{ij}$ and a wedge missing the opposite edge requires a universal centre. Its triple probability is
$$
 R(z)=c_1c_2c_3+\sum_i u_i c_j c_k+
 \sum_{i<j}u_i u_j-2u_1u_2u_3 . \tag{2}
$$
Throughout, the sum over $i$ uses the other two indices $j,k$ in either order.

For all physical laws near $(z_0,a^3)$ the test will be $r\le R(z)$. Sufficiency is immediate with one change to the construction. Replace each core by two colours of masses $c_i\cos t,c_i\sin t$, taking mass from type $Z$ as needed. Apart from universal joins use only equal core colours. All $z$ are unchanged, and $c_1c_2c_3$ in (2) acquires the factor $\cos^3 t+\sin^3 t$. For $t$ in a common sufficiently short interval starting at zero this continuously fills a uniform interval below $R(z)$, since $c_i\to a\in(0,1)$. In the symmetric case (2) becomes (1).

## Rigidity at the limiting law

Use the seven-letter reduction of #3244, Section 5, based on finite source cardinality (see also [Rosset, Gisin and Wolfe](https://arxiv.org/abs/1709.00707)). Briefly, put each private seed on a different incident source, ignored by its other party. For a fixed source its conditional eight masses have fixed normalization and fixed opposite marginal. Their mean is a combination of at most seven conditional columns by the dimension-six convex hull bound. The mean lies in the actual convex hull by restriction to supporting planes if needed. Repeat for each source, retaining deterministic tables.

On letters of positive probability, weighted matrices $M_{ij}$ have entries $A_{ij}(x,y)\sqrt{\Pr_i(x)\Pr_j(y)}$ and $M_{ji}=M_{ij}^T$. At the limiting data they have Frobenius norm $a$. Thus
$$
 a^3=\mathrm{Tr}(M_{12}M_{23}M_{31})
 \le \|M_{12}\|_{\rm op}\|M_{23}\|_F\|M_{31}\|_F\le a^3.
$$
Cycling gives rank one for each matrix. A binary rank-one table is a rectangle and equality in the trace requires identical supports on each shared source, by equality of the scalar products of its normalized nonnegative factors. The three core masses have pairwise products $a^2$, hence each equals $a$. The limiting active tables are exactly the template with no universal letters.

## A functional that strictly penalizes other tables

Set
$$
 \kappa=\frac{1+a}{3a},\qquad
 F=\frac13\sum_i w_i+\kappa r-\frac{\kappa a}{2}\sum_{i<j}p_{ij}.
$$
Denote by $F_*(z)$ its value using $r=R(z)$. This is smooth near $z_0$, allowing signed $u_i$ in the formula. It has **zero gradient** there. Indeed at $u_i=0$ the first term of (2) is $\sqrt{p_{12}p_{23}p_{31}}$, with derivatives $a/2$ in each $p_{ij}$. At fixed $p_{ij}$ the derivative of $R$ in $u_i$ is $-a+a^2$ and hence in $w_i$ it is $-a/(1+a)$.

Two strict tests for $F$ suffice. For the first, add a single marked letter at one source, the other two sources having their limiting positive-mass letters. Its two rows have total joined masses $x,y$ and joined core masses $u,v$ respectively. Thus $(u,x-u,v,y-v)$ ranges in $[0,a]\times[0,1-a]\times[0,a]\times[0,1-a]$. Holding the opposite core-core table fixed, the contribution of this slice to $F$, relative to two zero rows, is
$$
 G=\frac{a(u+v)+xy}{3}+(\kappa-1)uv-\frac{\kappa a}{2}(x+y). \tag{3}
$$
Indeed the three pair moments of parties on this slice are $au,av,xy$ and the triple moment is $uv$. Equation (3) is multi-affine in the four box coordinates. Its maximum is zero, attained only for two zero rows, two core-indicator rows or two all-one rows. Here is a finite certificate. In bits marking upper endpoints, the three maximizing corners are $0000,1010,1111$. At the other corners $-6G$ is one of
$$
 1-a^2,\quad4a(1-a),\quad a(1-a),\quad
 (1-a)(2a+1),\quad 1-a,\quad 3a(1-a),\quad (1-a)^2 .
$$
The check below verifies this as polynomial identities. No two maximizing corners are adjacent, so multilinear interpolation excludes equality at any noncorner. On positive-mass letters these three patterns force the two rows pointwise.

For the second test, give two marked letters template types $i,j\in\{Z,C,U\}$. Against a third limiting source, the increase in $F$ for changing their mutual entry from zero to one is
$$
 H_{ij}=\frac{d_i+d_j}{3}+(\kappa-1)\min(d_i,d_j)-\frac{\kappa a}{2},
 \qquad (d_Z,d_C,d_U)=(0,a,1).
$$
The minimum is the overlap of the two nested rows. In order $ZZ,ZC,ZU,CC,CU,UU$ the values of $6H$ are
$$
 -(1+a),\quad -(1-a),\quad 1-a,\quad 1-a,\quad
 3(1-a),\quad (2-a-a^2)/a.
$$
Thus the unique maximizing entry is exactly the template entry.

## Why the two tests are enough

Suppose classical violations $r>R(z)$ approach $(z_0,a^3)$. Pass to a subsequence with **fixed** deterministic tables by the seven-letter reduction, and converging source masses. Call letters with positive limiting mass ordinary and all others rare. Write $\rho$ for the sum of the three rare masses, tending to zero. Ordinary-ordinary entries are exactly the limiting rectangles by rigidity. Label ordinary letters by $C$ or $Z$.

For each rare letter inspect its two rows **on ordinary letters**. If it has one of the three maximizing patterns in (3), assign it the corresponding type. Otherwise call it bad and assign it $Z$ provisionally. At each member of the sequence, let $G_0$ be the template with these types and the actual source masses, giving coordinates $z'$ and value $F_*(z')$. Write $b$ for the sum of bad masses. Let $d$ be the sum of the product masses of pairs of nonbad rare letters from distinct sources whose mutual entry differs from the template. Then
$$
 \|z-z'\|=O(b+d),\qquad F-F_*(z')\le -c(b+d)
 \tag{4}
$$
for some $c>0$ along the subsequence eventually. The first bound follows by coupling the same three letters. For the second, separate the triples of letters as follows.

* One bad letter with two ordinary ones contributes a strictly negative difference per unit bad mass by (3), uniformly eventually since the collection of rows is finite and the ordinary masses converge. Triples containing a bad letter and another rare one cost at most $O(b\rho)$ by independence and boundedness.
* With no bad letter, all entries agree except possibly on discrepant rare pairs. Each such pair with an ordinary third letter contributes a strictly negative difference per unit pair mass after averaging that letter, by the strict signs of $H$. Again the ordinary masses converge. Triples of three nonbad rare letters contribute only if they contain a discrepant pair, at total cost $O(d\rho)$.

These estimates prove (4), including when one class of discrepancies is absent. Since $z,z'\to z_0$ and $\nabla F_*(z_0)=0$, we have $|F_*(z)-F_*(z')|\le o(1)(b+d)$. Consequently $F\le F_*(z)$ eventually, with equality only if $b+d=0$. But $F-F_*(z)=\kappa(r-R(z))$, contradicting violation. This proves the neighbourhood assertion without assuming exchangeable hidden variables.

Finally, in the symmetric model $w>0$ small gives positive probability to every output pattern. Indeed $r$ and $w$ are positive and the probabilities for one and zero successes are already positive at the limiting template. Varying $r$ at fixed $p,w$ thus identifies a genuine relative boundary in the interior of the probability simplex.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). Only the specified steps are tested.
