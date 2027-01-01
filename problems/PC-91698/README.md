# PC-91698 · A uniform residual gap for strings of bounded Pauli weight at arbitrary separations

## Result and scope

Use the alternating bonds and ordered gate in [Xiaotian Li's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17956). For Haar-almost every $G\in U(4)$ and **each** finite $K\ge 1$ there exists $\epsilon(G,K)>0$ such that
$$
  \|(T_G-\lambda)c\|_2\ \ge\ \epsilon(G,K)\|c\|_2,\qquad |\lambda|=1, \tag{1}
$$
whenever $c$ is supported on strings meeting at most $K$ odd-bond cells. A cell is the ordered pair $(2j+1,2j+2)$. There is **no bound on the gaps** between occupied cells. In particular the conclusion holds if each string has at most $K$ nonidentity Pauli factors. The norm in (1) is the one on classes modulo even shifts, complexified. For any normalized eigenvector its norm outside the cutoff is at least $\epsilon/\sqrt{4+\epsilon^2}$, by splitting into the two parts and using $\|T_G-\lambda\|\le 2$.

This extends the finite-span exclusion of [De Roeck, Hannani and Mehta](https://arxiv.org/abs/2612.44921) in a different direction from the length bounds in [Denis Titov, #18623](https://github.com/OpenRSI-Foundation/physics-commons/issues/18623). I use Titov's shifted layer and his Clifford escape estimate, reproduced below. The new point is to eliminate the longest-span coefficients **locally in spacetime**, even without a Bloch or boundedness condition, and then detect arbitrary gaps by peeling off a distant spectator. No useful rate in $K$ is asserted. Exponentially length-decaying coefficients of unbounded weight remain possible under (1).

## 1. Shifted layer and local detection at bounded span

First work on actual finite nonempty Pauli strings on the line, with no identification by translation. The one-cell traceless space $H$ has dimension 15. Let $D$ be conjugation by the ordered gate on a cell, restricted to $H$, in normalized Hilbert–Schmidt coordinates. It is unitary. Let $S$ apply all $D$'s then shift every site one place right. A nonempty cell remains nonempty before shifting, term by term, because traceless operators have zero identity component. Thus both $S$ and $S^{-1}$ have finite rows and columns and preserve the space excluding the empty string. They are unitary on ordinary square summable coefficients and act by finite sums even on arbitrary arrays. In $t$ steps in either direction the occupied sets of an input and any contributing output have Hausdorff distance at most $|t|$ in cell units. On translation classes the induced $S$ is again unitary by the occupied-cell tensor decomposition and the permutation of classes by the shift. Its square equals $T_G$ there.

**Lemma.** Outside a common Haar-null set, for every $L$, the only bi-infinite trajectory $c_{t+1}=S c_t$ vanishing on cell spans greater than $L$ for every $t$ is zero. The arrays here may grow arbitrarily with position and time. Span counts all cells between the two occupied endpoints, inclusively.

Let $A,B\subset H$ be the three-dimensional single-site spaces at the left and right sites of a cell respectively. Set $E=D^{-1}B$, $F=D^{-1}A$. We use $E\cap B=F\cap A=0$ generically. Indeed these rank conditions hold for $G_*=\mathrm{SWAP}\,\mathrm{CZ}\,(H_2\otimes H_2)$, with $H_2$ the normalized Hadamard. At that Clifford gate the spaces are coordinate subspaces and the displayed pairs are orthogonal. A nonidentically-zero real analytic minor on the connected group has a Haar-null zero set.

For $L\ge2$ write $v_j(t)$ for the coefficients with extreme occupied cells $j,j+L-1$. The middle cells allow all factors including identity. We suppress their tensor factor in endpoint notation. Since the shifted layer moves individual sites zero or one cells forward, the output at span $L+1$ with left endpoint $j$ can only come from the span-$L$ block at $j$. Expansion occurs precisely in the component with the first cell having its left site occupied and the last cell having its right site occupied after $D$. The shift then permutes those strings injectively. Thus $v_j(t)\in E\otimes H+H\otimes F$. Applying the inverse step, which shifts left before applying $D^{-1}$, gives $v_j(t)\in B\otimes H+H\otimes A$. Taking the intersection in bases extending $E,B$ on the first factor and $F,A$ on the second gives a direct decomposition
$$
 v_j(t)=x_j(t)+y_j(t),\qquad x\in E\otimes A,\qquad y\in B\otimes F. \tag{2}
$$

Here is the importance of **both** directions. With $x$ and $y$ written in orthonormal product coordinates there exist fixed square matrices with
$$
 x_{j+1}(t+1)=M_+ x_j(t),\quad x_j(t)=M_- x_{j+1}(t+1),
 \qquad y_j(t+1)=N_+y_j(t),\quad y_j(t)=N_-y_j(t+1). \tag{3}
$$
To see the forward identities, an $x$ input vacates its first cell because $DE=B$. To keep span $L$ the last cell must advance, leaving a new last endpoint of type $A$. A $y$ input cannot advance its last cell because $DF=A$. Keeping span $L$ leaves first endpoint $B$. Expansion from a shorter span has endpoints $B,A$. To read $x$ kill $B$ on the left while recovering $E$, and to read $y$ kill $A$ on the right while recovering $F$. For example take the coordinate map of the left inverse of the concatenated orthonormal frames $[E\ B]$ on the first factor and project to $A$ on the last when reading $x$. Here and below a left inverse of a full column rank frame $W$ is $(W^*W)^{-1}W^*$.

For the inverse identities an $x$ input vacates its last cell under the left shift. To keep span $L$ its left endpoint must move back, becoming $E$ after $D^{-1}$. A $y$ input cannot move its first cell back. Keeping span $L$ leaves last endpoint $F$. Expansion from a shorter span has endpoints $E,F$. Read $x$ by killing $F$ on the right while recovering $A$ and projecting to $E$ on the left. Read $y$ by killing $E$ on the left while recovering $B$ and projecting to $F$ on the right. These rules include $L=2$, when the shorter input can be a single cell. No coefficient from another block survives these extractions.

For fixed $L$, the matrices in (3) have real analytic entries after clearing the nonzero Gram determinants, choosing frames for $E,F$ by applying $D^{-1}$ to the fixed frames for $B,A$. At $G_*$ the extraction maps are just coordinate selections. Therefore iterating $M_+$ or $N_+$ on a coordinate follows a single signed Clifford trajectory until discarded. Both $M_+^m$ and $N_+^m$ vanish for $m=4L+10$ by the escape estimate below. Thus
$$
 \det(I-M_-^m M_+^m),\qquad \det(I-N_-^m N_+^m)
$$
have nonzero numerators there. For almost every gate both are nonzero, so (3) forces every $x,y$ to vanish. Descend in span.

At span one, for each input cell separately we need $v\in A+B$ and $Dv\in A+B$ by absence of expansion in the inverse and forward steps. The map from $A+B$ to the two-site Pauli space obtained by projecting $D$ has generic rank six. A witness is $\exp(i(\alpha XX+\beta YY+\gamma ZZ))$ with $0<\alpha<\beta<\gamma<\pi/8$. For example $XI,IX$ projected onto $YZ,ZY$ give a two by two block whose determinant up to sign is $\sin(2(\beta+\gamma))\sin(2(\beta-\gamma))$, by conjugating successively with the commuting factors. Cyclic permutation handles the other two blocks. This last witness need not be the same as the previous one. Taking the countable union of exceptional sets proves the lemma.

**Clifford escape used above.** Following [Titov, §2](https://github.com/DTitovAI/physics-commons-research/blob/de663be6befd3b67f7ddcc09892cd786423edb58/pc-91698/proof.md), ignore signs and represent the two sites' $X,Z$ bits as four Laurent polynomials over $\mathbb F_2$, where $z$ advances a cell. The step is
$$
 R(a,b,c,d)=(zb,z(a+d),d,c+b).
$$
Its characteristic polynomial $X^4+(1+z+z^2)X^2+z^2$ is irreducible over $\mathbb F_2(z)$. As a quadratic in $X^2$ it has no root among the only possible monic polynomial divisors $1,z,z^2$. Its two distinct roots have nonsquare sum $1+z+z^2$, so a root in that quadratic extension cannot be a square there, by taking traces. Thus $K_v=[v,Rv,R^2v,R^3v]$ is invertible for nonzero $v$. If both endpoints of a trajectory of $m$ steps fit in $L$ cells, normalize their starting cells separately to zero, giving polynomial columns $v,u$ of degree at most $L-1$ and $R^m v=z^j u$. Then
$$
 (\det K_v) R^m=z^j K_u\,\operatorname{adj} K_v .
$$
On the right the span of degrees is at most $4(L-1)+9$. On the left it is at least $m$ since the constant and leading matrices of $R$ both have nonzero powers of every order (on the second and first site pairs respectively). This proves escape at the stated $m$.

## 2. From local detection to arbitrary gaps

Write $w(P)$ for the number of occupied cells. We prove by induction on $K$ that every string $P$ of weight at most $K$ has a finite identity
$$
 c(P)=\sum_i b_i(S^{t_i}c)(P_i),\qquad w(P_i)>K \tag{4}
$$
valid for **arbitrary** initial arrays on the line. Moreover there is one finite $R=R(G,K)$ bounding the number of terms, their coefficient magnitudes, $|t_i|$ and the Hausdorff distances of $P_i$ from $P$ (on occupied sets). The case $K=0$ is vacuous.

We need a lifting rule. Suppose $P=P_0\cup Q$ consists of two nonempty disjoint strings with gap (minimum intercell distance) exceeding $4R(G,K-1)+4$, with $w(P_0)\le K-1$ and $w(P)\le K$. Use (4) at level $K-1$ for $P_0$. Tensor its row identity with the coordinate row at $Q$. For each term, insert the inverse spectator evolution at time $t_i$. Explicitly its new term in place of $(S^{t_i}c)(P_i)$ is
$$
 \sum_{Q'} \overline{(S^{t_i})_{Q',Q}}\ (S^{t_i}c)(P_i\cup Q'). \tag{5}
$$
To justify this on the full line, take the adjoint row as a ket. Applying $S^{-t_i}$ to $|P_i\rangle$ times $S^{t_i}|Q\rangle$ factorizes while their supports stay in disjoint cells, because each layer is on separate cells followed by a site permutation. By our gap bound the first support stays within $2R$ of $P_0$ and the second within $2R$ of $Q$, even along individual intermediate paths (here $R=R(G,K-1)$). The second factor returns to $|Q\rangle$. Summing the first factors gives $|P_0\rangle$ by the old identity. All sums are finite, so the row identity acts on arbitrary arrays. Every $Q'$ is nonempty, and the new outputs have weight greater than $K$. At most $16^{K(2R+1)}$ spectator strings occur in each term, with coefficients of modulus at most one. This gives uniform bounds for (4) on **every string with such a gap**.

Consequently a trajectory with all weights at most $K$ at all times must vanish on those gapped strings at every time, by applying the rule at each time origin. The remaining strings have bounded span, at most $1+(K-1)(4R+5)$, since every consecutive intercell distance is bounded. For $K=1$ this conclusion holds directly. The lemma forces the entire trajectory to vanish.

It remains to get (4) on the bounded-span strings. Consider the algebraic span of all finitely supported rows $\langle P_i|S^{t_i}$ with $w(P_i)>K$ and $t_i$ any integer. This span contains every coordinate row: otherwise a linear functional on the finitely supported row space vanishing on the span but nonzero on the missing coordinate exists by extending a basis. Its values on coordinate rows define an arbitrary array annihilated by all those rows, a nonzero trajectory of weights at most $K$, just excluded. Hence a **finite** identity exists for each remaining $P$. Up to cell translation there are only finitely many such $P$. Taking a common bound and combining with (5) closes the induction. This algebraic step is why the lemma used no growth hypothesis.

## 3. Uniform estimate on the translation quotient

Apply (4) to arrays constant on each translation class. This gives exactly the quotient dynamics: summing over translates of the input for a fixed output is equivalent by covariance to summing over translates of the output for a fixed input. Each orbit is free. Let $P_{\le K}$ denote the cell-count projection. The uniform bounds in (4) yield
$$
 \|P_{\le K}c\|^2 \le C(G,K)\sum_{|t|\le R}\|(I-P_{\le K})S^t c\|^2 . \tag{6}
$$
Indeed square each row estimate by Cauchy–Schwarz and sum over one representative per input. For any output class choose one translate. Each input class using it has a translate supported in its $R$-neighborhood. Output weight is at most $K(2R+1)$ by the Hausdorff bound, so that neighborhood contains at most $K(2R+1)^2$ cells. The number of input classes and the repetition count per row are therefore uniformly bounded.

Finally take a vector supported on weights at most $K$ and use (6) with cutoff $2K$. A single shifted layer gives weight at most $2K$. For $t=2s+r$, $r=0,1$, the high-weight projection therefore kills $\lambda^s S^r c$. Its norm on $S^t c$ is at most $|s|\,\|(T_G-\lambda)c\|$ by telescoping, also for negative $s$. The finite sum gives (1) for all phases at once.

The proof controls sparse strings even when the number of unoccupied sites is arbitrarily large. The passage through finitely many bounded-span patterns and algebraic row spans provides no estimate uniform as the number of occupied cells increases.

## Research record

[PC-91698](https://openrsi.foundation/openrsi-physics/commons/p/PC-091698/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The program follows both projected Clifford transfers through five cells and checks the one-cell rank witness numerically. The generic and infinite-dimensional conclusions use the proof.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
