# A short route for an exchange on the square grid

Mark a token at $a$. A step of the marker to a neighboring vertex exchanges the two tokens. All tokens have distinct labels. We construct a walk of the marker that transposes the labels at $a,b$ and restores every other label. Its signed edge counts also specify the transport of arbitrary scalar link phases.

## Statement

Translate and apply a square symmetry so that $a=(0,0)$ and $b=(M,q)$ with $M\ge q\ge0$. Suppose the two vertices have opposite checkerboard colors. Put
$$
n=M+q=2k+1,\qquad M-q=2s+1,\qquad k=q+s .
$$
Here $s\ge0$. Write $R,U,L,D$ for steps in the positive horizontal, positive vertical, negative horizontal and negative vertical directions. Use as the main path
$$
p_0,p_1,\ldots,p_n,\qquad (RU)^q R^{2s+1} .
$$
There is an exchange walk in $[0,M]\times[-1,q+1]$ of length
$$
m=7M+3q-2-4\,\mathbf1_{\{s=0\}}.
$$
Its net traversal count on each oriented edge equals that of the main path. Thus the construction also works on any square torus of side at least $M+3$, where reduction modulo the side is injective on this rectangle.

## Construction

The main vertices are $p_{2i}=(i,i)$ and $p_{2i+1}=(i+1,i)$ for $0\le i\le q$, followed along the row by $p_{2q+i}=(q+i,q)$ for $0\le i\le 2s+1$. Let $E_i$ be the single step $p_i\to p_{i+1}$. For each $1\le j\le k$ introduce two detours.

| Path | From | To | $j\le q$ | $j>q$ |
|---|---|---|---|---|
| $T_j$ | $p_{2j-2}$ | $p_{2j}$ | $UR$ | $URRD$ |
| $B_j$ | $p_{2j-1}$ | $p_{2j+1}$ | $RU$ | $DRRU$ |

The union of all $T$ paths is disjoint from the union of all $B$ paths. In the staircase part the first uses $x\le y$ and the second uses $x>y$. Beyond the staircase the two families run on rows $q+1$ and $q-1$, respectively, touching row $q$ at their own even-indexed and odd-indexed endpoints. For the mixed comparisons the staircase $T$ paths have $x\le q$ while the straight $B$ paths have $x\ge q+1$. The staircase $B$ paths have $y\le q$ and their only point on row $q$, when present, is $(q+1,q)$. The straight $T$ paths miss it. There is no disjointness requirement within one family.

Use juxtaposition in chronological order and the superscript $-1$ for reversal of a path. For $0\le j\le k$ take the prefix construction ending at $p_{2j+1}$,
$$
W_j=(T_1\cdots T_j)\,E_{2j}
 \left(\prod_{i=j,j-1,\ldots,1}
    B_i^{-1} E_{2i-1} T_i^{-1} E_{2i-2}\right)
 (B_1\cdots B_j).
$$
For $j=0$ this is $E_0$. The table matches the successive endpoints, so this is a walk starting at $p_0$. At the end we shorten $W_k$ by deleting immediate returns as specified below.

## Proof of the permutation

Regard each word as the permutation sending each initial token position to its final position, with positions acted on from the right. The product $AB$ means first $A$ then $B$. All transposition identities below concern these permutations. A rearranged product need not be a legal walk of the marker.

For $1\le j\le k$, $B_j$ sends $p_{2j-1}$ to $p_{2j+1}$ and fixes $p_{2j}$ and $p_0$. Consequently $B_j^{-1} E_{2j-1} B_j=E_{2j}$ and
$$
E_{2j} B_j^{-1} E_{2j-1}= B_j^{-1}.
$$
In $W_j$ this leaves $B_j^{-1}$ between $T_1\cdots T_j$ and $T_j^{-1}$. It commutes with all those $T$ permutations. Move it to the front and cancel $T_j T_j^{-1}$. The resulting identity is
$$
W_j=B_j^{-1} W_{j-1} B_j.
$$
Induction from $E_0=(p_0,p_1)$ gives $W_j=(p_0,p_{2j+1})$. This proves the exchange, including restoration of every auxiliary token.

## Length and link phases

In the actual walk $W_k$ the single steps $E_i$ occur once each. Every detour occurs once forward and once backward. Hence the original length is $n+8q+16s$. In the initial concatenation of the $s$ straight $T$ paths delete the immediate $DU$ at each junction of two such paths. In the final concatenation of the $s$ straight $B$ paths delete the immediate $UD$ at these junctions. These deletions restore both labels on each retraced edge and return the marker to its position. They reduce the length by $4\max(s-1,0)$, giving the stated $m$.

For a walk, count each oriented edge forward minus backward. The detours cancel in this count, and deleting immediate returns does not change it. The remaining counts are exactly those of the main path, even though the steps $E_i$ in the walk are taken in a different order. For any assignment $u_{xy}\in U(1)$ with $u_{yx}=\overline{u_{xy}}$, multiplying the link factors along the marker walk therefore gives
$$
\prod_{i=0}^{n-1} u_{p_i p_{i+1}} .
$$
For phases on the moves in the direction opposite to the marker, take the complex conjugate. No condition on the plaquette fluxes is needed for this identity.

[Integer check](check_route.py) directly exchanges labels and tallies signed edge counts for $1\le M\le64$. The all-size proof is the permutation argument above.

## Lower bound on the word length

On the infinite grid this particular type of exact exchange costs at least $7M+3q-6$ steps. Follow the token initially at $b$ until the end of the word. It makes $j\ge n$ moves. Before the first and after the last move of this token, the marker must travel at least $n-1$ steps each time. Between consecutive token directions $v,w$, the marker must travel from relative position $-v$ to $w$ without crossing the token. A straight continuation needs at least four steps, a turn two, and a reversal zero. Each bound is at least $2(v+w)\cdot e$, where $e$ is the unit vector along the token's long axis toward its destination. Summation gives at least $4M-4$ intervening steps. The total is at least $2(n-1)+j+4M-4$. This argument concerns only the single-marker exchange construction. It gives no optimality claim for the kinetic or endpoint constants.
