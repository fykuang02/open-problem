# Two bends and arbitrary link phases

Consider a square grid, with the positive horizontal direction denoted by R and the positive vertical direction by U. Each move exchanges a blank with the labelled tile at the next site. The lemma concerns the abstract single-blank puzzle. Applying it to a partially occupied physical configuration requires the separate estimate for blocked paths.

Take arbitrary positive odd integers $a,b,c$ and let $d=a+b+c=2k+1$. The main path from $A=(-a,0)$ to $C=(c,b)$ is $P=R^a U^b R^c$, with successive vertices $p_0,\ldots,p_d$. There is a walk from $A$ to $C$ giving exactly the transposition $(A,C)$ and the same **signed edge multiplicities** as $P$. It stays in $[-a,c]\times[-1,b+1]$. Its length after immediate backtracking is removed is at most
$$
7d-10+2{\bf1}_{a>1}+2{\bf1}_{c>1}\le 7d-6.
$$
Reflection in the horizontal axis handles negative vertical displacement. On a torus use an injectively embedded rectangle of the indicated size.

## The two detours

For $j=1,\ldots,k$ let $T_j$ traverse a detour from $p_{2j-2}$ to $p_{2j}$ and $B_j$ one from $p_{2j-1}$ to $p_{2j+1}$. Each detour avoids the intervening main-path vertex. Read the direction pair of the main path to choose the appropriate row.

| Main steps | $T_j$ | $B_j$ |
|---|---|---|
| RR | URRD | DRRU |
| UU | LUUR | RUUL |
| RU | UR | — |
| UR | — | RU |

The first turn has odd index $a$ and the second even index $a+b$, so neither dash is needed. The interior vertices of the $T$ detours are contained in
$$
([-a,-1]\times\{1\})\ \cup\
(\{-1\}\times[1,b])\ \cup\
([0,c-1]\times\{b+1\}).
$$
The interior vertices of the $B$ detours are contained in
$$
([-a+1,0]\times\{-1\})\ \cup\
(\{1\}\times[0,b-1])\ \cup\
([1,c]\times\{b-1\}).
$$
Both unions miss the main path, and they miss each other, including when $b=1$. The detour endpoints have opposite parity between the two families. Thus every $T$ detour is vertex-disjoint from every $B$ detour.

## The exchange word

Write $E_i$ for the main-path edge from $p_i$ to $p_{i+1}$, and a superscript $-1$ on a detour for its reversal. Products below are performed in written order. Use
$$
 W_k=T_1\cdots T_k
 \left(\prod_{j=k,k-1,\ldots,1}
 E_{2j} B_j^{-1} E_{2j-1} T_j^{-1}\right)
 E_0 B_1\cdots B_k.
$$
All successive paths meet at their stated endpoints. The blank starts at $p_0$, goes to $p_{2k}$, descends by pairs of indices to $p_0$, then takes $E_0$ and the odd detours to $p_{2k+1}$. In particular each detour occurs once in each direction and the main edges occur once forward.

View the walks as permutations of labels, with products acting in chronological order. $B_k$ sends $p_{2k-1}$ to $p_{2k+1}$ and fixes $p_{2k}$, so $E_{2k}B_k^{-1}=B_k^{-1}E_{2k-1}$. The two successive $E_{2k-1}$ cancel. Move $B_k^{-1}$ left past all the $T$ detours by disjointness, then cancel $T_k T_k^{-1}$. This gives the permutation identity $W_k=B_k^{-1}W_{k-1}B_k$ with $W_0=E_0$. Induction gives the transposition $(p_0,p_{2k+1})$, since $B_k$ fixes $p_0$. The permutation calculation does not reorder the physical walk.

## Length

Set $s=(a-1)/2$, $t=(b-1)/2$, $u=(c-1)/2$. In the two forward detour strings one reads
$$
\begin{aligned}
 T_1\cdots T_k &= (URRD)^s\, UR\, (LUUR)^t\, (URRD)^u,\\
 B_1\cdots B_k &= (DRRU)^s\, (RUUL)^t\, RU\, (DRRU)^u.
\end{aligned}
$$
Of $d-1$ detours, two have length two and all others length four, hence the unshortened word has length $9d-16$. Consecutive copies of the same straight detour cancel one immediate reversal at their junction. In the first string there is also a cancellation just before UR if $s>0$, and just after UR if $t>0$. In the second there is one just before RU if $t>0$, and just after RU if $u>0$. All these pairs of letters are disjoint. Their count is
$$
s+t+(u-1)_++(s-1)_++t+u
=d-3-{\bf1}_{a>1}-{\bf1}_{c>1}.
$$
Removing each pair saves two steps and preserves both the permutation and the signed edge counts. This proves the length bound.

## Link phases

Let each oriented edge have a scalar phase of modulus one and give its reverse the inverse phase. Give a walk the product of its phases in the direction of blank motion. For electron motion against the blank use the complex conjugates consistently. The preceding signed edge counts imply that $W_k$ carries exactly the phase of $P$, without any assumption on the plaquette flux.

Translate the initial and terminal points to $A=(-a,2i)$ and $C=(c,2j+1)$, choosing the vertical orientation and $b=|2j+1-2i|$ accordingly. Take a common point $o$ on the vertical line through the turns. Let $F(A)$ be the phase from $A$ horizontally to this line and then along it to $o$. Let $G(C)$ be the phase from $o$ along the line to the terminal row and then horizontally to $C$. The phase of the walk is $F(A)G(C)$ because any extra vertical segment is traversed in opposite directions. On a torus, define all paths in a common lift with a fixed vertical interval. This gives a rank-one matrix of phases on the complete bipartite family of endpoints.

## Finite checks

[comb.py](comb.py) uses only integer coordinates, labelled exchanges, signed edge counts and the Python standard library. Running it with python -IBS comb.py checks all 2,000 cases with $a,b,c\in\{1,3,\ldots,19\}$ in both vertical orientations. The shortest and longest reduced lengths are 11 and 393. It explicitly checks the signed edge counts against both the main path and a path through a fixed root.
