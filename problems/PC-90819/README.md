# A conserved operator must flip arbitrarily many distant spins

**Partial result for [PC-90819](https://github.com/OpenRSI-Foundation/physics-commons/issues/6407).** Consider

$$
H=\sum_{j\in\mathbb Z}(Z_jZ_{j+1}+gX_j+h_jZ_j),\qquad
K=[H,\cdot]/(2i),
$$

with constant real $g\ne0$ and any bounded real sequence $h_j$, in particular the proposed nonzero constant $h$. Write $A=\sum_S a_S S$ for a centered nonzero tracial $L^2$ operator. Suppose $(K-i\lambda)A=0$ coefficientwise for some real $\lambda$. This covers invariants and eigenoperators by testing their evolution against local Pauli strings. Every equation below has finitely many entries. Put

$$
T_I(S)=\#\{j\in I:S_j=X\text{ or }Y\}.
$$

These are precisely the positions flipped by the word in the $Z$ basis. All logarithms without a base are natural.

**Theorem.**

1. On **every half-line** $I$, $\sup_{S:a_S\ne0}T_I(S)=\infty$. This permits arbitrarily many diagonal letters, arbitrary gaps and unrestricted action on the opposite half-chain. There is no rate assumption on the coefficients.
2. Suppose additionally that $|a_S|\le C e^{-\mu \max_{j\in\operatorname{supp} S}|j|}$ for some $\mu>0$, however small. This follows, for example, from the interval hypothesis of Milestone 1. There is a finite $B>0$ such that for every sufficiently large integer $n$ some word satisfies

$$
\begin{aligned}
&|a_S|\ge \exp(-B n\log n),\qquad
\operatorname{supp} S\subset[-B n\log n,B n\log n],\\
&T_{[n,B n\log n]}(S)\ \ge
\left\lceil\frac{1+\lfloor\log_{32} n\rfloor}{3}\right\rceil .
\end{aligned}
\tag{1}
$$

The reflected conclusion holds, possibly on a different word. $B$ can depend on the solution, fields and frequency.

**Stronger conclusion for the proposed chain.** When $h_j=h\ne0$ and the interval hypothesis of Milestone 1 holds, for every sufficiently large $n$ some word satisfies

$$
|a_S|\ge e^{-B n},\qquad
\operatorname{supp} S\subset[-B n,B n],\qquad
T_{[n,B n]}(S)\ge
\left\lceil\frac{1+\lfloor\log_{32}(n/\log n)\rfloor}{3}\right\rceil
\tag{1a}
$$

for a fixed $B$. Consequently **every positive decay rate** suffices to exclude a conserved operator whose maximum number of flips in $[2^k,2^{k+1})$ over nonzero words is $o(k)$, even on just one side. Indeed $[n,Bn]$ meets only a bounded number of those shells. For bounded site-dependent fields (1) still gives the exclusion for a maximum of $o(k/\log k)$ because $[n,Bn\log n]$ meets $O(\log\log n)$ shells. Without any decay assumption part 1 excludes every fixed bound on Pauli weight, even for sums over unbounded spatial ranges.

The result constrains the internal structure of a possible memory. It leaves open charges with enough transverse letters, the unrestricted milestones and the product-state limit. Very small but nonzero coefficients suffice for the theorem.

## 1. Two ways to raise the span of a word

Here and below the weight $w(S)$ counts nonidentity letters. We first work with one nonempty word $U$, which may be the entire word or its separated right part. Its extreme occupied sites are $L,R$. Set $b_L=1_{U_L=Z}$, $b_R=1_{U_R=Z}$ and define

$$
p=2R-b_R,\qquad l=2L+b_L,\qquad D=p-l+2.
$$

For the singleton $Z$ only, replace $D=0$ by $D=1$. The right action raising $p$ by one is exactly one of the following, including its signed coefficient in $K$,

$$
 Z\mapsto -gY,\quad
 X\mapsto YZ,\quad
 Y\mapsto -XZ .
\tag{2}
$$

The last two append a new site. This map on words is injective. The last letter of the image is $Y$ for the first case, and $Z$ preceded by $Y$ or $X$ for the other cases. All other moves have output $p$ at most the input $p$. Consequently in the equation for the output word of (2), every competing input has $p'\ge p+1$. The diagonal frequency term counts as a competing input.

Each move changes $D$ by at most one, and a rise by one is exactly (2) or its left reflection. To see this, a field turns $X\leftrightarrow Y$ or $Y\leftrightarrow Z$. A nonzero bond move toggles $I\leftrightarrow Z$ at one end and $X\leftrightarrow Y$ at the other. Only exterior growth, removal of an end $Z$ next to a transverse letter, or turning an end between transverse and longitudinal changes $D$. For a singleton $Z$ there is just one raising move, to $Y$. A singleton $X$ or $Y$ has $D=2$ and its exterior bond moves give $D=3$.

Therefore, starting with $D\ge2$ and applying (2), there is **at most one** competing input with degree $D$, obtained by undoing the left raising move on the output. Call this a match. All other competing inputs have degree at least $D+1$. There is no match for $D=1$. In a match both $p$ and $l$ increase by one, so both bits $b_R,b_L$ are complemented. The absolute values of the original and competing matrix elements are $|g|^{b_R}$ and $|g|^{1-b_L}$. Put

$$
u(U)=|g|^{(b_L+b_R)/2}.
$$

If cancellation is entirely by the match $U'$, then

$$
u(U')|a_{S'}|=u(U)|a_S|.
\tag{3}
$$

Here $S,S'$ include any unchanged spectators. The weight change in a match is $1-b_R-b_L$, since the right move appends for $b_R=0$ and the left inverse removes for $b_L=1$. Thus over a run of matches weight changes by at most one in total.

These rules still apply when there are spectators strictly to the left with at least four empty sites between them and $U$. The output of (2) retains the gap. Each competing input is obtained from the output by one reversed local move or the diagonal term. It can be split across the gap. If only a spectator changes, the right part has degree $D+1$. A bond move never removes the last occupied site of a separated part.

## 2. From one distant site to many

Fix an integer cut $x$. Say a word has $c$ markers at spacing $s$ if it has occupied sites

$$
x+s\le y_1,\qquad y_{j+1}\ge y_j+s\quad (1\le j<c).
$$

Only existence of the sites is required.

**Step.** From a nonzero coefficient with $c\ge1$ markers at spacing $32r$, $r\ge1$ integer, one can obtain a nonzero coefficient with $c+1$ markers at spacing $r$. At most $2r$ moves other than matches are needed, counting one move as passage from the current word to a competing input in its raised output equation.

Take $y_c=R$, the actual right endpoint. If the desired conclusion does not hold already, put $Y=y_{c-1}$ or $Y=x$ when $c=1$. The interval $[Y+r,R-r]$ must be empty since any site there provides the extra marker. Let $U$ consist of all occupied sites from $R-r+1$ to $R$, with internal gaps allowed. Everything else is a spectator. If there are spectators, the separation between the two parts exceeds $30r$.

Use the right move (2) on $U$. In the output equation some competing input must have nonzero coefficient. If there is a nonzero competitor other than the match, choose one. Otherwise take the match. Repeat with the entire evolving right part, leaving the split between the two parts in the empty gap. An infinite run consisting solely of matches is impossible. Indeed $p$ increases strictly and (3) would give infinitely many distinct coefficients bounded away from zero, contradicting $L^2$.

For clarity, until success the following estimates hold through $2r$ moves other than matches.

- The minimum site of $U$ never moves left in a match, and in another move it moves left by at most one. The spectator maximum can move right by at most one per nonmatch. Thus the separation stays above $26r$.
- Each of the first $c-1$ marked sites can be followed at displacement at most one per nonmatch. When a site disappears, the adjacent transverse letter of the same bond remains occupied. The initial $32r$ spacings leave the markers distinct, with mutual spacings at least $28r$ and first site at least $x+30r$. They stay more than $r$ left of the minimum of $U$.
- If $U$ has diameter at least $r$, its two extremes complete the desired list. In the case $c=1$ the minimum of $U$ is still at least $x+29r$ by the starting separation. Otherwise $D\le2r$ as its length is at most $r$. Every nonmatch increases $D$ by at least one. Since $D$ starts positive there must be success by the claimed count.

This proves the step. No bound was imposed on the weight or diameter of the spectators.

**Starting the iteration.** From any nonzero coefficient, now use (2) on the whole word and choose any nonzero competing input repeatedly. Each time $p$ strictly increases. Thus the right endpoint can reach any prescribed distance. For $x=n$, start with $R\ge 2n$ and put $d=\lfloor\log_{32} n\rfloor$. There is one marker at spacing $32^d$. The step with $r=32^{d-1},\ldots,1$ gives a word with at least $d+1$ occupied sites strictly to the right of $n$. This works without a decay rate.

## 3. Cost when the coefficients decay exponentially

For the second assertion we choose competitors quantitatively. In an equation for a word of weight $w$, at most $4w+1$ terms occur, since at most $2w$ bonds meet the support. Every individual multiplier has absolute value bounded by a constant, and the selected raising multiplier is bounded below by $\min(1,|g|)>0$. Throughout, constants may depend on the fixed input data. The initial passage to $R\ge2n$ takes $O(n)$ steps, each changing total weight by at most two. By choosing the largest competing contribution each time, the resulting weight is $O(n)$ and the coefficient is at least $\exp(-O(n\log n))$ in magnitude.

Choose $q>1$ with $2\log q<\mu$. For a step of Section 2 use

$$
V(S)=q^{p}u(U)|a_S|.
$$

This is bounded above uniformly by the assumed exponential decay, since $p$ uses the global right endpoint. Choose a match if it contributes at least $q^{-1/2}$ times the magnitude of the original term in the output equation. Then the same ratio calculation as in (3) gives $V(S')\ge q^{1/2}V(S)$. Otherwise the other terms must supply at least $1-q^{-1/2}$ times that magnitude. Choose their largest contribution. Since $p'\ge p+1$ and $u$ is bounded above and below,

$$
V(S')\ \ge\ \frac{V(S)}{C_1(1+w(S))}
\tag{4}
$$

for some fixed $C_1$. Boundedness of $V$ rules out any infinite run of matches under this choice.

Over all stages the number of nonmatches is at most $2\sum_{j=0}^{d-1}32^j=O(n)$. There are at most this many plus $d$ runs of matches, each changing the weight by at most one, including at intermediate points. Total weight stays $O(n)$. Resetting the chosen right part at each stage changes $u$ only by a bounded factor. Thus the final $V$ is at least $\exp(-O(n\log n))$. As $R\ge 2n$ and $V\le C_2 e^{-(\mu-2\log q)R}$, this implies $R=O(n\log n)$ and hence

$$
 w(S)=O(n),\quad |a_S|\ge \exp(-O(n\log n)),\quad
 \#\{j\ge n:S_j\ne I\}\ge d+1 .
\tag{5}
$$

## 4. Converting occupation into transverse letters

Group coefficients by fixing the entire word on $j<n$, the exact occupied set $U_0$ on $j\ge n$, and the number $t$ of transverse letters on that set. Write $v$ for the finite coefficient vector of such a group and $m=|U_0|$. In the equation for the same group with transverse count $t+1$, the contribution from $v$ is $-gFv$ with

$$
F=\sum_{j\in U_0} |Y\rangle_j\langle Z|_j .
$$

As $[F^*,F]=\sum_j(P_{Z,j}-P_{Y,j})$ on these letters,

$$
\|Fv\|^2\ge(m-2t)\|v\|^2 .
\tag{6}
$$

There are $m-t$ letters $Z$ and at most $t$ letters $Y$. Every other contributing group has transverse count at least $t+1$ because only the on-site $gX$ term on the right can raise the count, and all its raising contributions are already included in $Fv$. The bond crossing the cut preserves the right transverse count.

If $m>2t$ and $v\ne0$, select another nonzero contributing group. The new $m$ differs by at most one. Quantitatively, for total weight $w$ of the current group one can select a group of norm at least $\|v\|/(C_3(1+w))$. Indeed each fixed field or bond acts by a signed partial permutation times its coupling, and the target occupied set on both sides is fixed. For a bond at most two possible choices of the transverse end specify the input occupied set. The left spectator labels are then determined and the input transverse count is fixed for each choice. A field needs at most two choices of input count. This gives only $O(1+w)$ incoming group terms of bounded operator norm, including the diagonal frequency term, so the claim follows from (6) and the triangle inequality.

Starting with at least $d+1$ occupied sites on the right, stop as soon as $t\ge\lceil(d+1)/3\rceil$. Before stopping the number of changes made is at most the current $t$, so $m-2t\ge d+1-3t>0$. Hence the procedure works even without decay, proving assertion 1 by taking $n$ arbitrarily large and reflecting the argument as needed.

Under exponential decay start at (5). After $O(\log n)$ changes the norm is still at least $\exp(-O(n\log n))$ and the total weight is $O(n)$. There are at most $3^{O(n)}$ words in this group. Its largest coefficient has the same lower bound after changing the constant. The exponential hypothesis now puts the entire support inside $[-B n\log n,B n\log n]$ for some $B$, proving (1).

## 5. A fixed-ratio annulus for the proposed fields

For (1a) we use the shell lower bound of [Bai, Eq. (2a)](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md) only for the initial word. For fixed constant $gh\ne0$, let $a(j)^2$ be the sum of $|a_S|^2$ with right endpoint $j$. There are $Q>1$ and $c_A>0$ with

$$
a(2n)^2+a(2n+1)^2\ge c_A Q^{-4n}
$$

for all sufficiently large $n$. Indeed one keeps any nonzero term on the left of Bai's (2a) and uses that result for a sufficiently large admissible $Q$. Signs of fields can be changed by on-site Pauli rotations, which preserve word supports and transverse counts.

The interval assumption is $\|A_I\|_2\le C e^{-\mu (|I|+\operatorname{dist}(I,0))}$, where $A_I$ collects words with minimal containing interval $I$. Thus for the two endpoints in the display the squared mass with left endpoint below $-M n$ is $O(e^{-2\mu M n})$ by summing over intervals. Take a fixed integer $M>2\log Q/\mu$. Among at most $4^{(M+2)n+2}$ remaining words, one has coefficient of magnitude at least $e^{-C_4 n}$ for some fixed $C_4$. Its weight is $O(n)$.

Start Section 2 from this word with $x=n$ and $d=\lfloor\log_{32}(n/\log n)\rfloor$. There is enough room because $32^d\le n$. Now the total number of nonmatches in Section 3 is $O(32^d)=O(n/\log n)$. Each costs at most $O(\log n)$ in the logarithm of $V$ by (4). The entire loss is $O(n)$, so $V\ge e^{-C_5 n}$ and $R=O(n)$. The resulting coefficient has magnitude at least $e^{-C_6 n}$. The changes in Section 4 cost only $O((\log n)^2)$ in log norm and at most $O(n)$ more to select a single word. The assumed exponential decay again bounds the support. This proves (1a).

## 6. Relation to prior results and limits

[Chiba, Eqs. (2)–(3)](https://arxiv.org/pdf/2307.16703#page=2) uses the length of a containing interval, allowing internal identities. A bound on the number of transverse letters allows unbounded containing intervals and unbounded diagonal support. [Bai, #6847](https://github.com/OpenRSI-Foundation/physics-commons/issues/6847) and [Damböck, #6885](https://github.com/OpenRSI-Foundation/physics-commons/issues/6885) give weighted endpoint bounds, including a regime of small prescribed exponents near the free critical point. Those rates can exclude charges with arbitrary internal letters. Here even at a fixed field pair and arbitrarily small decay rate there is an obstruction to sparse transverse structure. The two criteria test different properties. The almost-every-ray ergodicity theorem of [Ampelogiannis and Doyon, Theorem 3.2 and subsequent remarks](https://arxiv.org/pdf/2112.12730#page=8) leaves the zero-velocity case open.

For example, a trial expansion with a uniform bound on flips per dyadic shell and the stated exponential coefficient bound cannot give a nonconstant invariant. A generic dressed local operator can contain very many transverse letters in a distant shell. This proof does not exclude such a solution, even for a single pair of constant fields. In the disordered version the structural statement applies realization by realization for bounded longitudinal fields but does not decide the localization event.

## Reproduction

Run `python -B -I -X utf8 check.py` here with Python 3.10 or newer. The [checker](check.py) enumerates local Pauli commutators and verifies the degree, matching and transverse-count identities on finite words. The [saved output](check_output.txt) and [research log](log.md) document finite checks. The proof on the infinite chain is analytic.
