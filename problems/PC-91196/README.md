# Four fermions in a single shell select total spin zero with probability tending to one

## Claim and relation to earlier work

For [Physics Commons PC-91196](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91196), take the Gaussian interaction exactly as stated and put $X_p=-G_p$, $W=\max_p X_p$, $m\overline\Phi(b)=1$, where $p=0,2,\ldots,2j-1$ and $\overline\Phi$ is the normal upper tail. Maximize the score $-H$ and write $Z_I$ for its maximum at spin $I$ (empty blocks give $-\infty$). The claim for expert review is

$$
\Pr\{ Z_0>\max_{I>0} Z_I\}\longrightarrow 1,\qquad
Z_0=2W+4/b+o_{\mathbb P}(1/b).
$$

This would disprove the proposed $1/3$. Each sample is counted once. No uniformity in particle number or rate useful for small shells is claimed.

The starting point is the [Zhang–Cui proposal #10680](https://github.com/OpenRSI-Foundation/physics-commons/issues/10680) and its [fixed proof, especially §§3–14](https://github.com/DelicateNorman/random-shell-spin/blob/412fa05c7b5e3329080a47886e58f1aab1e0e12f/proof.md). They bound the gap by $O(1/b)$ with high probability. The Commons problem listing also mentions a second-order heuristic favoring a limit of one. Below we use their three-spin overlap estimate and sparse restriction idea. We give the details of the inputs for clarity. The main steps beyond that comparison are a four-body compression with a uniform **operator** second-order term, and a lower bound on the weight of unequal pair spins in every competing block, including near alignment.

## 1. Three-spin estimates used below

Write $L=\log m$. Work at one magnetic weight per multiplet, for instance on highest weights. In the three-spin space with spins $j,j,k$ at total spin $T$, take the basis of intermediate spins $\ell$ for the first two factors. Write $a_s=s(s+1)$. The squared spin of the first and third has diagonal

$$
d_\ell=(a_T+a_k+2a_j-a_\ell)/2
$$

and adjacent entries between $\ell-1$ and $\ell$ of absolute square

$$
\beta_\ell^2 =
\frac{((2j+1)^2-\ell^2)((T+k+1)^2-\ell^2)(\ell^2-(T-k)^2)}
 {4(4\ell^2-1)}. \tag{1}
$$

Only admissible adjacent entries are used. These are the tridiagonal coefficients of [Zhang–Cui, §§5–6](https://github.com/DelicateNorman/random-shell-spin/blob/412fa05c7b5e3329080a47886e58f1aab1e0e12f/proof.md). For a derivation let $A,B$ be the first-two and first-third squared spins, $c=a_T+a_k+2a_j$. Each is tridiagonal in the other's basis by the vector selection rule. Exchange of the first two spins gives the displayed diagonal. In the $B$ basis with eigenvalue $q>0$, the diagonal of $A$ is
$(c-q)/2+(a_j-a_k)(a_T-a_j)/(2q)$ by projecting the first spin onto the first-third sum (the coefficient is $(q+a_j-a_k)/(2q)$). A zero eigenvalue requires $k=T=j$. Thus, using $(a_s-a_{s-1})^2=2(a_s+a_{s-1})$,

$$
[B,[B,A]]=2(BA+AB)+2B^2-2cB-2(a_j-a_k)(a_T-a_j)\mathbf 1.
$$

Its diagonal in the $A$ basis recursively determines $(4\ell-2)\beta_\ell^2-(4\ell+6)\beta_{\ell+1}^2=4a_\ell d_\ell+2d_\ell^2-2cd_\ell-2(a_j-a_k)(a_T-a_j)$ with zero lower boundary, yielding (1).

For $k=j$ let $U_T$ be the recoupling from pair 12 to 13, realized by transposition $(23)$. Include odd spins here. For either $h=L^{200}$ or $h=L^{20000}$, if the label interval $[l,u]=[|T-j|,\min(2j,T+j)]$ has length $D=u-l\ge h^3$, then

$$
 \max_{p,q}|(U_T)_{pq}|\le C h^{-1/8}. \tag{2}
$$

Here and below the bounds hold for all sufficiently large $m$. We recall the proof to make the change of logarithmic scale explicit. A column is a normalized eigenvector of the tridiagonal matrix above. At a row $p$ at least $h$ from both ends, putting $v=\max(2j,T+j)$ gives
$\beta_p^2\asymp j^2(p-l)(u+1-p)(v+1-p)/p\gtrsim j^2h^2$, since $v-l=u\asymp j$. Within $n+1$ rows, $n=\lfloor h^{1/4}\rfloor$, the relative variation of $\beta$ is $O(n/h)$ and the diagonal variation is $O(jn)$. With positive off-diagonals the column obeys $z_{t+1}+z_{t-1}=y z_t+O(n/h)$ around row zero in these local coordinates. For $y=2\cos\theta$, adding the two directions gives $z_t+z_{-t}=2\cos(t\theta)z_0+O(n^3/h)$ since the error propagator at distance $s$ is bounded by $s+1$. The sum of squared cosines is $\gtrsim n$ by pairing $t,2t$. For $|y|>2$, the sequence $|z_t|+C(n/h)t^2$ is convex, giving the same bound $|z_0|=O(n^{-1/2}+n^3/h)$. Symmetry in modulus treats an interior column, since the recoupling is a transposition. It also allows the two endpoint indices to be interchanged in estimating the recoupling entry.

For rows or columns below $h^3$, the trace of the product of the two pair projectors gives
$(2T+1)|U_{pq}|^2\le (2p+1)(2q+1)/(2j+1)$ by tracing out the two unshared spins. Then $T\asymp j$ and the bound suffices. For both indices close to ends and at least $h^3$, (1) gives $\beta_p+\beta_{p+1}\lesssim jD\sqrt{h/h^3}$. At the bottom use $\beta^2\lesssim j^3 hD/p$ and $pD\gtrsim jh^3$, at the top use $p\asymp j$ and $u+1-p\le h+1$. The gap $|2d_p-2a_q|$ is $\gtrsim jD$. Indeed, to $O(jh)$ the bottom-bottom value is $2T(3j-T)$, the top-top value is $-2T(T+3j)$ or $-(3j-T)(T+3j)$ according as $T\le j$ or $T\ge j$, and the bottom-top value is $-2T(T+j)$ or $-2j(3j-T)$, respectively. The row equation proves (2).

## 2. Four-body frame and sparse selection

On the spin-$I$ multiplicity space of the tensor product, let $\mathcal W$ denote the subspace antisymmetric in 12 and 34 and symmetric under pair interchange $(13)(24)$. It has an orthonormal basis of unordered even pairs $p,q$ with $|p-q|\le I\le p+q$, including equal pairs only for even $I$ by exchange parity. Let $P$ project onto full antisymmetry and $F=\sqrt3 P|_{\mathcal W}$ with target the fully antisymmetric subspace. Then

$$
 FF^*=3\mathbf1,\qquad K=F^*F=\mathbf1+R,\qquad
 R=-2\Pi_{\mathcal W}(23)|_{\mathcal W},\qquad
 -H=F\,\operatorname{diag}(X_p+X_q)\,F^*. \tag{3}
$$

In fact the subgroup preserving the pairing has order eight and acts by sign on $\mathcal W$. Coset representatives $1,(23),(24)$ in the antisymmetrizer give (3) since the two transpositions have identical compressions. Each of the six interactions has identical compression on the antisymmetric space. In particular $K^2=3K$.

Select labels $A=\{p:|X_p|>t\}$ with $t=L^{1/4}$. Their independent selection probability decays faster than any negative power of $L$. Write $C$ for unordered pairs with at least one selected label and $B$ for the remaining pairs. On $B$, let $P_p$ denote coordinate projection onto all pairs containing $p$, and $D_p$ the diagonal **count** of $p$ (two for $pp$). Put $M=K_{CB}$ and let $J$ be the exceptional set of labels within $3L^{600}$ of $j$ or $2j$. With probability tending to one, simultaneously for all spins,

$$
 \|R_{CC}\|\le\epsilon,\qquad
 \|M P_p\|\le\epsilon\quad(\text{all }p),\qquad
 \|P_pR_{BB}P_q\|\le\epsilon\quad(q\notin J),\qquad
 \epsilon=L^{-15}. \tag{4}
$$

For the middle bound we will use the stronger $L^{-900}$.

Here is the reduction and the probability estimate. In an ordered pairing, restriction to one label in the row and one in the crossed column fixes two pairs sharing one spin. Coupling the three involved spins first decomposes the overlap into a direct sum over their total $T$ of restrictions of $U_T$, up to phases and basis changes. The spectator only restricts the allowed $T$. This holds for sets of labels too, since the two relevant pair projectors commute with the three-spin Casimir. Restrictions involving the other labels only contract norms. An unordered pair space containing a given set of labels in at least one slot splits in the ordered basis according to the first slot in that set. Hence a constant factor (at most four before the factor two in $R$) suffices in these estimates. If $D<h^3$, all admissible labels lie within $3h^3$ of $j$ or $2j$ by the formula for $l,u$. The small choice of $h$ proves the last bound in (4). With high probability there are no selected labels even in the larger such window.

For the large choice of $h$ all remaining entries are bounded by $\mu=L^{-2400}$, and the full matrix has norm one. In every column, the sum of squares on selected rows is at most $L^{-2100}$ except with probability smaller than any power of $m^{-1}$, by scalar Bernstein with summand bound $\mu^2$, variance at most $\mu^2$ and superlogarithmically small mean. This also holds for deterministic sublists and for rows. It proves the strengthened middle bound. For the two-sided restriction use the split argument from Zhang–Cui §11. Split the labels into two fixed groups. After revealing the selected rows in one group, all columns restricted to these rows have squared norms at most $L^{-2100}$ and the sum of their outer products is at most the identity. Selecting columns independently from the other group gives a sum of outer products of norm at most $L^{-100}$ by matrix Bernstein (variance at most $L^{-2100}$, mean bounded by the selection probability), with the same negligible failure. The off-diagonal part of the selected principal matrix equals four times the expectation of this rectangular restriction, padded with zeros, over independent fair splits. By Markov, except with negligible probability over selection, the fraction of bad splits is at most $L^{-50}$. Their norms are at most one and the diagonal costs at most $\mu$. Union bounds over polynomially many rows and spins give (4).

We use [Tropp, Theorems 1.4 and 1.6](https://arxiv.org/pdf/1004.4389) throughout. For independent centered rectangular summands of norm at most $r$, with both sums of expected left and right squares bounded by $v$ in norm, the tail at $s$ is at most the sum of dimensions times $\exp[-s^2/(2v+2rs/3)]$. All matrix dimensions here are polynomial in $m$.

## 3. The quadratic term with shared coefficients

Condition on the selected set on the event (4), including its strengthened bound. This event depends on the set $A$ alone. The other coefficients remain independent centered normals truncated to $[-t,t]$, of common variance $1+o(1)$ and bounded fourth moment. Write

$$
 Y=\sum_{p\notin A}X_pD_p,\qquad V=F_B Y F_B^*,\qquad
 \Delta=\mathbf1_{\{p=q\}}\ \text{on } B,\qquad
 U=M(\mathbf1-\Delta)M^*.
$$

The notation $F_B$ restricts the columns. We claim with high conditional probability uniformly in $I$,

$$
 \|F_C^* V F_C\|=o(1/b),\qquad
 F_C^* V^2 F_C=8\mathbf1-2U+o(1) \tag{5}
$$

in operator norm. In particular $0\le U\le (2+o(1))\mathbf1$ since $MM^*=3K_{CC}-K_{CC}^2=2\mathbf1+O(\epsilon)$.

For the first claim $F_C^* V F_C=MYM^*$. The positive matrices $M D_pM^*$ have norms $O(\epsilon^2)$ and bounded sum, so Bernstein at $L^{-2}$ suffices. In the second claim expand $MYK_{BB}YM^*$. Terms with equal indices have positive matrix coefficients $M D_p K_{BB}D_pM^*$ of norms $O(\epsilon^2)$ and bounded sum since $\sum_p D_p^2=2\mathbf1+2\Delta$. The same concentration holds for the centered squares (summand bound $O(t^2\epsilon^2)$, variance bound $O(\epsilon^2)$). Their uncentered sum consequently equals, up to $o(1)$,

$$
 \sum_p M D_p K_{BB} D_p M^*
 =M(2\mathbf1+2\Delta)M^*+o(1)
 =8\mathbf1-2U+o(1).
$$

Indeed in the error from $R_{BB}$ each ordinary diagonal compression costs at most $\epsilon$ times the corresponding positive $M D_p^2 M^*$ in quadratic forms. The $O(L^{600})$ exceptional terms cost $O(L^{-1800})$ each by the strengthened bound. This is why the two overlap scales were separated.

For completeness consider all terms with different indices. Partition the weak labels into fixed disjoint sets $S,T$. Abbreviate $K_{BB}$ by $K'$ and form

$$
 V_T=K'\sum_{q\in T}X_qD_qM^*,\qquad
 Z_{ST}=\sum_{p\in S} X_p M D_p V_T .
$$

We have $\|V_T\|=O(t)$ deterministically. First, with negligible failure, $\max_p\|P_p V_T\|\le L^{-9}$. To see this, each coefficient $A_q=P_p K'D_q M^*$ has norm $O(\epsilon)$. The sum of $A_q A_q^*$ has norm $O(\epsilon^2)$ by $D_qM^*MD_q\le\epsilon^2 D_q^2$. For the reverse squares, split $K'=\mathbf1+R_{BB}$, using $(A+B)^*(A+B)\le 2A^*A+2B^*B$. The identity term sums to at most $4M P_p M^*$ up to the factor two, since all counts commute. The ordinary $R$ terms sum to at most $\epsilon^2\sum_q M D_q^2 M^*$ up to the same factor by (4). The exceptional terms have total norm $O(L^{600-1800})$. Tropp's rectangular bound now gives the assertion, including the union over $p$.

Condition on the $T$ variables with this property. The coefficients $A'_p=M D_p V_T$ have norm $O(\epsilon t)$, and

$$
 \sum_{p\in S} A'_p A_p^{\prime *}\ \le\ L^{-18}\sum_p M D_p^2 M^*,\qquad
 \sum_{p\in S} A_p^{\prime *} A'_p\ \le\ \epsilon^2 V_T^*\Big(\sum_p D_p^2\Big)V_T .
$$

Bernstein at $L^{-3}$ gives negligible failure. The full off-diagonal sum equals four times the fair-split expectation of $Z_{ST}$. As in §2 the bad-split fraction is at most $L^{-5}$ with high probability, and even on bad splits $\|Z_{ST}\|=O(t^2)$ by the diagonal count bound. This proves (5). Independence between spin blocks was never used.

## 4. A uniform loss for identical input pairs at nonzero spin

Let $i$ be the label attaining $W$. Fix $\eta>0$ small and for now suppose

$$
 \eta j\le i\le(2-\eta)j,\qquad |i-j|\ge\eta j,\qquad i\in A.
$$

If the coordinate $e=ii$ occurs at $I>0$, we claim

$$
 \langle e,Ue\rangle\ge c_\eta>0 \tag{6}
$$

uniformly in that $I$. This estimate is deterministic on (4). It must hold even when $I$ is very close to $2i$.

Work temporarily in the full tensor multiplicity space. Represent $e$ by the unit ordered coupled state $v=|(12)i,(34)i; I\rangle$. Put $w=(23)v$, $z=(12)w$, and $D=J_{12}^2-J_{34}^2$, where $J_{ab}^2$ is squared pair spin. Then

$$
 K v=v-w+z,\qquad Dv=0.
$$

Here $K v$ is embedded back in the ordered space. In fact $(12)(34)w=w$ and $(13)(24)w=w$ by conjugation and the symmetries of $v$, so $\Pi_{\mathcal W}w=(w-z)/2$. Also $D$ commutes with $(12)$. Let $\xi=(23)Dw=(J_{13}^2-J_{24}^2)v$. Then

$$
 \langle Dw,Dz\rangle=\langle \xi,(13)\xi\rangle .
$$

We compute the scale of $\xi$ explicitly. Put $\mathbf A=\mathbf J_1+\mathbf J_2$, $\mathbf B=\mathbf J_3+\mathbf J_4$. The transposed difference is

$$
 D'=(23)D(23)
 =(\mathbf J_1-\mathbf J_2)\cdot\mathbf B+
   \mathbf A\cdot(\mathbf J_3-\mathbf J_4).
$$

On an ordered state of labels $(p,q)$ the first term changes $p$ by one with $q$ fixed. Its adjacent entries are precisely (1) in magnitude with $T=I,k=q$ because the term equals $(\mathbf J_1+\mathbf B)^2$ minus operators diagonal in $p,q,I$, and its own diagonal is zero by exchange. The other term exchanges these roles. In particular the step $(i,i)\to(i+1,i)$ is admissible for $1\le I\le 2i$, and its magnitude $s$ satisfies

$$
 s^2=\frac{(2j+1)^2-(i+1)^2}{4(4(i+1)^2-1)}
 I(I+1)(I+2i+2)(2i+1-I)>0 .
$$

Every entry needed for the first two steps from $(i,i)$ is bounded by $C_\eta s$. Indeed in (1) the last two differences of squares factor into $I+k+1-\ell$, $I+k+1+\ell$, $\ell-I+k$, $\ell+I-k$. With $|k-i|\le1,|\ell-i|\le2$ these positive factors are bounded by constant multiples of $I,I+2i+2,2i+1-I,I+1$, respectively. The first ratio stays between positive constants depending only on $\eta$. There are at most four outgoing steps. It follows that

$$
 \|\xi\|\ge s,\qquad \|D^2 w\|=\|(D')^2v\|\le C_\eta s^2.
$$

The vector $\xi$ is supported on ordered labels with first spin in $\{i-1,i,i+1\}$. Between this subspace and its image by $(13)$ the overlap norm is $o(1)$ by the three-spin argument of §2 for the shared-spin pairs 12 and 32. The selected neighborhood is now deterministic, of size three, and the separation of $i$ excludes every narrow triple. Odd labels are covered by (2). Hence $\|DKv\|^2\ge(2-o(1))s^2$ and $\|D^2Kv\|\le 2C_\eta s^2$.

Let $Q_{\ne}$ project onto **all** unequal ordered pair labels. Cauchy–Schwarz gives

$$
 \|Q_{\ne}Kv\|\ge \frac{\langle Kv,D^2Kv\rangle}{\|D^2Kv\|}\ge c'_\eta.
$$

The part in $C$ has norm at most $\epsilon$ after removing equal pairs because $K_{CC}e=e+O(\epsilon)$. The squared mass remaining in $B$ is exactly $\langle e,Ue\rangle$. This proves (6). The scale $s$ cancels, which avoids a loss at the nearly aligned end.

## 5. Strict comparison

With probability tending to one $\max_p|X_p|\le 2b$ and $i\in A$. Also $W/b\to1$ in probability. Use the isometry $T=F_C K_{CC}^{-1/2}$ and orthogonal complement projection $Q=\mathbf1-TT^*$ on the antisymmetric space. If $C$ is empty the score is bounded by $\|V\|\le6t=o(b)$. Otherwise write $Y_C=\operatorname{diag}_{C}(X_p+X_q)$. The selected part is supported on $\operatorname{ran}T$ and has matrix $K_{CC}^{1/2}Y_C K_{CC}^{1/2}=Y_C+O(b\epsilon)$ there. From (5),

$$
 T^* V T=o(1/b),\qquad
 T^* V Q V T=8\mathbf1-2U+o(1).
$$

For $\lambda=2W+O(1/b)$, the complementary score is below $\lambda$ with high probability. Eliminating that block, the score exceeds $\lambda$ precisely when the largest eigenvalue of

$$
 T^*(-H)T + T^* V Q (\lambda-QVQ)^{-1} Q V T
 =Y_C+\frac{4\mathbf1-U}{b}+o_{\mathbb P}(1/b) \tag{7}
$$

exceeds $\lambda$. This follows by completing the square, with the same equivalence for strict inequality of the largest eigenvalue below $\lambda$. The expansion uses the bounded cross norm and $\|V\|\le6t=o(b)$, so replacing the resolvent by $\lambda^{-1}$ costs $O(t/b^2)$ uniformly. In the singlet all pairs are equal, $U=0$, and $ii$ occurs. Testing (7) at $2W+(4\pm\delta)/b$ for each fixed $\delta>0$ proves the claimed singlet expansion.

Write $W_2$ for the runner-up and suppose $b(W-W_2)\ge\kappa>0$. In a positive-spin block missing $ii$, the largest diagonal of $Y_C$ is at most $2W-\kappa/b$. If $ii$ occurs, the deficit of $bY_C-U$ below $2bW$ in any unit vector $x$ is at least

$$
 \kappa(1-|\langle e,x\rangle|^2)+\|U^{1/2}x\|^2 .
$$

This has a strictly positive lower bound depending only on $\kappa,\eta$. Indeed if the first term tends to zero, $x$ approaches $e$ up to phase and the second term is bounded away from zero by (6) and $\|U\|\le3$. Thus (7) with a threshold $2W+(4-\delta)/b$, for sufficiently small fixed $\delta=\delta(\kappa,\eta)>0$, excludes **every** nonzero spin with high probability on the indicated events, while the singlet exceeds the threshold.

Finally, the maximizing index is uniform, so the discarded label probability is $O(\eta)+o(1)$. The rescaled spacing $b(W-W_2)$ converges to a unit exponential. Indeed $m\overline\Phi(W)$ and $m\overline\Phi(W_2)$ are the first two order statistics of $m$ uniform variables on $[0,m]$. Their joint density on $0<u<v<m$ is $(1-1/m)(1-v/m)^{m-2}$, tending to $e^{-v}$. The Gaussian tail ratio $\overline\Phi(b+x/b)/\overline\Phi(b)\to e^{-x}$ uniformly on compact $x$ follows by Mills' bounds. Consequently $b(W-W_2)$ tends in law to $\log(v/u)$ under this limiting density. Conditional on $v$, $u/v$ is uniform. This also justifies the maximum asymptotics used above. Letting $\eta,\kappa$ decrease to zero **after** the shell limit proves the probability assertion.

## Checks and context

Run `python -B -I -X utf8 check.py` here. The [output](check_output.txt) is an independent finite-dimensional algebra check. It uses rational arithmetic in an unnormalized magnetic basis to test four-body identities and the second and fourth moments in §4, including endpoints. It does not test the probabilistic limit. This expert-review problem has no official checker.

The [Zhao–Arima–Yoshinaga review](https://arxiv.org/abs/nucl-th/0311050) gives the empirical background. The [Liu et al. study](https://arxiv.org/abs/2402.11278) considers prediction in finite model spaces. The argument here uses the same Gaussian coefficients in every block. Its large logarithmic cutoffs are asymptotic devices and give no estimate of the shell size where the effect becomes visible.

For a unit input $v$, the printed bounds are on $\|Q_{\ne}Kv\|^2$ before normalizing $Kv$, so a number above one is admissible. The basis used in the script has squared norm $1/\binom{2j}{r}$ at deficit $r$, with raising and lowering entries $r$ and $2j-r$. The highest vector at pair spin $i$ is the binomial expansion of a difference to power $2j-i$. Lowering in each pair and coupling the two resulting spin-$i$ multiplets by the same construction gives the test states.
