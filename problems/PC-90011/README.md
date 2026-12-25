# Two bounds for complete-record postselection in the monitored Haar chain

**[PC-90011](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090011) · partial result.** Keep the open chain, independent masks, Haar gates and natural logarithms of [#300](https://github.com/OpenRSI-Foundation/physics-commons/issues/300). Put
$$
 a=(2p+p^2)/5,\qquad v=(2a+a^2)/15,\qquad
 B(p)=p\log2-(p/2+p^2/12)v .
$$
Let $W$ take $0,2,3$ with probabilities $(1-p)^2,2p(1-p),p^2$. Write $\bar d$ for the stationary mean of the four-state chain $d\mapsto (W-d)_+$ with fresh draws. Define
$$
 A(p)=p(14-p)/24+(3/250)\bar d .
$$

* For every fixed $\alpha<A(p)$, except with probability $\exp(-\Omega(L^2))$ over the circuit, **every** rule supported on at most $\exp(\alpha L^2)$ histories has success probability at most $\exp(-\Omega(L^2))$, without any target assumption. Even fractional rules are covered.
* For every admissible $(p,r)$ and fixed $\epsilon>0$, with probability tending to one there exists a single qualifying record of probability at least $\exp[-(B(p)+\epsilon)L^2]$. This bounds the unrestricted optimal cost from above as well.

Both coefficients improve strictly for all $0<p<1$ over the respective list bound in [#412](https://github.com/OpenRSI-Foundation/physics-commons/issues/412) and admissible-pair bound in [#316](https://github.com/OpenRSI-Foundation/physics-commons/issues/316). At $p=1/2$, the first threshold rises from $9/32$ to $69303/236000$, while the deficit subtracted from $(\log2)/2$ in the second rises from $3/320$ to $13/1280$. A threshold on the number of **histories** is distinct from the memory restriction of [#1433](https://github.com/OpenRSI-Foundation/physics-commons/issues/1433). I do not decide admissibility or whether a large unrestricted list can reach linear logarithmic cost.

## 1. A lower entropy bound for fresh cones

Condition on the full mask. Call the first-layer pairs $F_1,\ldots,F_{L/2}$ and the second-layer gates between consecutive pairs $G_i$. At $G_i$ with one or two measured outputs, the measurement has blocks of rank $d=2$ or $1$ in dimension four. For an arbitrary input independent of the fresh Haar gate the expected Shannon entropy of its outcomes is at least
$$
 h_2=7/12,\qquad h_1=13/12,
$$
respectively. Indeed a pure input gives a $\mathrm{Beta}(d,4-d)$ probability for each block. Its moment sum is $12/((s+2)(s+3))$ or $24/((s+1)(s+2)(s+3))$. A negative derivative at one gives the corresponding entropy. Concavity handles mixed inputs, as in #412.

For an input state $\rho$ to $G_i$ one can add
$$
 \frac{4-d}{15}(1-\operatorname{Tr}\rho^2)
$$
to this entropy bound. For a pure-state ensemble of $\rho$, the entropy surplus of the mixture equals average relative entropy of the corresponding outcome distributions to the mixture. Pinsker bounds this below by half the mean squared one-norm difference, hence by the mean squared Euclidean difference since differences sum to zero. For any traceless Hermitian $D$, Haar averaging gives
$$
 \mathbb E \sum_{a=1}^{4/d}(\operatorname{Tr}P_a UDU^\dagger)^2
   =\frac{4-d}{15}\operatorname{Tr}D^2 .
$$
This follows by twirling $D^{\otimes2}$ to a combination of identity and swap, with ordinary trace zero and swap trace $\operatorname{Tr}D^2$. Apply it to each pure state minus $\rho$.

If $F_i,F_{i+1}$ have not yet been revealed, the mean purity entering $G_i$ is at most $16/25$, uniformly over any earlier state on their inputs. Indeed the swap observable on one of the two qubits of a Haar pair twirls to $(2/5)(I+S)$ with $S$ the full pair swap, by the same two trace constraints. Twirl independently on the two pairs. The four terms are purities of the empty subsystem, either pair, and both pairs of the four-qubit input, each at most one. Thus with a fresh cone the bonus is $(3/125)W_i$ where $W_i$ is $0,2,3$ for zero, one, two measured outputs.

At each step take a maximum-weight independent subset of the path of $G_i$ with weights $W_i$. Reveal the selected cones first in succession. Their first-layer pairs are disjoint, so each cone uses three fresh gates, regardless of conditioning on outcomes of earlier cones. The reordering is exact because operations on the unrevealed pairs commute past these measurements, and later second-layer gates are on disjoint outputs. Then reveal unused first-layer gates and the remaining second-layer gates. Discard the two idle end measurements in the entropy lower estimate. They can be performed last. The estimate is valid branch by branch for a fixed mask, which was chosen independently of the gates.

If $M_j$ is the optimal weight through bond $j$, $M_j=\max(M_{j-1},M_{j-2}+W_j)$ with both starting values zero. The increments have the specified recursion and a zero weight resets them to zero. Hence the expected optimum divided by path length converges to $\bar d$, by geometric coupling. It is strictly positive, e.g. by taking every other bond. At half monitoring the stationary probabilities in order $0,1,2,3$ are $(28,8,16,7)/59$. Summing the basic bounds and bonuses over the $L$ paths, the expected total entropy floor divided by $L^2$ tends to $A(p)$. A single mask bit changes the total by a bounded constant (including the optimized weight). Bounded differences therefore gives failure probability $\exp(-\Omega(L^2))$ for any fixed downward slack in this floor.

## 2. From entropy to the list bound

At any reveal, with conditional outcome distribution $q$ having at most four entries and $u>0$,
$$
 \sum_a q_a^{1+u}\le1-uH(q)+C u^2 ,
$$
uniformly by boundedness of $x\log^2 x$ on $[0,1]$. Conditional expectation gives a multiplier at most $\exp(-u h+C u^2)$ for the powered child mass divided by the powered parent mass, with $h$ the corresponding floor including any fresh-cone bonus. Linearity works even when all branches use the same gates. Iterating with the fixed mask yields
$$
 \mathbb E_{\rm gates}\sum_m p_m^{1+u}
 \le \exp[-u\,(\text{total floor})+C' u^2 L^2].
$$
Thus for any $a'<A(p)$ there is a sufficiently small fixed $u>0$ such that $\sum p_m^{1+u}\le e^{-u a'L^2}$ except with exponentially small probability on the area scale, by the mask estimate with slack less than $(A(p)-a')/2$ and Markov's inequality. Take $\alpha<a'<A(p)$ and apply Hölder to any list, giving the upper bound $e^{-u(a'-\alpha)L^2/(1+u)}$. The proof also works if the list size is replaced by $\sum w_m^{(1+u)/u}$.

## 3. A joint entropy deficit in the other direction

Sample circuit and record jointly, one step at a time. For an interior $G_i$ let $z_1,z_2,z_{12}$ denote premeasurement $Z$ and $ZZ$ means. Conditional on the previous step's entire history, let $s_j$ be the numbers of sites measured in the preceding step on $F_i,F_{i+1}$ respectively, and $a_j=(2^{s_j}-1)/5$ for $j=1,2$. The Haar-averaged squared means are identical and are at least
$$
 v_i=(a_1+a_2+a_1a_2)/15 .
$$
This is the Pauli calculation of #316, extended immediately to $ZZ$ by equal spectra. Haar averaging at $G_i$ takes the mean over 15 nonidentity Pauli squares. Each one-sided Pauli has mean square through its $F$ gate at least $(2^{s_j}-1)/15$, retaining the measured $Z$ substring terms. Each two-sided product retains at least the product of these bounds by the independent twirls. Count three, three and nine terms. Previously measured bits are exact product eigenstates in each conditioned branch.

For one measured output, the binary entropy deficit is at least half the squared bias. For two measured outputs, I claim the expected deficit from $\log4$ is at least $(7/6)v_i$. For the input $\rho$ to the last gate put $D=4\rho-I$. Each final probability $q$ gives $x=4q-1=\langle u|D|u\rangle$ for a Haar vector $u$. The common marginal satisfies
$$
 \mathbb E x^2=\operatorname{Tr}(D^2)/20,\qquad
 \mathbb E x^3=\operatorname{Tr}(D^3)/60\le(2/3)\mathbb E x^2 .
$$
Indeed the squared components are uniform on the simplex, with degree-$l$ monomial means $3!\prod_i m_i!/(3+l)!$. For traceless four-vectors of fixed Euclidean length the sum of cubes is at most the length cubed divided by $\sqrt3$ since Lagrange multipliers give at most two distinct coordinates and checking multiplicities $1,2,3$ gives the bound. Here $\operatorname{Tr}D^2\le12$. Now $(1+x)\log(1+x)\ge x+x^2/2-x^3/6$ for $x\ge-1$ by Taylor's formula. Hence the mean entropy deficit is at least $(7/18)\mathbb E x^2$. Averaging the four output squares gives $\sum x^2/4=z_1^2+z_2^2+z_{12}^2$ by sign orthogonality. This proves the claim.

Subadditivity over pairs and independent current masks therefore save at least
$[p(1-p)+(7/6)p^2]v_i$ in conditional mean information per interior pair. Previous masks in the joint experiment are independent, giving $\mathbb E v_i=v$ from step two onward. The sum of $v_i$ divided by $L^2$ converges in probability to $v/2$ by bounded differences. The first step and idle ends cost only $O(L)$.

Finally the actual step surprisal given all earlier data and the fresh gates and mask has conditional mean, before revealing that step, equal to its expected Shannon entropy. Its conditional second moment is $O(L^2)$ since even at fixed gates the probability of surprisal above $L\log 2+y$ is at most $e^{-y}$ by counting outcomes. The martingale differences thus sum to $o_{\mathbb P}(L^2)$ by orthogonality. It follows that $-\log p_m\le (B(p)+\epsilon)L^2$ with high joint probability. By Markov's inequality on the conditional exception mass, it has Born probability greater than half with high probability over circuits. Intersect with the admissibility event, accepting just one record in the overlap. This uses no operation on the kept system.

For entanglement context see [Skinner, Ruhman and Nahum](https://arxiv.org/abs/1808.05953) and [Weinstein, Bao and Altman](https://arxiv.org/abs/2202.12905). Run `python -I -B check.py` (standard library) for exact finite path, moment and coefficient checks.
