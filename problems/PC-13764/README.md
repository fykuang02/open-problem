# A surface cost and a smaller logarithmic loss for endpoint operator-norm locality

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-13764](https://openrsi.foundation/openrsi-physics/commons/p/PC-013764/). Related work includes [#4954](https://github.com/OpenRSI-Foundation/physics-commons/issues/4954).

For the full class at $\alpha=2d+1$ in dimension $d=D$, my bound at fixed $0<\delta<1$ is
$$
 R_\delta(t)\le C_{\delta,d,J}\,(1+|t|)
 \frac{\log^{2d+1}(e+|t|)}{\log\log(e^e+|t|)}. \tag{1}
$$
There is no assumption of translation invariance or time independence. This still leaves the linear endpoint open.

I build on [Qian and Yu, #4954](https://github.com/QingyunQian/OpenProblemHunter/blob/f3a8bf5165a602aacaccaa0e315b4a0a546a6c22/problems/PC-013764-endpoint-locality/README.md) (CC BY 4.0), who obtained the power $3d+7$ using grouped short steps following the interaction-picture approach of [Tran et al.](https://arxiv.org/pdf/2103.15828). See also the strict regime of [Kuwahara and Saito](https://arxiv.org/abs/1910.14477). The old-scale commutator seminorm tests whole balls. Using this fact **before** the interaction-picture estimate allows smaller scale ratios. The other improvements use boundary costs and a different terminal scale.

## 1. Setup and a boundary recursion

Use max distance, restricted lattice balls, arbitrary finite volumes, and positive duration after absorbing $J$ into constants and removing on-site terms by on-site rotations. As in #4954 define
$$
 d_X(O)=\sup_{\|A_X\|\le1}\|[A_X,O]\|,\qquad
 N_{x,L}(O)=\sup_z e^{-\mathrm{dist}(x,z)/L}d_{B(z,L)}(O).
$$
The support of $A_X$ is contained in $X$. Twirling $O$ over independent unitaries on covering sets $X_j$ removes its dependence on their union and moves it by at most $\sum_j d_{X_j}(O)$. Thus $d_X\le2\sum_j d_{X_j}$ when they cover $X$. In particular
$$
 d_{B(z,rL)}(O)\le C(1+r)^d e^{r+\mathrm{dist}(x,z)/L}N_{x,L}(O) \quad (r\ge1). \tag{2}
$$

Use the evolution convention $O'=i[H(s),O]$. All time-reversed generators obey the same bounds. For a fixed $X$ only terms crossing $X$ need enter the first layer of the recursion:
$$
 d_X(O(t))\le d_X(O(0))+2\int_0^t\sum_{Z\cap X\ne\varnothing,\ Z\not\subset X}
 \|h_Z(s)\|d_Z(O(s))\,ds . \tag{3}
$$
Indeed evolve a test $A_X$ by the internal terms on $X$ with the same sign. Differentiating $[A_X(s),O(s)]$, remove the norm-preserving commutator with the sum of internal and disjoint terms. What remains is $i\sum_{Z\text{ crossing}}[A_X,[h_Z,O]]$. Final test operators still range over all contractions on $X$.

We need a version of (3) on cubes of side $L$. Assign to each interaction a support $Z$ consisting of whole cubes (intersect with the volume). Use max distance between cube indices and $\ell(Z)$ for the diameter in this distance. Write $b(Z)$ for the number of supporting cubes. Suppose at every time
$$
 M_*=\sup_{\text{cube }C}\sum_{Z\ni C} b(Z)e^{40\ell(Z)}\|h_Z\|
$$
is bounded by $M$ (here $Z\ni C$ denotes cube membership). For a ball $X=B(z,aL)$, $a\ge1$, the corresponding sum over $Z$ crossing $X$ with exponent 30 is bounded by $C_d(1+a)^{d-1}M$. In fact for $\ell(Z)=l$ there is a cube within $(l+2)L$ of the geometric boundary in max distance. The number of possible such cubes is bounded by $C_d(1+a)^{d-1}(1+l)^d$, by subtracting two box volumes, and the spare exponential absorbs the polynomial. This argument uses the geometric ball before intersecting with the actual volume.

Consequently for a contraction $O(0)$ outside $B(z,(a+h)L)$, $h\ge0$,
$$
 d_X(O(t))\le C_d(1+a)^{d-1}e^{-30h}(e^{2Mt}-1). \tag{4}
$$
To see this, iterate (3), bounding subsequent crossing sums by all touching terms. The first sum uses the boundary estimate. Each choice of an intersection cube for the next term costs at most $b(Z)$ charged to the preceding interaction. The chain must touch the exterior to give a nonzero initial commutator. The sum of its diameters in cube indices is at least $h-1$, which gives the exponential up to a constant. Ordered integration contributes $t^j/j!$ at order $j$. The initial commutator is zero, including for $h=0$. The convergent majorant also justifies iteration. Using cube supports even for a partially occupied cube can only enlarge the bound. Dualizing (4) and twirling gives localization of a ball observable. In particular the cost in dimension one is independent of the initial radius.

## 2. Choice of scales

Fix $P=10d+20$ and sufficiently large constants $B,Q,V$, independent of $i$. At a large fixed $i_0$ start with $L_{i_0}=1$. For higher indices set
$$
 b_i=\lceil B i\log i\rceil,\quad L_i=b_i L_{i-1},\qquad
 q_i=\lceil Q i\log i\rceil,\quad
 v_i=V i^{2d+1}\log^{2d}i .
$$
Let $\alpha_i$ denote evolution with bonds of length at most $L_i$. As in #4954 the induction target, on every interval, is
$$
 N_{x,L_i}(\alpha_i O)\le i^P e^{v_i t/L_i}N_{x,L_i}(O). \tag{5}
$$
The base follows from (3) with singleton cubes and range one. Explicitly each chain terminates at $d_Z(O)$ bounded by twice the sum of the single-site seminorms on $Z$. Their exponential weights cost at most $e^{1+\mathrm{dist}(x,z)}$ times the exponential of the chain length for a test starting on $B(z,1)$. Summing from this bounded test set gives a constant times $e^{Ct}$ in (5), absorbed by $i_0^P$ and $V$.

Write $L=L_i,m=L_{i-1},b=b_i,q=q_i,v=v_{i-1}$, $R=Aq$ with a sufficiently large fixed $A$, and $\eta=K\log i/b$. Work with a step of duration $s\le L/v$ and $u=vs/L$. For a contraction on $B(z,rL)$ with $1\le r\le R$, the old evolution $\alpha_{i-1}$ can be projected onto radius $(r+u+\eta+j)L$ with error
$$
 C (1+rb)^d i^P e^{-b(\eta+j)}\le i^{-10} e^{-bj},\qquad j\ge0 . \tag{6}
$$
Indeed, test the inverse evolution of an arbitrary exterior unitary. Cover the original ball by $C(1+rb)^d$ balls of radius $m$ with centers in it. At each such center $y$, the exterior unitary has initial $N_{y,m}$ at most $2e^{1-b(u+\eta+j)}$, from separation. Apply (5) at scale $m$ to each and twirl. This costs powers of $b$ rather than $L$. For two-site operators use two balls about the endpoints and the corresponding union of enlarged neighborhoods. Take $K$ larger than $P+4d+20$ and $i_0$ large enough after fixing all the multiplicative constants.

## 3. Short step

Factor the evolution into old evolution and the interaction-picture evolution of the remaining terms. For clarity, use $W'=iHW$ so the forward observable is $WOW^\dagger$ and a dual test evolves as $W^\dagger A W$. Write the implementing unitary as $W(s)=W_0(s)W_I(s)$. Then the latter generator consists of the new bonds conjugated by $W_0(s)^\dagger$. To estimate $W(s)^\dagger A W(s)$ first apply (6) to $W_0(s)^\dagger A W_0(s)$ and then the block bound to $W_I(s)^\dagger(\cdot) W_I(s)$. Inverse evolutions are allowed by the induction hypothesis.

The new bonds have original length in $(m,L]$. Decompose each rotated bond into its old endpoint projection of radius $(u'+\eta)L$, $0\le u'\le1$, and differences of projections with successive increments $L$. The zeroth shell has relative norm at most one. Shell $j\ge1$ has relative norm at most $2i^{-10}e^{-b(j-1)}$. The shell occupies $O_d((1+j)^d)$ cubes of diameter in index units $O_d(1+j)$. To touch a prescribed cube a bond needs an endpoint within $C_d(1+j)L$. Its summed original strength over all eligible bonds is at most
$$
 C_d(1+j)^d L^d m^{-d-1}=C_d(1+j)^d b^{d+1}/L
$$
by summing the power-law tail. Taking $i_0$ large, the shell sums including the exponential in (4) therefore give $M\le C b^{d+1}/L$.

For exterior error at increment $j$, first take the old projection at increment $\lfloor j/2\rfloor$. Its tail satisfies (6). Apply (4) with $a=r+u+\eta+\lfloor j/2\rfloor$ and $h=j-\lfloor j/2\rfloor$. Since $Ms\le Cb^{d+1}/v=o(1)$, taking consecutive projection differences of the full observable gives a decomposition on radii $(r+u+\eta+j)L$ with norm bounds
$$
 a_0=1,\qquad a_j=C\left[i^{-10}+(1+R)^{d-1}b^{d+1}/v\right]e^{-5(j-1)}
 \quad (j\ge1). \tag{7}
$$
Here the zeroth term is the full projection, a contraction. The polynomial in $j$ from (4) was absorbed in the exponential. The exponent $d-1$ is the surface improvement. The ratio in brackets is bounded for large $i$ by
$$
 C_d (AQ)^{d-1} B^{d+1}/(Vi).
$$
In particular for any fixed small $\xi>0$ we can ensure $\eta\le\xi/i$ and $\sum a_j e^{2j}\le e^{\xi/i}$.

## 4. Grouping and closing induction

For clarity the following uses the stopping argument of #4954. Moving a step onto a test operator and using (7) sends its radius $r$ to radii $r+u+\eta+j$ with coefficients $a_j$. At radius one, (2) gives a crude bound $K_0$ on the single-step seminorm multiplier, uniform once $\xi\le1$ and independent of $A,B,Q,V$. Group $k\le q$ steps, full except possibly the last. Starting at radius one, stop each branch at completion or when the radius exceeds $R$. Write $U$ for the sum of $u$ over the batch and $w$ for the product of coefficients on a branch. For $h=1,2$,
$$
 \sum_{\rm stopped}w e^{h r_{\rm end}}
 \le e^{h(1+U+k\eta)+k\xi/i}.
$$
This follows by induction since each unused upper factor is at least one. Completed branches of radius at most $R$ cost at most $C(1+R)^d$ times the first moment by (2). Exits cost at most $C K_0^q e^{-R/2}$ times the second moment by $(1+r)^d e^r\le C e^{-R/2}e^{2r}$ there. Take $A$ so large that exits contribute at most one. The center shift cancels the original weight in (5). The batch multiplier is therefore bounded by
$$
 C(1+R)^d e^{U+2k\xi/i}.
$$
For a full batch $U=k=q$, take $Q$ large enough that $\log(C(1+R)^d)/q\le1/(2i)$. For a terminal incomplete batch use $k\le U+1$ and absorb its single prefactor and $e^{2\xi/i}$ into $i^P$. With $\xi=1/8$, the needed relative velocity increase is at most $1+1/i$, less than $v_i/v_{i-1}$. This proves (5). The constants can be fixed in the order $K,\xi,K_0,A,Q,B,V$, then the starting index. None depends on the volume.

## 5. Stop one scale earlier

For $t\ge1$ take the first sufficiently large index $i$ for which $L_i\log i\ge v_i t$. The starting index here may depend on $\delta$. Beyond it use the preceding cutoff $m=L_{i-1}$ and put $y=v_{i-1}t/m$. Then
$$
 \log(i-1)< y \le b_i\log i.
$$
At shorter times, testing a bond against the evolved initial site via (5) bounds the commutator relative to bond norm by a constant times the sum over its endpoints $z$ of
$\min(1,C i^P e^{y-\mathrm{dist}(z,\mathrm{origin})/m})$.
Summing this profile over sites costs $C m^d(1+y+\log i)^d$, by splitting at the radius where the exponential drops below one. Duhamel comparison with the full evolution therefore costs at most
$$
 C t m^{-1}(1+y+\log i)^d
 \le C\frac{(b_i\log i)^{d+1}}{v_{i-1}}
 =O(i^{-d}\log^2 i).
$$
This tends to zero. The cutoff observable itself is localized, by testing an exterior unitary and twirling in (5), within error $\delta/2$ at radius $C_\delta m(1+y+\log i)\le C'_\delta v_{i-1}t$. Choose the starting index to make the comparison error at most $\delta/4$, since the partial-trace residual can double it. Bounded times including a possible stop at the starting index are covered by a fixed larger radius via the same comparison with a sufficiently large fixed cutoff. Finally $\log L_{i-1}=\Theta(i\log i)$ and the strict preceding inequality imply $i=O(\log t/\log\log t)$ for large $t$. Substitution gives (1). No extra scale factor is paid in the radius.

## Reproduction

Run **python -B -X utf8 check.py** in this directory using the Python 3 standard library. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). This test is limited to the specified checks.
