# Spin streaming at every vanishing wave number in the Haldane–Shastry chain

Partial result for [PC-2166](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2166). At infinite temperature and any fixed filling, the spin-weighted Lax observable streams with velocity $Jk/2$ for **every** sequence $1\le r=o(L)$ of Fourier indices. The operator error is $O_T(\sqrt{(r-1)/L})$. The error for the longitudinal spin correlation relative to the finite midpoint sum is $O_T((r-1)/L)$. An exact static resolvent formula below also proves the conjectured second-harmonic spectral weights in [Chen, #7790](https://github.com/OpenRSI-Foundation/physics-commons/issues/7790).

The observables carry spin. These results do not separate the individual Bethe strings, establish positive-temperature estimates or give a hydrodynamic law for arbitrary initial states.

## 1. Statement and relation to prior work

Use the zero-field Hamiltonian on sites $j=0,\ldots,L-1$,

$$
H=J(\pi/L)^2\sum_{i<j}
\frac{\mathbf S_i\cdot\mathbf S_j}{\sin^2(\pi(i-j)/L)},\qquad J>0 .
$$

Set $q=2\pi/L$, $q_r=rq$, $1\le r<L$, $z_j=e^{iqj}$, $Z=\operatorname{diag}(z_j)$, $u=(1,\ldots,1)^t$, $S=\operatorname{diag}(S_j^z)$. Use the scalar matrix $D$ and the exchange Lax matrix $\mathcal L$ with zero diagonals and

$$
D_{ij}=q\frac{z_i}{z_i-z_j},\qquad \mathcal L_{ij}=D_{ij}P_{ij}\quad(i\ne j)
$$

where $P_{ij}$ interchanges the two spins. Write

$$
X_r[f]=u^\dagger Z^{-r} S f(\mathcal L)u,\quad
X_r(s)=X_r[e^{-iJks/2}],\qquad S_r=X_r(0).
$$

A superscript $[t]$ on an operator denotes Heisenberg evolution. Let $\rho=\operatorname{diag}(p,1-p)^{\otimes L}$ for $0<p<1$ and $\chi=p(1-p)$. This is the fixed-filling product ensemble, with $p$ the up-spin probability. In the notation of Bulchandani and Ha, $\chi=1/(4\cosh^2\tilde h)$. In particular $p=1/2$ gives the normalized trace. Use $\langle A,B\rangle_\rho=\operatorname{Tr}(\rho A^\dagger B)$ and its norm $\|\cdot\|_\rho$. Stationarity follows from spin conservation.

**Theorem.** Let $\eta=(r-1)/L$ and $k_m=q((L-1)/2-m)$, $0\le m<L$. Uniformly for $|s|+|\tau|\le T$,

$$
\frac{\|X_r(s)^{[\tau/q_r]}-X_r(s+\tau)\|_\rho}{\sqrt L}
\le C_{J,T}|\tau|\sqrt\eta .
\tag{1}
$$

For $\phi(k)=\int e^{-iJks/2}\,\mu(ds)$ with a finite complex measure supported on $|s|\le T-|\tau|$, the same bound times $\|\mu\|_{\rm TV}$ applies to $X_r[\phi]^{[\tau/q_r]}-X_r[e^{-iJk\tau/2}\phi]$ with the same normalization. At $p=1/2$, $s=0$, $r\ge3$ the scale in (1) is sharp for all sufficiently small fixed nonzero $|\tau|$, as shown in §4. Moreover

$$
\begin{aligned}
C_r(\tau)&=\frac1L\langle S_r,S_r^{[\tau/q_r]}\rangle_\rho\\
&=\frac{\chi}{L}\sum_{m=0}^{L-1}e^{-iJk_m\tau/2}
+ O_{J,T}(\eta)\\
&=\chi\,\frac{\sin(\pi J\tau/2)}{\pi J\tau/2}
+O_{J,T}(\eta+L^{-2}).
\end{aligned}
\tag{2}
$$

The last step is midpoint quadrature. All constants can be taken independent of $p$. Even $r=\lfloor L/\log L\rfloor$ is allowed as $L\to\infty$.

[Bulchandani and Ha, Eqs. (45), (46), (79), (81)](https://arxiv.org/pdf/2407.08727) give the kinetic prediction, the infinite-temperature sinc profile and the empirical longest-wavelength formula. [Peysson](https://arxiv.org/abs/cond-mat/0302333) studies the structure factor by form factors. The Lax construction draws on [Bernard et al.](https://arxiv.org/abs/hep-th/9301084) and the frozen exchange framework of [Inozemtsev and Sasaki](https://arxiv.org/abs/hep-th/0105164). [Bulchandani and Essler](https://arxiv.org/pdf/2609.03018) derive transport for the quantum Calogero model and discuss the difficulty of identifying spinons from a Lax spectrum here.

The [pinned solution of Chen, Theorems 1–6 and §6 open questions](https://github.com/Schuture/physics-commons-solutions/blob/a4f45ee072dd6dcf5e449190c5d3c3620fe562a1/swarm/PC-002166/solution.md) proves a state-independent raw spectrum, exact $r=1$ streaming and correlation, a polarized estimate for $r=2$, and a general unpolarized $O_T(r/\sqrt L)$ bound under $24\pi JT r\,2^{r/2}\le\sqrt L$. I use Chen's spatial commutator. The new estimate handles all harmonics of its remainder together, by projecting the momentum sums of at most two groups of operator factors. A separate resolvent calculation gives the static input for (2).

## 2. A remainder with one restricted Fourier multiplier

For $E^{ab}=|a\rangle\langle b|$ define $\widetilde P_{ij}=\sum_{a,b} E_i^{ab}E_j^{ba}$. This equals $P_{ij}$ off the diagonal and $2I$ on it. Let

$$
F_{ij}=q\sum_{b=1}^{r-1}(1-b/r)z_i^b z_j^{-b},\qquad
G_r[f]=u^\dagger Z^{-r}S (F_{ij}\widetilde P_{ij})_{ij}f(\mathcal L)u ,
$$

$$
R_r[f]=G_r[f]-q(r-1)X_r[f] .
$$

Chen's identity in this convention is

$$
i[H,X_r[f]]=-i q_r (J/2)\big(X_r[kf]+R_r[f]\big).
\tag{3}
$$

For clarity, take $\mathcal M_{ij}=-Jq^2 z_i z_j P_{ij}/(2(z_i-z_j)^2)$ for $i\ne j$ and set diagonal entries by zero row sums. The Lax identities $[H,\mathcal L]=[\mathcal L,\mathcal M]$ and $[H,u^\dagger S]=u^\dagger S\mathcal M$ give the left side as $-i u^\dagger S[Z^{-r},\mathcal M] f(\mathcal L)u$. Expanding the difference of $r$th powers gives the off-diagonal entries in (3). On the diagonal $2F_{ii}=q(r-1)$ cancels the subtraction exactly.

A translation-covariant vector of operators has entries $Y_j=T_jY_0$ for site translation $T_j$. The scalar matrices $D,F$ act at its origin by Fourier multiplication in the total translation momentum $\ell\in\mathbb Z/L$, with $T_j$ eigenvalue $z_j^\ell$. Their multipliers are

$$
d_0=q(L-1)/2,\qquad d_\ell=q(\ell-(L+1)/2)\ (1\le\ell<L),
\qquad f_\ell=2\pi(1-\ell/r)\mathbf1_{1\le\ell<r}.
$$

For $D$, pair offsets $j,-j$ to obtain $d_0$ and take successive differences by the geometric sum. In particular $\|D\|\le\pi$, $\|F\|\le2\pi$. The multiplier of $F$ is supported on $I_r=\{1,\ldots,r-1\}$, excluding both $0$ and $r$.

For $X_r[k^n]$, expand the exchange entries into matrix units. Along each path of $n$ links, adjacent matrix units at the intermediate site multiply directly. The ordered product becomes

$$
\sum_{a_0,\ldots,a_n}
 E_{j_0}^{a_0a_1} E_{j_1}^{a_1a_2}\cdots E_{j_n}^{a_na_0}.
\tag{4}
$$

This includes $n=0$ by the diagonal sum. No reordering is necessary at repeated sites. Consequently each of $2^{n+1}$ terms starts from the identity and alternates $n+1$ local left multiplications by contractions with $n$ scalar $D$ links, ending in the Fourier sum $\sum_j z_j^{-r}Y_j$. The leftmost factor absorbs $S_j^z$. For $G_r[k^n]$ there are $2^{n+2}$ terms with a further $F$ link followed by one local multiplication on the left. Its leftmost factor absorbs the spin instead. This representation uses only one local multiplication per vertex.

## 3. Two momentum sums in the product operator space

At one site take the operator Hilbert space for the product inner product, with unit vector $I$ and three-dimensional orthogonal complement $K$. A degree-$d$ tensor has $d$ sites in $K$. Represent it isometrically by a symmetric tensor $w_d$ in $(\ell^2(\mathbb Z/L)\otimes K)^{\otimes d}$, zero when any two site positions coincide. A basis tensor on distinct sites maps to the sum over the $d!$ orderings divided by $\sqrt{d!}$. We use the full ordered tensor space for Fourier projections, which need not preserve the distinct-site condition.

For any nonempty subset $B$ of slots, $P_B(\ell)$ projects onto the sum $\ell$ of their momenta. Use the Fourier vectors $L^{-1/2}\sum_x z_x^{-\ell}|x\rangle$. If $\Pi_j$ fixes slot $j$ at **position zero** and $j\in B$, then

$$
\|P_B(\ell)\Pi_j v\|=L^{-1/2}\|\Pi_j v\| .
\tag{5}
$$

Indeed at fixed other momenta the remaining Fourier momentum is uniquely prescribed. For a set of $b$ permitted sums the factor becomes $\sqrt{b/L}$. The adjoint bound holds for $\Pi_j P_B$ as well. For a degree-$d$ tensor let $P_{\rm all}$ refer to all its slots. The Fourier sum divided by $\sqrt L$ is exactly $\sqrt L P_{\rm all}(r)Y_0$ in this representation. Degree zero has total momentum zero.

Fix $N=n+2$, $a=\sqrt N$. For the intermediate tensors of degree at most $N$, put

$$
B_N(w)=\max_{d,m,B_j,\ell_j}
a^{-m}L^{m/2}
\left\|\prod_{j=1}^m P_{B_j}(\ell_j)w_d\right\| ,
\tag{6}
$$

where $0\le m\le2$ and the groups are nonempty and disjoint. The empty product controls the ordinary degree norms. A $D$ link costs at most $\pi$ because it is a multiplier of the total and commutes with all these projections. It preserves the distinct-site constraint by simultaneous translation.

**Local estimate.** A left multiplication at position zero by a one-site contraction costs at most $12a$ in (6), for degrees within the budget. Such a multiplication has norm at most one also for the polarized inner product, by $A^\dagger A\le I$. Split its one-site matrix according to $\mathbb C I\oplus K$.

* With degree unchanged its action is $\lambda I+\sum_j\Pi_j R_j$, with $|\lambda|\le1$ and $\|R_j\|\le2$ on the internal label. Unmarked slots (outside all groups) contribute at most $2$ times the projected norm, since distinctness of their positions persists under the other projections. For slots in one marked group first project the other groups. Then use (5), the triangle inequality and Cauchy–Schwarz over the slots of this group. The cost before the weights in (6) is at most $2\sqrt{d/L}$ times the norm with this group's projection removed. Here the positions within this group are still distinct before its own projection. After weighting, the cost is at most $2\sqrt d/a\le2$ per group. The total is at most $7$.
* The annihilation part from degree $d+1$ is $\sqrt{d+1}$ times contraction of the last slot at zero with a linear functional of norm at most one. This follows from the symmetric normalization. The tested groups can all be taken among the remaining slots, so this costs at most $a$.
* Creation from degree $d-1$ first excludes occupation at zero by $Q=I-\sum_j\Pi_j$ on distinct positions. The same argument as for unchanged degree gives cost at most $4$ for $Q$. Then insert a vector of norm at most one at position zero in each possible slot and sum with factor $1/\sqrt d$. For an unmarked new slot the projections pass through to the old slots. For a marked one (5) removes that group's projection at cost $1/\sqrt L$, or $1/a$ after weighting. The triangle inequality gives total cost at most $4\sqrt d$.

The asserted bound follows. In particular before an extra $F$ link, or at the end of an ordinary term of (4),

$$
B_N(w)\le B_n^*=(12a)^{n+1}\pi^n .
\tag{7}
$$

## 4. Operator and correlation estimates

Write $A_n=2^{n+1}a^6 B_n^*$ and $\mathcal A(x)=\sum_{n\ge0} A_n x^n/n!$. This series is entire since $A_n$ grows at most as a fixed exponential times $(n+2)^{(n+7)/2}$. We prove

$$
\begin{aligned}
\|X_r[k^n]\|_\rho/\sqrt L&\le A_n,\\
\|R_r[k^n]\|_\rho/\sqrt L&\le18\pi A_n\sqrt\eta,\\
|\langle X_r[k^m],R_r[k^n]\rangle_\rho|/L
 &\le22\pi A_m A_n\eta .
\end{aligned}
\tag{8}
$$

The first inequality uses one group in (6) followed by the sum over at most $N$ positive degrees in squared norm. For the second, in a single term of $G_r[k^n]$ write $v=Fw$ for the tensor immediately before the last local multiplication. By orthogonality of total momenta,

$$
\|v_d\|\le2\pi a\sqrt\eta\, B_n^*,\qquad
\|\Pi_j v_d\|\le\sqrt\eta\,\|v_d\|.
\tag{9}
$$

In particular $v_0=0$. For positive output degree $d$ the last projection is $P_{\rm all}(r)$. The scalar part of the multiplication vanishes under it. The unchanged-degree corrections cost at most $2\sqrt{d/L}\|v_d\|$ by (5) and distinctness. Creation costs at most $\sqrt{d/L}\|v_{d-1}\|$ by (5) and $\|Q\|\le1$ on distinct sites. For annihilation the first $d$ slots must sum to $r$ and the last one to $b-r$ with $b\in I_r$. These two disjoint restrictions give

$$
\|P_{\{1,\ldots,d\}}(r)v_{d+1}\|
 \le 2\pi a^2\sqrt{\eta/L}\, B_n^* .
\tag{10}
$$

Multiplying by $\sqrt{d+1}$ bounds the annihilation contribution. Thus after multiplying by $\sqrt L$ and summing degrees in squared norm, one term costs at most $8\pi a^4\sqrt\eta B_n^*$. Counting terms and subtracting $q(r-1)X_r[k^n]$ proves the second inequality.

For the last inequality let $b_*=\sqrt{m+2}$ and $y=P_{\rm all}(r)y_d$ be one projected degree of a term on the left. Thus $\|y\|\le b_*B_m^*/\sqrt L$ and $\|\Pi_j y\|\le b_* B_m^*/L$. The normalized inner product of Fourier sums contributes a factor $L$. We give the bounds **before** this factor, omitting a common $B_m^*B_n^*$.

1. In the unchanged-degree part insert $\Pi_j$ on both sides of each position-zero operation. By (9) this costs at most $4\pi d a b_*\eta/L$.
2. In annihilation, after the projection in (10), the last momentum lies in $I_r-r$. Contracting at position zero gains a further $\sqrt\eta$ by (5). With the left norm this costs at most $2\pi a^3 b_*\eta/L$.
3. For creation in slot $j$, first expand $Q=I-\sum_i\Pi_i$ on the right. Each subtraction pairs $\Pi_j y$ with a tensor of norm at most $2\pi a\eta B_n^*$ by (9). For the identity term the other slots must have momentum in $I_r$. Restricting them on the left, the two-group bound and (5) give
$$
\|\Pi_j P_{\mathrm{rest}}(I_r)y\|
\le b_*^2\sqrt\eta\,B_m^*/L .
$$
Indeed before $\Pi_j$, each allowed sum $h$ for the rest fixes slot $j$ at $r-h$. When the rest is empty the right input vanishes. Pairing with (9) and summing the insertion slots with factor $1/\sqrt d$ costs in all at most $4\pi a^4 b_*^2\eta/L$ for creation.

Together these give at most $10\pi a^4 b_*^2\eta/L$ per positive degree. There are at most $N$ such degrees on the right. Counting terms and restoring $L$ gives $20\pi A_m A_n\eta$ for $G$. The scalar subtraction costs at most $2\pi A_m A_n\eta$, proving (8).

For $R_r(s)=R_r[e^{-iJks/2}]$ we may sum (8) with the Taylor coefficients. In (3) differentiate $X_r(s+\tau-u)^{[u/q_r]}$ with respect to $u$ to obtain

$$
X_r(s)^{[\tau/q_r]}-X_r(s+\tau)
=-i(J/2)\int_0^\tau R_r(s+\tau-u)^{[u/q_r]}\,du .
\tag{11}
$$

Stationarity proves (1) with $C_{J,T}=9\pi J\mathcal A(JT/2)$. For the correlation, take $s=0$, pair with $S_r$ and move the evolution onto the left. By (1), $S_r^{[-u/q_r]}$ differs from $X_r(-u)$ in normalized norm by $O_{J,T}(\sqrt\eta)$. Its error is paired with a second $O_{J,T}(\sqrt\eta)$ factor. The main pairing is $O_{J,T}(\eta)$ by the last line of (8). Hence

$$
C_r(\tau)=L^{-1}\langle S_r,X_r(\tau)\rangle_\rho+O_{J,T}(\eta).
\tag{12}
$$

As a scale check at $p=1/2$, the generator remainder itself satisfies

$$
\frac{\|R_r[1]\|_\rho^2}{L}
=\frac{q^2}{16}\left[(r-1)^2+L\frac{(r-1)(r-2)}{3r}\right].
\tag{13}
$$

Indeed $S_i^z\widetilde P_{ij}=(S_i^z+S_j^z)/2-i(\mathbf S_i\times\mathbf S_j)^z$ also holds at $i=j$. The separated linear terms in the $F$ sum vanish. The diagonal of the cross term supplies $q(r-1)S_r/2$. Combining the two orders for distinct sites gives

$$
R_r[1]=-\frac{q(r-1)}2 S_r-i\sum_{i\ne j}m_{ij} S_i^xS_j^y,\quad
m_{ij}=q\sum_{b=1}^{r-1}(1-2b/r)z_i^{-(r-b)}z_j^{-b}.
$$

Here $m_{ii}=0$ and $m_{ji}=-m_{ij}$. Pauli orthogonality and $\sum_b(1-2b/r)^2=(r-1)(r-2)/(3r)$ give (13).

**Sharpness in time at zero polarization.** We justify the uniform estimate

$$
\|[H,R_r[1]]\|_\rho\le C_J q_r\sqrt{L\eta}\qquad(p=1/2).
$$

Write $K_{ij}$ for the coupling in $H$. For a scalar vector $f$ supported in Fourier indices $|\ell|\le r$,

$$
\sum_{i<j} K_{ij}^2 |f_i-f_j|^2\le C_J q_r^2\sum_i|f_i|^2 .
$$

Indeed at circular distance $h$, $K_{ij}=O_J(h^{-2})$ and the translation difference has multiplier bounded by $q_r h$. This controls the one-spin term of $R_r[1]$ since each bond commutes with $S_i^z+S_j^z$ and distinct resulting two-site supports are orthogonal. For the bilinear term, a bond $i,j$ acting on one endpoint with the other at $l\ne i,j$ produces three-site strings with coefficients bounded by constants times
$K_{ij}|m_{il}-m_{jl}|$ or $K_{ij}|m_{li}-m_{lj}|$. This follows from the same bond conservation for $x,y$ spins. Only a bounded number of terms contribute on each unordered triple. Squaring and using the scalar estimate along rows and columns gives at most $C_J q_r^2\sum_{i,j}|m_{ij}|^2=O_J(q_r^2 L\eta)$.

On a bond meeting both endpoints, the spin-$1/2$ commutator produces only single-site terms, by multiplying equal Pauli components at one site. Their coefficients at $i$ are bounded by a constant times $|\sum_{j\ne i} K_{ij}m_{ij}|$, since the commutator coefficients are site independent and $m$ is antisymmetric. This sum is $O_J(q(r-1)q_r)$. To see this, insert the formula for $m$, subtract the zero-frequency coupling sum using $\sum_b(1-2b/r)=0$, and pair opposite offsets. The remaining sum at each $b$ is bounded by a constant times $\sum_{h\ge1}h^{-2}\min(2,(q b h)^2)=O(qb)$. This proves the commutator estimate since $\eta\le\sqrt\eta$.

In (11) at $s=0$, replacing $R_r(\tau-u)$ by $R_r[1]$ costs $O_J(|\tau|\sqrt\eta)$ in normalized integrand norm for $|\tau|\le1$ by the Taylor estimate (8). Removing the time evolution of $R_r[1]$ costs at most the same by the commutator estimate. By (13), $\|R_r[1]\|_\rho/\sqrt L\ge(\pi/6)\sqrt\eta$ for $r\ge3$. The reverse triangle inequality therefore gives

$$
\frac{\|S_r^{[\tau/q_r]}-X_r(\tau)\|_\rho}{\sqrt L}
\ge \frac{\pi J}{24}|\tau|\sqrt\eta
\qquad (3\le r<L,\quad 0<|\tau|\le\tau_0(J))
$$

for some $\tau_0(J)>0$ independent of $L,r$. This concerns the operator error for this specific Lax observable.

## 5. Exact equal-time resolvent at every harmonic

For $\lambda$ off the spectrum put $g_j=(\lambda-d_j)^{-1}$, with indices modulo $L$. The identity needed to finish (2) is

$$
\boxed{\displaystyle
\frac1L\langle S_r,X_r[(\lambda-k)^{-1}]\rangle_\rho
=\frac{\chi}{2L}\sum_{j=0}^{L-1}g_j
\sum_{c\in\{p,1-p\}}^{*}
\prod_{h=1}^{r-1}(1+c q g_{j+h}) .}
\tag{14}
$$

The star means two summands even when $p=1/2$. On $|\lambda|=2\pi$, $|g_j|\le1/\pi$ and each product differs from one by at most $e^{2\eta}-1$. Cauchy's formula for the exponential therefore gives the midpoint sum in (2) up to $O_{J,T}(\eta)$, by (12).

**Path expansion.** Write $G=(\lambda-D)^{-1}$. For any principal set $B$ let $\Delta_B=\det(\lambda-D_B)$, $\Delta_\varnothing=1$. On $B$ a resolvent entry of $\mathcal L_B$ is a sum over simple paths from its row index to its column index. A path visiting the set $A$ has weight

$$
\frac{\Delta_{B\setminus A}}{\Delta_B}
\prod_{\text{ordered links }ij}D_{ij}P_{ij}.
\tag{15}
$$

Here is a determinant proof of the cancellation underlying Chen's walk identity. Work initially at large $|\lambda|$ and induct on $|B|$. In the Schur complement at $i$, insert the path expansion on $B\setminus\{i\}$. A return $i,v_1,\ldots,v_d,i$ with $d\ge2$ has the same permutation (a cycle of the internal sites) and determinant factor for every cyclic rotation of the internal list. Relative to the internal scalar cycle its scalar multiplier is

$$
q a_i\left(\frac1{a_{v_1}-a_i}+\frac1{a_i-a_{v_d}}\right),\qquad a_j=z_j^{-1},
$$

since $D_{ij}=q a_j/(a_j-a_i)$. Summing the rotations gives zero. Returns with one internal vertex have identity permutation. Exactly the same cancellation holds in the scalar Schur complement, so the diagonal resolvent entry is $\Delta_{B\setminus\{i\}}/\Delta_B$ times the identity. For off-diagonal entries the block inverse starts with this diagonal entry, then one link out of $i$, then the smaller resolvent. The determinant ratios telescope, proving (15) from the singleton case. Rational continuation suffices. The scalar diagonal identity also puts the spectrum inside the scalar one, since a Hermitian spectral projection with vanishing diagonal blocks is zero.

**Spin trace and site sum.** In (15) on the full set the determinant ratio is $\det G_{A,A}$ by complementary minors. If $|A|=d$, the permutation is a single cycle on $A$, including a singleton for $d=1$. A diagonal product-state trace requires constant spin along this cycle. For the extra factor $S_x^z S_i^z$ with $i$ the path start, the trace for $x\in A$ minus that for $x\notin A$ is

$$
c_d=\frac{p^d+(1-p)^d-(2p-1)(p^d-(1-p)^d)}4
=\frac\chi2\big(p^{d-1}+(1-p)^{d-1}\big).
$$

The outside value may also be subtracted as a constant for $A$ the entire set, since $\sum_x a_x^{-r}=0$. Thus summing over $x$ gives $c_d\sum_{x\in A}a_x^{-r}$.

Sum the scalar path products including the starting factor $a_i^r$ over all orders on the fixed set $A$. The result is

$$
(-q)^{d-1}\sum_{\substack{t_j\ge1,\ j\in A\\\sum t_j=r}}
\prod_{j\in A}a_j^{t_j}.
\tag{16}
$$

Indeed for fixed start $i$ the sum of reciprocal successive differences $\prod(a_{\rm next}-a_{\rm current})^{-1}$ is $\prod_{j\ne i}(a_j-a_i)^{-1}$, by induction on the next vertex and partial fractions in $a_i$. Multiply by $q^{d-1}a_i^{r-1}\prod_{j\in A}a_j$ and sum over starts. The ordinary partial fractions of $\prod_{j\in A}(1-a_j t)^{-1}$ give (16), with zero for $d>r$.

**Determinant sum.** Order the sites with the distinguished $x$ first, divide by $(d-1)!$, and allow repetitions since the determinant kills them. For each composition in (16) the exponents become $t_1-r,t_2,\ldots,t_d$. Expand $\det G_{A,A}$ in permutations. A cycle not containing the first index sums to zero by translation invariance since its exponent sum is between $1$ and $r-1<L$. The remaining $d$-cycles have sign $(-1)^{d-1}$, canceling the sign of (16). All $(d-1)!$ orders give the same sum after permuting the composition variables.

For the cycle in natural order the site sum is

$$
\operatorname{tr}\big(Z^{r-t_1}G Z^{-t_2}G\cdots Z^{-t_d}G\big).
$$

In the scalar Fourier basis $z_x^j$, $G$ has multiplier $g_j$ and $Z$ raises the index by one. Reindexing the starting momentum, the trace sums the product at indices $j,j+t_2,\ldots,j+t_2+\cdots+t_d$. The compositions correspond bijectively to $(d-1)$-subsets of $\{1,\ldots,r-1\}$ by these positive partial sums. Summing $c_d q^{d-1}$ times the products proves (14).

At $r=2$ the correction to $\chi L^{-1}\sum_j g_j$ is $\chi q(2L)^{-1}\sum_j g_jg_{j+1}$. Partial fractions around the cyclic grid give $\chi(g_0-g_1)/(2(L-1))$. In the decreasing $k_m$ order, at $p=1/2$ the weights are exactly

$$
\frac1{4L}+\frac{\delta_{m,0}-\delta_{m,L-1}}{8(L-1)} .
$$

This resolves the numerical weight identity in Chen's §6. The weights are equal-time overlaps. At $r>1$ their exponential transform alone is not asserted to equal the finite-time correlation.

## 6. Meaning and checks

By (1), $X_r(s)$ is close to $S_r^{[s/q_r]}$ in normalized norm. Combining stationarity and (2) therefore gives, for compact Fourier superpositions $\phi,\psi$ as in the theorem and $r=o(L)$,

$$
L^{-1}\langle X_r[\phi],X_r[\psi]\rangle_\rho
\longrightarrow \chi\int_{-\pi}^{\pi}\overline{\phi(k)}\psi(k)\frac{dk}{2\pi}.
$$

Thus the limiting spin fluctuations have a nonzero velocity distribution. The raw Lax spectrum remains state independent. A species-resolved Bethe–Lax construction would need additional information.

Run `python -B -I -X utf8 check.py` in this directory. The finite checks compare the commutator, the generator norm and the resolvent moments with calculations in the spin basis. They do not test an asymptotic exponent by fitting finite data.
