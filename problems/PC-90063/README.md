# Sparse moving feedback cannot preserve a temperature interval

**[PC-90063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090063), partial result.** Use the question's Hamiltonian, limits, generator and feedback norm. Let $\partial A=[H,A]$. Assume the Pauli expansion of $F_\gamma$ has degree at most a fixed $k$ (number of nonidentity letters) and absolute coefficient sum at most a fixed $M$. There is **no bound on the separations or number of words** beyond the question's assumptions.

Suppose local preservation holds on the stated interval through $T_\gamma$. Along any subsequence with $\gamma T_\gamma\ge c_0>0$, there must be constants $c,\eta>0$ independent of $r$ such that for **each** integer $r\ge2$
$$
 \liminf_{\gamma\to0}\|[F_\gamma,\partial Y_r]\|\ge c\eta^r .             \tag{1}
$$
Here and below this liminf is along that subsequence. The same holds at $-r$. More precisely one can use $8|\omega_*(Y_0Y_r)|$ for the right side, for a cold limit specified below.

Thus **every family supported on at most $k$ arbitrarily moving sites** requires $\gamma T_\gamma\to0$. Indeed it meets the coefficient hypothesis with $M=4^k$. Choose $k+1$ distinct positive $r$ with disjoint triples $[r-1,r+1]$. Eventually every triple must be hit by the support by (1), an impossibility. More generally even a single fixed triple missed infinitely often rules out preservation on that subsequence. The result includes nonunital feedback using a distant, unaveraged site, e.g. $Y_0 X_{R(\gamma)}$ with $R\to\infty$. Sparse unions of moving blocks of bounded total size are allowed, with arbitrary Hermitian contractions on them. The general question for dense controllers remains open.

[Asagiri, #1084](https://github.com/OpenRSI-Foundation/physics-commons/issues/1084) uses entropy production for unital feedback. [Zhang and Cui, #1452](https://github.com/OpenRSI-Foundation/physics-commons/issues/1452) handle controllers built from growing averages. I use their thermal transfer representation and their cold correlation theorem below. The main additional step here turns local memory into **initial energy balance for sparse moving probes**, even when replacing a distant site by a spatial mean is unjustified. This also complements the coefficient-dependent energy test [#1534](https://github.com/OpenRSI-Foundation/physics-commons/issues/1534).

## 1. A pressure bound insensitive to the diameter

Fix a nonidentity Hermitian Pauli word $P$ of degree at most $m$, put $V=\sum_j\tau_j P$ on a sufficiently large periodic ring, and let
$$
 f_N(u)=N^{-1}\log\operatorname{Tr}\exp(-\beta H_N+uV).
$$
There are $b,u_0,C>0$ depending only on $m$ such that, for $0<\beta<b$, $|u|\le u_0$,
$$
 |f_N(u)-f_N(0)-u f_N'(0)|\le C u^2.                         \tag{2}
$$
In particular the constants do not depend on where the letters sit. Here is an elementary proof using the cyclicity argument of [#1452, §5](https://github.com/DelicateNorman/pc-90063/blob/89c24565dfd9c32704b45989559ca2654c504c12/proof.md) also for the perturbed state.

Write $K=-\beta H_N+uV$, $h=\max(2,m)$ and $J=9\beta/2+m|u|$. The absolute Pauli weight of terms in $K$ meeting a given site is at most $J$. Starting from a single Pauli $A$, after $j$ nested commutators each resulting word meets at most $1+j(h-1)\le h(j+1)$ sites. Hence in the expansion of $e^{\operatorname{ad}K} A$ the order-$l$ term has absolute sum at most $q^l$, $q=2hJ$. Compared with the expansion at $u=0$, the difference is at most $l q^{l-1}2hm|u|$ by marking one changed commutator. Choose $b,u_0$ so $q\le1/3$.

Denote by $\nu_u$ the normalized trace with weight $e^K$ and by $D$ the maximum absolute difference between $\nu_u,\nu_0$ on Pauli words. For each nonidentity word $S$, choose a one-site $A$ anticommuting with it, and $B=AS$. Then
$$
 2\nu_u(S)=\nu_u([A,B])=\nu_u(B(e^{\operatorname{ad}K}A-A)).
$$
Subtracting at zero gives $2D\le Dq/(1-q)+2hm|u|/(1-q)^2$. Integrate $f_N'(u)=\nu_u(P)$ to obtain (2). This works for every finite ring carrying the sites distinctly.

For any translation invariant density matrix $\rho$, let $d=N^{-1}D_{\rm rel}(\rho\Vert\nu_0)$ be its quantum relative entropy density. The Gibbs variational inequality (nonnegativity of relative entropy to $\nu_u$) implies
$$
 |\rho(P)-\nu_0(P)|\le d/u+C u,\qquad 0<u\le u_0.              \tag{3}
$$
The same estimate times the coefficient sum holds for a linear combination of such probes. Here $\rho(P)$ denotes the expectation. The pressure argument needs no independence in the evolved state.

## 2. A short part of the heating window

At finite $N$ write $\rho_t$ for the evolution from $\nu_0$. The entropy obeys
$$
 S(\rho_t)-S(\nu_0)\ge-4N\gamma t .
$$
Indeed at an instant in the eigenbasis of $\rho_t$, each jump contributes to $\dot S/\gamma$ the sum of $|L_{ab}|^2 p_b\log(p_b/p_a)$. Use $p_b\log(p_b/p_a)\ge p_b-p_a$ and $\|L\|\le2$. The Hamiltonian contributes zero. Finite-time positivity is strict from the invertible no-jump term acting on the full-rank input. Thus
$$
 d_t\le\beta\,|\rho_t(h_0)-\nu_0(h_0)|+4\gamma t .
$$
In contrast to a monotonicity argument this allows entropy loss of order one per site on the heating scale.

Set $C_F=\{Z_0,F\}/2$, $L=Z_0-iF$, and
$$
 \mathcal J(F)= i[C_F,H]+\operatorname{Re}(L^*\partial L),
 \qquad \operatorname{Re} A=(A+A^*)/2 .
$$
The adjoint generator applied to total energy and divided by $N$ gives the exact identity
$$
 \rho_t(h_0)-\nu_0(h_0)=\gamma\int_0^t\rho_v(\mathcal J(F_\gamma))\,dv .
$$
Its Pauli words have degree at most $2(k+1)+2$, with absolute coefficient sum bounded in terms of $k,M$. To see this, multiplication costs the product of sums, and commutation with $H$ costs at most nine times the input degree times the sum. Fix $\beta$ in the positive part of the preservation interval and small enough for (2) at this degree.

For $0<s<\min(c_0,u_0^2)$ use (3) with $u=\sqrt s$ on $0\le t\le s/\gamma$. Take $N\to\infty$ **first** at fixed $\gamma,s$. Each probe in the drift is then a fixed finite observable. The periodic Gibbs and evolved limits for these times are as in §5 of the cited proof of #1452, where we also choose $b$ below their high-temperature threshold. The finite-ring bounds pass pointwise and the bounded integrands permit integration. If $e_\gamma$ is the supremum of the absolute thermodynamic energy change on the preservation window, this gives
$$
 |j_\gamma(\beta)|\le e_\gamma/s+C'\left(\sqrt{s}+
                       \beta e_\gamma/\sqrt{s}\right),\qquad
 j_\gamma(\beta)=\omega_\beta(\mathcal J(F_\gamma)).
$$
Indeed divide the integrated identity by $s$ and compare the integrand to its initial value. At fixed $s$ take $\gamma\to0$, so $e_\gamma\to0$. Then send $s\downarrow0$. This proves $j_\gamma(\beta)\to0$ on an open positive interval. The order of limits avoids any assumption of uniform continuity on moving supports.

## 3. Continuing the scalar drifts

For all real $\beta>0$ now use the periodic thermal limit, regardless of the original preservation interval. The functions $j_\gamma$ extend locally holomorphically with bounds uniform in $\gamma$. Here it matters that a bound exponential in the **diameter** would be insufficient.

In the trajectory transfer representation [#1452, §4](https://github.com/DelicateNorman/pc-90063/blob/89c24565dfd9c32704b45989559ca2654c504c12/proof.md), $T$ on even-flip paths is Hilbert–Schmidt, with simple leading eigenvalue $\lambda>0$, rank-one projection $\Pi$, and a spectral gap in modulus at each real positive $\beta$. All three are locally holomorphic. In a sufficiently small complex neighborhood, $T/\lambda=\Pi+Q$, $\Pi Q=Q\Pi=0$, with $\|Q\|<1$ by continuity from the positive self-adjoint real kernel. Hence its ordinary powers are uniformly bounded there. For a Pauli word with at most $m$ occupied sites, collect consecutive occupied sites into runs of lengths $l_1,\ldots,l_b$. Each run uses the normalized insertion kernel $B_A/\lambda^{l_i+1}$ of that proof, between its two adjacent unoccupied sites. It has bounded norm depending on $m$ and the neighborhood. The remaining gaps contribute powers of $T/\lambda$, with power zero allowed if two runs share an unoccupied endpoint. The exterior gap becomes $\Pi$ in the infinite ring limit. These factors follow by the same trace insertion on each run since the word is a tensor product. The rank-one trace thus has a uniform bound independent of all gaps. The identity word needs no insertion.

Applying this with the uniform coefficient sum of the drift proves the assertion. No complex conjugation of the temperature is used in continuing a fixed Pauli expansion. On overlapping disks centered along the real axis the extensions agree by uniqueness. Normal-family compactness and the identity theorem now imply $j_\gamma(\beta)\to0$ for **every** positive $\beta$ on the chosen subsequence. Indeed any further subsequence has a locally convergent extraction on the connected union of disks, and its limit must vanish.

## 4. A cold constraint before taking the moving limit

Fix $r\ge2$. For finite-ring Gibbs expectation the form
$$
 \mathcal B(A,B)=\omega_\beta(A^*\partial B)
$$
is Hermitian by stationarity. Its positive and negative energy-difference parts are positive forms after taking the absolute value of the differences. The negative part on the diagonal is at most $\|A\|^2/(e\beta)$ by $x e^{-\beta x}\le1/(e\beta)$ applied with the lower energy's Gibbs weight. Equivalently for any finite family one can keep the positive forms via subsequential limits on that family. For $L$ as above the diagonal of the full form is $j_\gamma(\beta)$ by stationarity. Therefore, by Cauchy–Schwarz on the two parts and passage to the thermodynamic limit,
$$
 |\omega_\beta(Y_r\partial L)|\le
 \sqrt{(9+1/(e\beta))(j_\gamma(\beta)+4/(e\beta))}
       +2/(e\beta).
$$
The same bound holds for $\mathcal B(L,Y_r)$. Taking the latter minus the former and using stationarity gives
$\omega_\beta(2Z_0\partial Y_r+i[F,\partial Y_r])$, since $Z_0$ commutes with $\partial Y_r$. Also $\partial Z_0=4iY_0$. Consequently
$$
 8|\omega_\beta(Y_0Y_r)|\le\|[F_\gamma,\partial Y_r]\|
                +2|\mathcal B(Y_r,L)|.
$$
Use the preceding bound and first take the liminf in $\gamma$ at fixed $\beta$. Next along any cold subsequence with local limit $\omega_*$ the last term disappears. The strictly positive exponential lower bound on $-\omega_*(Y_0Y_r)$ is [Zhang and Cui, §§6–7, equations (11)–(14)](https://github.com/DelicateNorman/pc-90063/blob/89c24565dfd9c32704b45989559ca2654c504c12/proof.md). Its hypotheses are exactly this periodic Hamiltonian and cold local limit. This proves (1) without taking an operator limit of $F_\gamma$.

## Checks

[The original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/1004) fixes the feedback convention. See [Chia and Wiseman](https://arxiv.org/abs/1102.3098) for feedback context and [Araki](https://doi.org/10.1007/BF01645134) for one-dimensional thermal states. The pressure and moving-support arguments above use the explicit formulas given here and the indicated earlier Commons results. Run `python -I -B check.py` with NumPy and SciPy. The six-site calculation checks the drift signs and examples of the final inequality. It is not an extrapolation in size or a test of the preservation limit.
