# Pair addition, pair removal and the balanced energy density

## Statements and inputs

Use the [single-cell notation](CELL.md). The square torus has even side
$M$ in plaquettes, $V=M^2$ plaquettes and $4V$ physical sites. Let
$E_{M,s}(p)$ be the least energy with **each** spin count equal to $p$.
Write $p_0=N_0=3V/2$, $E_*=E_{M,s}(p_0)$, $\mathcal N$ for the total
number operator and

$$
 H=Ve_0+\mu_0\mathcal N+\sum_i K_i+s\sum_e h_e .
$$

Here $h_e$ is the hopping across a plaquette edge, of uniformly bounded
norm. It is odd under conjugation by the fermion parity at either
endpoint. The edge degree is bounded. All operators on separate cells
used as local spin matrices below are even in the fermions.

Fix $0<a<2$. We use the following two inputs from the [main proof](README.md)
for sufficiently small $s>0$ and all sufficiently large even $M$ at
that $s$. Let $\Omega$ be a unit ground vector at $p_0$. Define

$$
 S_i^+=|g_4\rangle_i\langle g_2|,\qquad
 S_i^-=(S_i^+)^\dagger,\qquad
 P_i=|g_2\rangle_i\langle g_2|+|g_4\rangle_i\langle g_4|,\qquad Q_i=1-P_i.
$$

For $R$ an $\ell$ by $\ell$ square put $X_R^\sigma=\sum_{i\in R}S_i^\sigma$,
where $\sigma=+,-$ or equivalently $+1,-1$. With $m=\ell^2$, we use

$$
 \sum_i\langle Q_i\rangle_\Omega\le C s^2 V,\qquad
 \frac{1}{Vm^2}\sum_x\|X_{R+x}^+\Omega\|^2\ge b_0>0
 \quad(\ell_0\le\ell\le s^{-a}).
 \tag{1}
$$

Only one sign of the second input is needed. Increasing the fixed
threshold $\ell_0$ and decreasing the upper cutoff on $s$ are allowed.
All constants below may depend on the fixed input constants and on $a$.
They are independent of $s,M,\ell,j$. Take $M\ge 2\ell$.

There are $c_*,C>0$ and a single real slope $\nu=\nu_{M,s,\ell}$ with
$|\nu-\mu_0|\le Cs^2$ such that for both signs and every integer
$1\le j\le c_*V$,

$$
 E_{M,s}(p_0+\sigma j)-E_*-2\sigma j\nu
 \ \le\ C s^2\left(\frac{j}{m}+\frac{j^2}{V}\right).
 \tag{2}
$$

The construction gives density matrices in these exact sectors whose
mean energies satisfy (2) with an absolute value on the left.
Consequently the sum of the two sector minima minus $2E_*$ is at most
$2Cs^2(j/m+j^2/V)$. We do not assume convexity of the finite-volume
sector minima or infer a lower bound for either minimum from (2).

Let $e_s(\rho)$ be the thermodynamic ground energy **per plaquette**
with equal spin densities and total density $\rho$ electrons per
plaquette. For every supporting slope $\mu\in\partial e_s(3)$, we get
$|\mu-\mu_0|\le Cs^2$. Taking $\ell=\lfloor s^{-a}\rfloor$, (2) holds
with $\nu$ replaced by any such $\mu$, after increasing $C$ and the
size threshold at fixed $s$. For $|d|\le 2c_*$,

$$
 \begin{aligned}
 0&\le e_s(3+d)-e_s(3)-\mu d
       \le Cs^2 |d|(|d|+s^{2a}),\\
 0&\le e_s(3+d)+e_s(3-d)-2e_s(3)
       \le Cs^2 |d|(|d|+s^{2a}).
 \end{aligned}
 \tag{3}
$$

In particular the width of $\partial e_s(3)$ is $O(s^{2+2a})$.
These bounds allow a nonzero width at each fixed $s$.

## 1. A common region for both shifts

Tile a square of side $\ell\lfloor M/\ell\rfloor$ with
$k=\lfloor M/\ell\rfloor^2$ disjoint blocks of $m$ cells each.
Thus $V/4\le km\le V$.
Translate the whole packing on the torus and write $X_b^\sigma$ for
the block operators. Define positive contractions

$$
 D_\sigma=\frac1{mV}\sum_{b=1}^k X_b^{-\sigma}X_b^\sigma.
$$

By averaging the packing translation in (1) we can fix a packing
with $\langle D_+\rangle_\Omega\ge b_0/4$. The block operators commute
with every $Q_i$, with every cell parity and with $\sum_i K_i$.
Each $X_b^\sigma$ changes both spin counts by $\sigma$, so $D_\sigma$
commutes with both counts.

On a cell set $S_i^z=[S_i^+,S_i^-]/2$. This is a spin one-half
representation on $P_i$ and a sum of trivial representations on $Q_i$.
On each block use the usual simultaneous basis of total spin $J_b$ and
third component $z_b$. Equivalently one can diagonalize the two
commuting block operators $X_b^-X_b^+$ and $Z_b=\sum_{i\in b}S_i^z$.
The contributions to $mV D_\sigma$ have eigenvalues

$$
 J_b(J_b+1)-z_b^2-\sigma z_b,\qquad |z_b|\le J_b\le m/2 .
$$

Thus $D_+,D_-$ commute and $\|D_+-D_-\|\le1/m$. Acting by
$X_b^\tau$ either gives zero or changes $z_b$ by $\tau$ and keeps
$J_b$ unchanged. Hence it moves either $D_\sigma$ eigenvalue by at
most $(m+2)/(mV)\le3/V$. This spectral support statement also holds
for superpositions.

Choose $b_*>0$ with $4b_*\le b_0/4$, and take $1/m\le b_*/2$.
Choose a smooth compactly supported real function $f$, between zero
and one, vanishing on $[0,2b_*]$ and equal to one on $[3b_*,1]$.
Let

$$
 F=f(D_+),\qquad w=\|F\Omega\|^2,\qquad
 \rho_0=|F\Omega\rangle\langle F\Omega|/w .
$$

Since $D_+\le1$ and its mean is at least $4b_*$,
$w\ge\Pr_\Omega(D_+\ge3b_*)\ge b_*$. The support of $\rho_0$
satisfies $D_\pm\ge 3b_*/2$. Choose a real smooth function $g$ of
compact support equal to $t^{-1/2}$ on $[b_*,1]$ and obeying
$0\le t g(t)^2\le1$ on $[0,1]$. Define

$$
 Y_b^\sigma=\frac{X_b^\sigma g(D_\sigma)}{\sqrt{mV}},\qquad
 T_\sigma(O)=\sum_b(Y_b^\sigma)^\dagger OY_b^\sigma,\qquad
 \rho_{\sigma,n+1}=\sum_bY_b^\sigma\rho_{\sigma,n}(Y_b^\sigma)^\dagger ,
 \qquad \rho_{\sigma,0}=\rho_0 .
$$

We have $T_\sigma(1)=D_\sigma g(D_\sigma)^2$. Choose
$c_*\le\min(b_*/6,1/4)$. The spectral support estimate ensures
$D_\pm\ge b_*$ on every state through step $\lfloor c_*V\rfloor$.
In particular $T_\sigma(1)$ acts there as the identity. Each state
has trace one, with exact counts $p_0+\sigma n$ of each spin.
Every $Q_i$ and $\sum_i K_i$ have unchanged expectations after the
initial filter, since they commute with the Kraus operators. In particular

$$
 q_i:=\operatorname{Tr}(\rho_{\sigma,n} Q_i)
 =\operatorname{Tr}(\rho_0Q_i)\le w^{-1}\langle Q_i\rangle_\Omega,
 \qquad \sum_i\sqrt{q_i}\le CsV .
 \tag{4}
$$

Neither independence of the blocks nor pointwise bounds on the
$q_i$ are required.

## 2. Local commutators and the cost of the initial filter

If $L$ changes sign under conjugation by the parity at cell $i$,
then $P_i L P_i=0$. Writing $L=Q_iL+P_iLQ_i$ and using
Cauchy-Schwarz gives, for every density matrix $\rho$,

$$
 |\operatorname{Tr}(\rho L)|\le2\|L\|\sqrt{\operatorname{Tr}(\rho Q_i)}.
 \tag{5}
$$

Every subsequent bound for an individual hopping $O=h_e$ involves
operators still odd at either endpoint, since all multipliers and
commutator generators other than $O$ preserve every cell parity.
Summing (5) over the edges costs at most $CsV$ times a uniform
operator norm bound, by (1) or (4).

We will use, for smooth compactly supported functions $u,v$ and a
self-adjoint $D$,

$$
 \|[u(D),A]\|\le C_u\|[D,A]\|,\qquad
 \|[u(D),[v(D),A]]\|\le C_uC_v\|[D,[D,A]]\|.
 \tag{6}
$$

Indeed the Fourier integral for $u(D)$ and Duhamel's formula for
$[e^{itD},A]$ give the first inequality with the first absolute
moment of the Fourier coefficients. Apply it again, using
$[D,v(D)]=0$, for the second. All functions used here are fixed.

For $O=h_e$, only the at most two blocks touching $e$ contribute to
$[X_b^\sigma,O]$, and only the endpoint matrices contribute within
those sums. Hence first and second commutators with any $X_b^\sigma$
have norm at most $C$. Also,

$$
 \|X_b^\sigma\|\le m,\qquad
 \|[X_b^\sigma,X_c^\tau]\|\le m\,\mathbf 1_{b=c}.
$$

Together these give

$$
 \|[D_\sigma,O]\|\le C/V,\qquad
 \|[D_\sigma,[D_\sigma,O]]\|\le C/V^2 .
 \tag{7}
$$

For the second estimate, the first commutator is a sum over the
touching blocks of products of one $X$ and one endpoint commutator,
divided by $mV$. Commuting those products with one more $X$ gives
norm at most $Cm$ before division and vanishes for all other blocks.
The second $D_\sigma$ contributes one more factor at most $m$ and
one more divisor $mV$.

Since $H\Omega=E_*\Omega$ and $F$ preserves both counts,

$$
 0\le \operatorname{Tr}(\rho_0 H)-E_*
   =\frac{s}{2w}\sum_e\langle[F,[h_e,F]]\rangle_\Omega
   \le C s^2/V .
 \tag{8}
$$

Here (6) and (7) give $C/V^2$ per edge in norm, and (5) supplies
the extra small factor when taking expectations.

## 3. The first step and its cancellation between signs

For one sign abbreviate $X_b=X_b^\sigma$, $D=D_\sigma$, $G=g(D)$.
The exact identity

$$
 \begin{aligned}
 T_\sigma(O)-\tfrac12\{T_\sigma(1),O\}
 &= L_\sigma(O)+R_\sigma(O),\\
 \Lambda_\sigma(O)&=\frac1{2mV}\sum_b
    \big(X_b^\dagger[O,X_b]+[X_b^\dagger,O]X_b\big),\\
 L_\sigma(O)&=G\Lambda_\sigma(O)G,\qquad
 R_\sigma(O)=\tfrac12[DG,[O,G]]
 \end{aligned}
 \tag{9}
$$

follows by expanding both sides. For any input in the allowed support,
the expectation of the left side is the change in the expectation
of $O$ in one step. By (6) and (7) with $u(t)=t g(t)$,
$\|R_\sigma(h_e)\|\le C/V^2$. Locality gives
$\|\Lambda_\sigma(h_e)\|,\|L_\sigma(h_e)\|\le C/V$.

For opposite signs the first-order terms combine as

$$
 \Lambda_+(O)+\Lambda_-(O)=
 \frac1{2mV}\sum_b\left(
 [X_b^-,[O,X_b^+]]+[X_b^+,[O,X_b^-]]\right).
$$

This has norm bounded by $C/(mV)$ for $O=h_e$ by the endpoint
commutator estimate. As $D_+$ and $D_-$ commute,
$\|g(D_+)-g(D_-)\|\le\|g'\|_\infty/m$. Replacing both multipliers
of $L_-$ by $g(D_+)$ therefore costs at most $C/(mV)$. Thus

$$
 \|L_+(h_e)+L_-(h_e)\|\le C/(mV).
 \tag{10}
$$

## 4. Variation of the drift under repeated shifts

Fix $O=h_e$ and $L=L_\sigma(O)$. We claim

$$
 \sum_{b,\tau=\pm}\|[X_b^\tau,L]\|\le C/V .
 \tag{11}
$$

For $\Lambda_\sigma(O)$ this follows term by term in (9). Only
the at most two touching blocks contribute. Differentiating a bare
$X$ by a commutator costs at most $m$, and differentiating an
endpoint commutator costs at most $C$. For $G$ we have
$\|[X_b^\tau,D]\|\le 2m/V$ because only block $b$ can contribute.
Consequently (6) yields
$\sum_{b,\tau}\|[X_b^\tau,G]\|\le Ckm/V\le C$. Combining with
$\|\Lambda_\sigma(O)\|\le C/V$ proves (11).

Expanding the commutator with $D$ now gives
$\|[L,D]\|\le C/V^2$ by (11), and (6) gives the same bound for
$[L,G]$. In an allowed input state $\rho$ the next change of the
mean of $L$ is

$$
 \begin{aligned}
 \operatorname{Tr}\rho(T_\sigma(L)-L)
 &=\operatorname{Tr}\rho\sum_b (Y_b^\sigma)^\dagger[L,Y_b^\sigma]\\
 &=\operatorname{Tr}\rho\left(
 G\frac{\sum_b X_b^\dagger[L,X_b]}{mV}G+GD[L,G]\right).
 \end{aligned}
 \tag{12}
$$

The operator on the last line has norm at most $C/V^2$ by (11)
and is odd at the endpoints of $e$. Thus (12) retains the same
parity gain (5) as (9). The bound is uniform in the step number.

## 5. Energy accounting

Set $v_\sigma=s\sum_e\operatorname{Tr}(\rho_0 L_\sigma(h_e))$.
These numbers are real. By (4), (5), (9) and (10),

$$
 |v_\sigma|\le Cs^2,\qquad |v_++v_-|\le Cs^2/m .
$$

In step $n$ the change of the hopping energy differs from $v_\sigma$
by at most $Cs^2(n+1)/V$. In fact the remainder in (9) contributes
at most $Cs^2/V$ after summing (5) and multiplying by $s$, and each
of the $n$ changes in (12) contributes at most the same amount.
The on-cell term changes by exactly $2\sigma\mu_0$ per step.
Using (8) and summing from $n=0$ to $j-1$ gives

$$
 \left|\operatorname{Tr}(\rho_{\sigma,j}H)
     - E_* -2\sigma j\mu_0-jv_\sigma\right|
 \le Cs^2(1+j^2)/V .
$$

Take $\nu=\mu_0+(v_+-v_-)/4$. The remaining linear term is
$j(v_++v_-)/2$. This proves the claimed mean-energy estimate for
$j\ge1$, and the variational principle proves (2).

## 6. The thermodynamic limit and the slope

For completeness define

$$
 e_s(\rho)=\lim_{M\to\infty,\ M\ {\rm even}}
 \frac{E_{M,s}(\lfloor \rho V/2\rfloor)}{V},
 \qquad 0<\rho<8 .
$$

Here is a proof of existence and convexity. On every compact
subinterval of this density range, changing a spin count by one
costs at most a volume-independent constant in either direction,
provided both spin densities stay in the corresponding interior
range. Indeed for a ground vector $\psi$ in the initial sector use
the family $\phi_x=c^\dagger_{x\sigma}\psi$ for addition. If $E$ is
the initial energy, then $\sum_x\|\phi_x\|^2=4V-p_\sigma$ and
$$
 \left|\sum_x\langle\phi_x,(H-E)\phi_x\rangle\right|
 =\left|\sum_x\langle c_{x\sigma}[H,c^\dagger_{x\sigma}]\rangle_\psi\right|
 \le CV
$$
by locality. The removal argument
uses $c_{x\sigma}\psi$ and denominator $p_\sigma$. Applying both
directions to adjacent sectors proves the bound. Thus rounding the
spin counts by $o(V)$ does not affect the limit.

Tile a much larger even torus of side $M'$ by
$\lfloor M'/M\rfloor^2$ disjoint squares of side $M$, leaving at
most $2MM'$ cells empty. On the squares use a product of fixed-count
ground vectors from the $M$-torus, and the vacuum on the leftover
cells. This is a valid fermionic state by ordering the modes square
by square. Removing the small periodic seams and restoring the
large-torus edges costs at most $C((M')^2/M+MM')$ by counting the
affected local terms. The spin counts differ from the desired counts
by $O((M')^2/M^2+MM')$ from floors and empty cells. The previous
estimate corrects these counts at the same order for $M$ large
and $M'/M$ sufficiently large. Hence the limsup of the energy per
cell for $M'\to\infty$ is at most the energy per cell on $M$ plus
$C/M$. Taking $M$ along the liminf proves existence. Using two
different interior densities in any prescribed limiting proportions
of the squares proves convexity by the same estimates.

For fixed $s,\ell$ take an arbitrary subsequential limit $\nu_\infty$
of the bounded slopes in (2). For any $0<|d|\le 2c_*$ use
$j=\lfloor |d|V/2\rfloor$ and $\sigma=\operatorname{sign}(d)$.
After division by $V$ the limit gives

$$
 e_s(3+d)-e_s(3)\le \nu_\infty d+
 C s^2 |d|(|d|+1/m).
$$

The left side is at least $\mu d$ for every
$\mu\in\partial e_s(3)$. Letting $d$ approach zero from both
sides yields $|\mu-\nu_\infty|\le Cs^2/m$ for every such $\mu$.
This proves $|\mu-\mu_0|\le Cs^2$, and bounds the interval width.
All subsequential limits satisfy the same bound. By compactness,
at fixed $s,\ell$ all sufficiently large even $M$ satisfy
$|\mu-\nu_{M,s,\ell}|\le 2Cs^2/m$ simultaneously for every
supporting slope. This gives the stated replacement in (2).
Finally $\ell=\lfloor s^{-a}\rfloor$ gives $1/m\le4s^{2a}$ for
small $s$. Substitution and addition of the two signs prove (3).
