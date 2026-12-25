# Uniform decay when one spin species is dilute or nearly full

For the square-lattice Hubbard Hamiltonian with hopping one and repulsion eight, fix both spin counts on an even periodic square of volume $V=L^2$. Use the nearest-neighbor singlet d-wave pair operator and closest-image distance $r$ of [PC-4354 H6, first submission, page 1](https://github.com/fykuang02/PC-4354-H6/blob/v1/submission/H6.tex).

**Theorem.** For every $T\ge49/200=0.245$,

$$
|\langle\Delta_x^\dagger\Delta_y\rangle|\le C(1+r)^{-3/8}
$$

with $C$ independent of volume, particle counts and temperature in either of the following ranges.

- At density $7/8$ it suffices that $\min(N_\uparrow,N_\downarrow)/V\le10^{-14}$.
- At arbitrary density it suffices that $\min(N_\uparrow,N_\downarrow,V-N_\uparrow,V-N_\downarrow)/V\le10^{-18}$.

These are small but positive intervals of densities, including sequences with an extensive number of minority particles. Section 3 gives a criterion for every positive temperature. The proof uses a charge rotation of just one spin species, and a projected transfer to a fixed wavepacket in a canonical energy–entropy inequality. It does not use the eight-site relaxation or the new dressed-rotation certificates of #6249.

## 1. Occupation under nonuniform hopping

Let $\sigma$ denote the chosen dilute spin and $\tau$ the other spin. Write $a_i=c_{i\sigma}$, $b_i=c_{i\tau}$, $n_i=a_i^\dagger a_i$, $m_i=b_i^\dagger b_i$. Fixed particle counts are $n=\sum n_i$, $m=\sum m_i$, with $\rho=n/V,\ y=m/V,\ x_0=1-y$. We first consider the Hamiltonian

$$
H'=H_a+H_b+8\sum_i n_i m_i,\qquad
H_a=\sum_{ij}h_{ij}a_i^\dagger a_j .
$$

The real symmetric hopping matrix $h$ vanishes except on nearest neighbors, where $-C_0\le h_{ij}\le -1$ with $C_0=1001/1000$. $H_b$ has ordinary hopping $-1$. Denote the fixed-count Gibbs state by brackets in this section. Assume $L\ge8$, and $n>0$ since otherwise all $n_i$ vanish.

For a parameter $w\in[0,1]$ put

$$
u=1-w,\qquad P_j=1-u m_j,\qquad
d=x_0+w^2y,\qquad b_0=w^2+2uw x_0=d-u^2x_0 .
$$

Use $R=37$ and $c=34/37$. Provided $R\rho<d$, the following bound on **every site** will be useful.

$$
\max_i\langle n_i\rangle
\le p_*=\frac{R\rho}{d-R\rho}\exp(\Gamma/T),
\qquad
\Gamma=\max\!\left\{4C_0,\frac{4(C_0-c)d+8(u^2 x_0+w^2y)+8R\rho}{d-R\rho}\right\}. \tag{1}
$$

### Wavepackets and transfers

Let $v=(1,2,3,3,3,2,1)$ and extend $f=v\otimes v/37$ by zero on the torus. Let $f_j$ be its translates. These have squared norm one. The real nonnegative matrix $M=\sum_j f_j f_j^t$ has diagonal one, entries $c$ on all nearest-neighbor edges, and row and column sums $15^4/37^2<R$. Define

$$
C_j^\dagger=\sum_z f_j(z) a_z^\dagger P_z,\qquad
F=\sum_j C_j C_j^\dagger .
$$

In the sector with $n-1$ particles of spin $\sigma$ and $m$ of spin $\tau$,

$$
F=Vd-\sum_{z,t}a_z^\dagger P_z M_{zt}P_t a_t,\qquad
V(d-R\rho)\,I\le F\le Vd\,I .
$$

Indeed $\sum_zP_z^2=Vd$, and $0\le PMP\le R\,I$ as matrices on the site index with commuting operator entries. More generally, for an operator-valued matrix $B$ on that index with even spin-$\tau$ entries,

$$
\Big\|\sum_{z,t}a_z^\dagger B_{zt}a_t\Big\|\le k\|B\|
$$

on the $k$-particle spin-$\sigma$ sector, by factoring through $\psi\mapsto(a_t\psi)_t$ of norm $\sqrt{k}$. We will also use the elementary matrix norm bound by the geometric mean of the maximal row and column sums of entry norms.

Choose a site $i$ maximizing $p_i=\langle a_i^\dagger F a_i\rangle$, and put $A_j=C_j^\dagger a_i$. The two summed transition masses satisfy

$$
p=\sum_j\langle A_j^\dagger A_j\rangle=p_i,\qquad
q=\sum_j\langle A_j A_j^\dagger\rangle\le\sum_j\langle C_j^\dagger C_j\rangle\le Rn .
$$

In the second estimate use $a_i a_i^\dagger\le I$ and the matrix bound for $PMP$. The canonical Gibbs identity and the scalar log-sum inequality give

$$
T p\log(p/q)\le\sum_j\langle A_j^\dagger[H',A_j]\rangle. \tag{2}
$$

To see this, use a sector energy basis. Each transition amplitude squared is weighted by an initial Boltzmann probability for $p$ and the final one for $q$. The logarithm of the ratio of these probabilities is the energy difference divided by $T$. The $A_j$ preserve both counts. This scalar form also appears in [Wang's proof, Lemma 1 and Section 5](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/proof.md).

### Cost at the source

The part of the commutator in (2) hitting $a_i$ contributes

$$
-\sum_k h_{ik}\langle a_i^\dagger F a_k\rangle-8\langle a_i^\dagger F m_i a_i\rangle .
$$

Its real part is at most $4C_0p$ by Cauchy–Schwarz, maximality of $p_i$ and commutation of $F$ with $m_i$.

### Cost at the target

Write $J=\sum_j C_j[H',C_j^\dagger]$. It acts on the sector with $n-1,m$. Its real part in quadratic forms is bounded above as follows.

- For the spin-$\sigma$ hopping, moving the annihilator past the creator gives a contraction $\sum_{z,t}h_{zt}M_{zt}P_zP_t$. It is at most $-4cV b_0$, since $P_zP_t\ge w^2+uw((1-m_z)+(1-m_t))$ and the sum runs over both orientations of nearest-neighbor bonds. The remaining one-body matrix is $-hPMP$, with norm at most $4C_0R$, so its contribution is at most $4C_0R(n-1)$.
- For the interaction the contraction is $8\sum_z P_z^2 m_z=8w^2m$. The remaining matrix is $-8\,\mathrm{diag}(m_z)PMP$ with norm at most $8wR$, giving at most $8wR(n-1)$.
- For the spin-$\tau$ hopping the contraction is $\sum_z P_z[H_b,P_z]=-u^2 H_b$. Indeed $\sum_z[H_b,m_z]=0$ and $\sum_z m_z[H_b,m_z]=-H_b$ since the hopping is off-diagonal. The contraction is bounded above by $4u^2(V-m)$, using the hole count and zero one-body trace. The remaining term has matrix entries $-M_{zt}P_t[H_b,P_z]$. Their norms are bounded by $8uM_{zt}$ by the four incident bonds. Thus the contribution is at most $8uR(n-1)$.

As $w+u=1$, these bounds give

$$
\operatorname{Re}J\le V[-4c b_0+8w^2y+4u^2x_0+(4C_0+8)R\rho]I .
$$

Combining the source and target gives

$$
\begin{aligned}
\operatorname{Re}\sum_j\langle A_j^\dagger[H',A_j]\rangle
&\le 4C_0p+
V[-4c b_0+8w^2y+4u^2x_0+(4C_0+8)R\rho]\langle n_i\rangle.
\end{aligned}
$$

If the bracket is negative the right side is at most $4C_0p$. Otherwise divide by $p\ge V(d-R\rho)\langle n_i\rangle$ and substitute $b_0=d-u^2x_0$. In the numerator the coefficient of $u^2 x_0$ is $4(1+c)\le 8$. In either case the result is at most $\Gamma p$ with $\Gamma$ of (1). Then (2) gives $p\le q e^{\Gamma/T}$, and every site has $V(d-R\rho)\langle n_k\rangle\le p$. This proves (1).

## 2. Rotating one spin

For $r$ large set $a_0=8$, $D=r/4$, and define

$$
l(z)=\max\{0,\log(D/\max(a_0,|z|))\},\quad
\phi_i=\tfrac14(l(i-y)-l(i-x)),\qquad
G=\exp\left(\sum_i\phi_i n_i\right).
$$

The two discs are disjoint, separated by $r/2$ and individually below the injectivity radius. The field is constant on the support of each pair. Each singlet term has exactly one creation or annihilation of spin $\sigma$, so $G\Delta_x^\dagger\Delta_y G^{-1}=(D/a_0)^{-1/2}\Delta_x^\dagger\Delta_y$. For a bond $\{i,j\}$ write $d_{ij}=\phi_i-\phi_j$. We have $|d_{ij}|\le1/32$ and $\cosh d_{ij}\le C_0$. The Hermitian part of $GHG^{-1}$ is exactly

$$
H_1=H-\sum_{\{i,j\}}(\cosh d_{ij}-1)(a_i^\dagger a_j+a_j^\dagger a_i).
$$

The trace-norm version of the complex rotation gives

$$
|\langle\Delta_x^\dagger\Delta_y\rangle|
\le2 (D/a_0)^{-1/2} Z(H_1)/Z(H).
$$

Indeed conjugate inside the sector trace and apply Schatten Hölder to the product formula with the skew part unitary, as in [the original H6 proof](https://github.com/fykuang02/PC-4354-H6/blob/v1/submission/H6.tex). Along $H_s=H+s(H_1-H)$, $0\le s\le1$, (1) holds with the same constants and the absolute hopping expectation on any bond is at most $2p_*$ by Cauchy–Schwarz. Thus

$$
\log\frac{Z(H_1)}{Z(H)}
\le 2\beta p_*\sum_{\{i,j\}}(\cosh d_{ij}-1)
\le \beta C_0p_*\sum_{\{i,j\}}d_{ij}^2 .
$$

The last sum equals $(\pi/4)\log(D/a_0)+O(1)$. Per center the two positive bond directions contribute $1/(16|z|^2)+O(|z|^{-3})$ in the annulus away from its boundary circles. The lattice sum of $|z|^{-2}$ is $2\pi\log(D/a_0)+O(1)$ by integration over unit squares, and the boundary layers have bounded total cost. These constants are uniform on the periodic square. We conclude a decay exponent of at least

$$
\eta=\frac12-\frac{\pi C_0p_*}{4T}. \tag{3}
$$

For distance below a fixed constant the pair norm bound suffices. Small spin-hole density can use the same proof by simultaneous particle-hole conjugation of the two species, $c_{i\sigma}\mapsto(-1)^{i_1+i_2}c_{i\sigma}^\dagger$ and similarly for $\tau$. This preserves real bipartite hopping even along the interpolation, and changes the interaction only by a constant on each fixed-count sector. In particular (1) applies to local vacancies, which also bound the hopping expectation by Cauchy–Schwarz.

## 3. Numerical constants and a general criterion

Take $s_0=R\rho/d$. Then

$$
\Gamma=\max\left\{4C_0,\frac{4(C_0-c)+g+8s_0}{1-s_0}\right\},\qquad
g=\frac{8(u^2 x_0+w^2y)}{d},\qquad
p_*=\frac{s_0}{1-s_0}e^{\Gamma/T}.
$$

Thus for any $T_0>0$ the sufficient condition $s_0<1$ and $p_*(T_0)<T_0/(\pi C_0)$ proves exponent above $1/4$ for all $T\ge T_0$. At a fixed positive $T_0$, $w=1$ already gives an explicit positive range of densities.

- If $n+m=7V/8$, let $\sigma$ be the minority species and $w=1/3$. Then $x_0\ge1/8$, $d=(1+8x_0)/9\ge 2/9$, and $g=8(1+3x_0)/(1+8x_0)\le11/2$. For $\rho\le10^{-14}$ and $T\ge49/200$, (3) exceeds $0.385339$.
- At arbitrary total density, after the particle-hole choice if needed, take $w=1$, $d=1$, $g\le8$. For $\rho\le10^{-18}$ and $T\ge49/200$, (3) exceeds $0.431170$.

The [rational verification](verify_saturation.py) uses $\pi<22/7$ and an exponential series with a geometric upper tail. Run python -B -S verify_saturation.py in this directory. No approximation or ensemble equivalence is needed. The estimates concern guaranteed exponents, without any identification of a phase transition.
