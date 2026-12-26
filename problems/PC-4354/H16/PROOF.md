# An adjacent-sector charge gap from one marked alternating path

## Theorem

Consider the periodic square lattice $\Lambda=(\mathbb Z/L\mathbb Z)^2$, $L\ge10000$ even, $V=L^2$, with uniform real nearest-neighbor hopping $t>0$ and no other hopping or field. Write $E_q(R)$ for the lowest eigenvalue of the Hamiltonian on the induced graph on $R\subseteq\Lambda$ in the sector with $|R|+q$ particles,
$$
H_R=\frac U2\sum_{i\in R}(n_i-1)^2-t\sum_{\{i,j\}\in E(R)}T_{ij},
\qquad
T_{ij}=\sum_\sigma(c_{i\sigma}^\dagger c_{j\sigma}+c_{j\sigma}^\dagger c_{i\sigma}).
$$
This is the chemical potential $U/2$ convention, up to a constant. Put $E_q=E_q(\Lambda)$, $u=U/t$,
$$
A(u)=u+5/u,\qquad c(u)=\frac{2}{A(u)+\sqrt{A(u)^2+16}},\qquad F(u)=u+8c(u),
$$
$$
u_+=\max(u,12),\qquad D(u)=\frac{23}{100}+\frac{F(u_+)-F(12)}{2}.
$$
For every $u\ge 2999/250=11.996$ and every integer $1\le q\le V$,
$$
\boxed{E_q-E_{q-1}=E_{-q}-E_{-(q-1)}
\ \ge\ tD(u)\ \ge\ 0.23t+0.474\,\max(U-12t,0).}
\tag{1}
$$
Hence $E_q-E_0\ge |q|tD(u)$ for all $|q|\le V$. For every chemical potential in the open interval $(U/2-tD(u),U/2+tD(u))$ all ground states have exactly $V$ particles. No assumption on the spin gap, uniqueness, or convexity in the particle number is made.

### Inputs and scope

We use Xinyi Bai's [#6406](https://github.com/OpenRSI-Foundation/physics-commons/issues/6406) at [revision a3376d31fcf539d5010167232508d6ebc1b2d8d1](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md), denoted B. In particular we rely on B's **intermediate** box and Riccati certificates for the reference parameters at $u=12$, and its insertion inequalities above 12. B's final statement alone concerns $q=1$ and would not imply (1). We use the original box data unchanged. For the small interval below 12 we prove a stronger local vacancy estimate, so that the same reference inequalities still suffice. The [two new local tests](INSERTION.md) are exact. The separate [finite diagnostic](check_marked.py) tests the new matching identities on small sets. Their general proof is analytic. See [verification notes](README.md) for what was independently run.

Related results include Jacob Damböck's [#5875, Section 3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90655/blob/d1b2eda96c280640807e757ff547e9f38ccacd8a/proof.md) using disjoint path families for the all-charge cost at $u\ge14.7$ and Jiewen Wang's [#5804, Sections 1–2](https://github.com/wjw12/hubbard-2d-certificates/blob/v2/H16-charge-gap/proof.md) using a marked line in a history expansion at $u\ge15$. Both have broader size ranges. We use a single marked component of a **static pair of matchings**, summing out every other path before localization. The remaining configuration carries charge $q-1$ and is allowed to vary. Keeping this charge fixed in the vacancy estimate permits an adjacent-sector comparison and avoids the loss from edges between paths.

Rescale to $t=1$ until the last step. By particle-hole conjugation on both spins with alternating sublattice sign (B, Lemma 1) we have $E_q=E_{-q}$. Fix $q\ge1$ and put $r=q-1$.

## 1. The vacancy inequality permits a charged background

Let $a=c(12)$, $v=151/1000$, and
$$
d(u)=\max\{0,v-(F(u_+)-F(12))\}.
$$
For a set $W$ write $e(W)$ for the number of lattice edges within it and $\nu(W)$ for their maximum matching size. For every integer $s$ with $|s|\le|\Lambda\setminus W|$ we use
$$
\begin{aligned}
E_s(\Lambda\setminus W)-E_s(\Lambda)
\ \ge\ &c(u_+)(4|W|-e(W))+d(u)\nu(W)\\
&+\tfrac12(u_+-u)|W|.
\end{aligned}
\tag{2}
$$

**For $11.996\le u\le12$**, the [local insertion proof](INSERTION.md) establishes (2) by inserting a maximum matching of $W$ before any of the unmatched sites. The two-step hopping correction in the one-site trial is needed only when all four neighbors are present. A collective commutator estimate yields the matching gain. In this range $u_+=12$ and $d(u)=v$. No input to B's matrix verifier is evaluated at a lower value of $u$.

**For $u\ge12$**, B, Lemma 16 and its Section 8 checks give $c(u)\le a$, $F(u)-F(12)\ge0.948(u-12)$, and the scalar hypotheses of B, Lemma 5, with a dimer gain at least $d(u)$ when it is positive. When $d(u)=0$ use the one-site bound alone.

Here are the details of the change of sector in [B, Lemmas 4–5](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L107-L227). Start on an induced graph $R$ with $|s|\le|R|$ and a normalized minimizing vector $\phi$ at $|R|+s$ particles. Then $H_R\phi=E_s(R)\phi$ on the full Fock space, by number conservation. B's Lemma 4 applies to **every normalized eigenvector**. In particular it bounds the sum of the annihilation and creation terms and the auxiliary cross term without requiring either neighboring sector to have higher energy.

- **One site.** Embed $\phi$ with the new site $x$ empty. Form $\phi_\sigma=c_{x\sigma}^\dagger\phi$ and use $\phi_\sigma+\beta V_x\phi_\sigma$ with $V_x$ the sum of hop operators joining $x$ to $R$. Both terms have $|R|+1+s$ particles. For $m=|N_R(x)|$ the two components are orthogonal and the spin average of $\|V_x\phi_\sigma\|^2$ is $m$ by the CAR. Using Lemma 4 with eigenvalue $E_s(R)$, the sum of the two trial energy numerators relative to $E_s(R)$ divided by the sum of their squared norms is at most
$$
\frac{-2m\beta + m A(u)\beta^2}{1+m\beta^2}.
$$
This is the calculation in Lemma 5(1), using the geometric bound on the squared two-step neighborhood weight. At $\beta=c(u)$ we have $4\beta^2+A(u)\beta=1$ and $m\le4$, so the displayed bound is at most $-m c(u)$. At least one of the two Rayleigh quotients satisfies the same bound.
- **Dimer.** When $d(u)>0$, for adjacent new sites $x,y$ use the state $|g,\phi\rangle+\alpha V_{xy}|\chi,\phi\rangle$ from Lemma 5(2), where $V_{xy}$ denotes its boundary hopping. Both $g$ and $\chi$ are linear combinations of the singlet and symmetric doublon-holon states, each with exactly two electrons. The trial lies at $|R|+2+s$ particles. Its two displayed components have different dimer numbers (two versus one or three), so the norm squared is at least one. The dimer matrix identities in B are independent of $\phi$. Matrix elements of even operators on the new pair and on the environment factor between these product vectors. For the environment cross terms B uses
$$
\langle b_x(H_R-E_s(R))b_y^\dagger-b_y^\dagger(H_R-E_s(R))b_x\rangle_\phi
=\langle\{b_x,[H_R,b_y^\dagger]\}\rangle_\phi,
$$
where each $b$ sums annihilators of the same spin on the corresponding neighbor set. This follows by the eigenvalue equation on both sides. The onsite anticommutator vanishes by disjointness of the neighbor sets, while the kinetic term counts minus the edges between them. The environment diagonal terms together with the remaining cross term are bounded by B's Lemma 4 with the same auxiliary linear forms as in B, lines 216–221. Thus the scalar trial inequality of Lemma 5(2) is unchanged on substituting $E_s(R)$ for $E_0(R)$. The gain is at least $c(u)(|N_R(x)|+|N_R(y)|+1)+d(u)$.

For positive $d(u)$ insert a maximum matching of $W$ as dimers and then the remaining sites individually. Otherwise insert every site individually. The sector $s$ stays feasible at each step. Every edge touching $W$ is counted once, when the last of its endpoints is restored, giving (2).

## 2. Mark one path and sum over the others

A charge configuration $b=(D_b,H_b)\in\mathcal C_q$ specifies all doublon and holon sites, with $|D_b|-|H_b|=q$, and leaves the spins of the remaining singly occupied sites free. Write $P_b$ for its orthogonal projector. Let $g(x,y)$ be any symmetric weight positive off the diagonal and zero on it, and set $g(*,x)=g(x,*)=1$. Use the single-matching sum
$$
Z_q(b)=\sum_{M:H_b\hookrightarrow D_b}\prod_{h\in H_b}g(M(h),h).
$$
Use $Z_s$ analogously for nonnegative charges $s$, including $Z_0$ with bijections. An oriented path $\pi=(z_0,\ldots,z_{2k})$ has distinct sites prescribed to be doublons at even indices and holons at odd ones. Steps need not be nearest-neighbor. Include singleton paths. Denote the pattern by $S(\pi)$, the site set by $V(\pi)$, its weight by $w(\pi)=\prod_{\ell=1}^{2k}g(z_{\ell-1},z_\ell)$ and use $z_{-1}=z_{2k+1}=*$. Write $\pi\subseteq b$ if this pattern occurs in $b$, and $b\setminus\pi$ for the configuration with the path pattern removed. It has charge $r$.

Each ordered pair $(M_1,M_2)$ of injections has exactly $q$ oriented path components. Start at each doublon unmatched by $M_1$, follow $M_2^{-1}$ and $M_1$ alternately, and stop at a doublon unmatched by $M_2$. A doubly unmatched site gives a singleton. The graph with the two colors of edges has at most one edge of each color per vertex and every holon has both colors. Thus these paths are disjoint, and all other components are cycles. For a given marked path $\pi$, the two matchings along it are forced. The first pairs $z_{2j-1}$ to $z_{2j}$ and the second pairs $z_{2j-1}$ to $z_{2j-2}$ for $1\le j\le k$. The two remaining injections on $b\setminus\pi$ are arbitrary and independent. They reconstruct a unique pair with the indicated marked path. Counting the $q$ possible marks gives
$$
qZ_q(b)^2=\sum_{\pi\subseteq b}w(\pi)Z_r(b\setminus\pi)^2.
\tag{3}
$$
There is no ordering or permutation factor on the other $q-1$ paths. Define
$$
f_\pi(b)=\frac{\sqrt{w(\pi)}Z_r(b\setminus\pi)}{\sqrt q\,Z_q(b)}
\quad(\pi\subseteq b),\qquad f_\pi(b)=0\quad(\pi\not\subseteq b).
$$
We have $\sum_\pi f_\pi(b)^2=1$. To see the kinetic effect define
$$
W(b,b')=qZ_q(b)Z_q(b')\left(1-\sum_\pi f_\pi(b)f_\pi(b')\right).
$$

**Move.** If $b'$ moves a doublon or holon at $z$ in $b$ to a singly occupied $j$, then
$$
W(b,b')=\sum_{\pi\subseteq b}w(\pi)Z_r(b\setminus\pi)^2
\sum_{m:z_m=z}\frac12\left(
\frac{g(z_{m-1},j)}{g(z_{m-1},z)}
+\frac{g(j,z_{m+1})}{g(z,z_{m+1})}
\right).
\tag{4}
$$
Relabel $z$ to $j$ in the second matching of $b$, a bijection onto injections on $b'$. Sum the resulting mixed weight over ordered pairs of injections on $b$ and the $q$ marks, **choosing the mark before relabeling**. This gives $q Z_q(b)Z_q(b')$. For every marked path avoiding $z$, the relabeling takes place on its complement and is a bijection of the second residual injections onto those on $b'\setminus\pi$. These terms sum to $\sum_{\pi\subseteq b,b'}w(\pi)Z_r(b\setminus\pi)Z_r(b'\setminus\pi)$, exactly the overlap subtracted in $W$. When the mark contains $z$ the weight ratio is that for the incident edge of the second matching, or one if unmatched. Average with reversal of the marked path, which swaps the two colors on that path alone. This gives (4), also for a singleton.

**Deletion.** If $b'$ removes a doublon $i$ and holon $j$ from $b$, then
$$
W(b,b')=\sum_{\pi\subseteq b}w(\pi)Z_r(b\setminus\pi)^2
\sum_{\ell=1}^{2k}\frac{\mathbf 1_{\{z_{\ell-1},z_\ell\}=\{i,j\}}}{2g(i,j)} .
\tag{5}
$$
Extend the first injection from $b'$ to $b$ by the link $M_1(j)=i$. This multiplies its weight by $g(i,j)$. Count $q$ possible marks on the extended pair, obtaining $qg(i,j)Z_q(b)Z_q(b')$. When the mark avoids the link it avoids both vertices. Removing the link from the first **residual** injection gives exactly the overlap times $g(i,j)$. This argument does not require the other path components to remain unchanged. Otherwise the marked path contains the link as a first-color edge. Reversing that path swaps the colors, preserving its weight, so half the sum over all eligible edges replaces the sum over first-color edges. Dividing by $g(i,j)$ proves (5).

## 3. The same active-path form as in the one-charge problem

For any vector $\Psi$ in the $V+q$ particle space put
$$
\Phi_b=\frac{P_b\Psi}{\sqrt q\, Z_q(b)},\quad
F_\pi=\sum_{b\in\mathcal C_q}f_\pi(b)P_b,\quad
R_c=\Lambda\setminus\operatorname{supp}(c),\quad
\xi_\pi^{(c)}=\Phi_{c\cup S(\pi)}\quad(\pi\subseteq R_c)
$$
for $c\in\mathcal C_r$. Then $\sum_\pi F_\pi^2=1$. The bijection $(b,\pi)\leftrightarrow(c=b\setminus\pi,\pi)$ gives
$$
\|\Psi\|^2=\sum_{c\in\mathcal C_r}Z_r(c)^2\sum_{\pi\subseteq R_c}w(\pi)\|\xi_\pi^{(c)}\|^2 .
\tag{6}
$$
A localized vector $F_\pi\Psi$ has the specified doublons and holons on $V(\pi)$. Compression annihilates every hopping term touching this set. Its complement has exactly $V-|V(\pi)|+r$ particles and the complementary Hamiltonian acts there, by reordering the modes. This sector is feasible whenever the localized vector is nonzero. Hence
$$
\langle F_\pi\Psi,(H_\Lambda-E_r)F_\pi\Psi\rangle
\ge\left(\frac u2 |V(\pi)|+E_r(\Lambda\setminus V(\pi))-E_r\right)
\|F_\pi\Psi\|^2
$$
for such paths. Importantly this step is performed **before** splitting the localized norm by $c$. The complementary Hamiltonian is allowed to couple different $c$.

Write $T=\sum_{\{i,j\}\in E(\Lambda)}T_{ij}$. The difference between the full energy and the sum of localized energies is $-\sum_{b,b'}W(b,b')\langle\Phi_b,T\Phi_{b'}\rangle$, by expansion. Insert (4) and (5) using the classification of allowed hoppings in B, Lemma 2. Thus
$$
\langle\Psi,(H_\Lambda-E_r)\Psi\rangle
\ge\sum_{c\in\mathcal C_r}Z_r(c)^2\,\mathcal Q_c(\xi^{(c)}),
\tag{7}
$$
where, suppressing $c$ on $\xi$, the active form is
$$
\begin{aligned}
\mathcal Q_c(\xi)={}&\sum_{\pi\subseteq R_c}w(\pi)
\left(\frac u2|V(\pi)|+E_r(\Lambda\setminus V(\pi))-E_r\right)\|\xi_\pi\|^2\\
&-\sum_{\pi\subseteq R_c}\ \sum_{m=0}^{2k}\sum_{\substack{j\sim z_m\\j\in R_c\setminus V(\pi)}}\kappa(\pi,m,j)
\langle \xi_{\pi_{m\leftarrow j}},T_{z_mj}\xi_\pi\rangle\\
&-\operatorname{Re}\sum_{\pi\subseteq R_c}\sum_{\substack{1\le\ell\le2k\\z_{\ell-1}\sim z_\ell}}
\frac{w(\pi)}{g(z_{\ell-1},z_\ell)}
\langle \xi_\pi,T_{z_{\ell-1}z_\ell}\xi_{\pi_{\setminus\ell}}\rangle .
\end{aligned}
\tag{8}
$$
Here $\kappa$ equals $w(\pi)$ times the half-sum in (4). The move replaces $z_m$ by $j$, and $\pi_{\setminus\ell}$ deletes the two designated consecutive vertices. These operations preserve the required alternating pattern, and the latter leaves a nonempty path even at an end. In (5) the factor $1/2$ is canceled by the two orientations of pair creation and annihilation. The move sum is real by the reverse-move involution. These are precisely the two kinetic sums of [B, Lemma 7](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L263-L276).

## 4. Why the box certificate transfers without any new cases

Use B's $g(x,y)=h_L(x-y)$ for distinct sites, as well as its $S_L$, Riccati inequality (R) and box admissibility (A). For $W=V(\pi)$, B's $f_{\rm match}(\pi)$ is bounded by $\nu(W)$ and $k$. Substituting (2) into (8) and using $c(u_+)\le a$ gives
$$
\frac u2(2k+1)+E_r(\Lambda\setminus W)-E_r
\ge \frac{F(u_+)}2+kF(12)-a e(W)+v f_{\rm match}(\pi).
\tag{9}
$$
The sum of the onsite term and the last term of (2) is exactly $u_+(2k+1)/2$. Also $k(F(u_+)-F(12))\ge(v-d(u))f_{\rm match}(\pi)$. Equation (9) is the exact lower bound used in the proof of [B, Lemma 9](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L500-L545).

**Reduction to the empty background.** Fix $c$, let $S=\operatorname{supp}(c)$ and order the modes in $R_c$ before those in $S$, including the fermionic signs of the permutation. On the resulting subspace $\mathcal F(R_c)\otimes\mathbb C|c\rangle_S$, define $J_c$ by replacing the fixed vector $|c\rangle_S$ by one fixed, singly occupied spin configuration on $S$ and acting identically on the first factor. This is an isometry onto its image and intertwines every hopping operator with both ends in $R_c$.

For each charge-one pattern $\tau$ put
$$
\eta_\tau=
\begin{cases}
J_c\Phi_{c\cup\tau}, & \operatorname{supp}(\tau)\subseteq R_c,\\
0, & \text{otherwise}.
\end{cases}
\qquad
\Psi'=\sum_{\tau\in\mathcal C_1} Z_1(\tau)\eta_\tau .
$$
Then $\Psi'$ belongs to the $V+1$ sector and $P_\tau\Psi'/Z_1(\tau)=\eta_\tau$. Thus the vector family in B's Lemma 7 for the **empty** background is exactly $\eta$. We do not use an energy comparison between $\Psi$ and $\Psi'$.

Replace the diagonal of (8) by the right side of (9). The resulting lower form agrees term by term with the empty-background form in the proof of B, Lemma 9 at $u_+$ **after** the same diagonal replacement. The diagonal terms and weighted norms agree by the isometry and zero extension. A nonzero move requires both active patterns to avoid $S$, so both ends of the hopping edge lie in $R_c$. For a deletion the longer pattern must avoid $S$, again forcing both ends into $R_c$. Both matrix elements are therefore preserved by $J_c$. This includes singleton paths and the limiting sector $q=V$.

We use the positivity proved **for each fixed background** in B, Lemma 9, lines 515–545. Its proof applies (R) at $F(12)$ to the $2k$ displacements and decomposes the residual of the lower form itself into nonnegative box forms using (A). If both endpoints are formal symbols, the entire path is in that box and no exterior part of the path blocks a site there. Hence the exception in (A) for that case is respected. The lower form estimate gives
$$
\mathcal Q_c(\xi)\ge
\left(\frac{F(u_+)}2-4-S_L\right)\sum_{\pi\subseteq R_c}w(\pi)\|\xi_\pi\|^2.
$$
Together with (6) and (7) and B's [certified estimate](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L748-L785) $F(12)/2-4-S_L\ge23/100$, this proves $E_q-E_{q-1}\ge D(u)$ for each $q$. Restore $t$ to conclude (1). Summing (1) from $1$ to $|q|$ and shifting the chemical potential yields the plateau claim. This argument gives no lower bound on neutral excitations, nor does it establish convexity of the sequence $E_q$.
