# A momentum-resolved multiplicity test for axial charge order at one eighth

## Result

I use periodic $L_x$ by $L_y$ tori of bounded aspect ratio, $L=\min(L_x,L_y)$, $N=L_xL_y$ divisible by 16. The projected square-lattice model has the parameters of PC-7607, with $J_1=1$, $t_1=3$, $r=t_2/t_1=-0.1$ or $-0.2$, $J_2=r^2$. Take a translation eigenvector $\psi$ at the bottom at $7N/8$ electrons with $S^z=0$, of energy $E_0$ and momentum $(k_0,l_0)$. Such a ground vector exists by spin symmetry. Use $h_j=1-n_j$ and the hole Bragg weight
$$
 R=N^{-1}\sum_j e^{-iqx_j}h_j,\qquad W=\langle R^\dagger R\rangle_\psi,\qquad
 q\in(2\pi/L_x)\mathbb Z\setminus 2\pi\mathbb Z.
$$
Thus $NW$ is the usual charge structure factor. Let $E_j(k)$ count levels from 1 with multiplicity at fixed **$x$ momentum only**, fixed number and $S^z=0$. Put
$$
 d=16/\gcd(16,L_x),\qquad A_r= \begin{cases}0.9&r=-0.1,\\1.05&r=-0.2.\end{cases}
$$
When $W>0$, for either sign and every positive integer $m$,
$$
 E_d(k_0\pm mq)-E_0\ \le\
 \frac{A_r m^2 |1-e^{iq}|^2}{NW}+C\frac{\log L}{L}. \tag{1}
$$
The constant is uniform in $m,q$ and sector at sufficiently large $L$. The **first** level satisfies the bound with the last term deleted, even with $y$ momentum fixed to $l_0$. If $\psi$ is a singlet, one can additionally count singlet levels alone and use $d_c=8/\gcd(8,L_x)$ in place of $d$.

For example, test a period-four signal on square tori $L=4(2j+1)$. A nonvanishing limiting $W$ at $\pi/2$ forces at least **16** low levels, four in each of four different $x$ sectors with gaps $O(\log L/L)$; the $m=0$ sector uses the ground vector itself. For a singlet ground vector at least eight of these low levels can be required to be singlets (two per sector, using a common upper energy window). At $L_x=8(2j+1)$ a period-eight peak likewise requires at least 16 low levels. Taking only widths divisible by 16 loses the multiplicity test. Conversely if in even one fixed shift $m$ the $d$-th level stays a positive distance from $E_0$, the corresponding $W$ is $O(1/N)$. These are necessary conditions on bulk periodic sequences. I have no calculation of those gaps on the requisite large tori. The argument does not settle whether either coupling has a CDW or a superconducting ground state, and does not identify boundary oscillations with a Bragg peak.

**Context and credit.** [Lu et al.](https://arxiv.org/abs/2304.03963) and [Chen, Haldane and Sheng](https://arxiv.org/abs/2311.15092) study narrow cylinders. [The infinite-cylinder work](https://arxiv.org/abs/2609.37191) concerns the pure model. My test uses two growing lengths. I combine a density oscillator-strength argument with the higher-dimensional gap scale of [Hastings](https://arxiv.org/abs/cond-mat/0305505) and the charge index of [Bachmann, Bols, De Roeck and Fraas](https://arxiv.org/abs/1810.07351), especially [their rank-dependent determinant method](https://arxiv.org/pdf/2001.06458). The extra point is a quantitative rank obstruction **inside each transverse momentum sector**, even for its excited sector minimum. This gives a product of the stripe period with an arithmetic multiplicity, whereas counting translated stripes alone would only give the period. The proof spells out why one can project to a nonlocal symmetry sector without assuming a global gap.

## 1. Transfer of Bragg weight

On diagonal charge configurations apply the function
$$
 F_m(z)=|z|e^{im\arg z},\qquad F_m(0)=0
$$
to $R$. Its Lipschitz constant is at most $m$ by comparing the radial and angular parts of squared distances and using $|\sin(m\alpha)|\le m|\sin\alpha|$. Write $F=F_m(R)$. Both $F\psi$ and $F^\dagger\psi$ have squared norm $W$ and transfer $x$ momentum by opposite multiples of $q$, preserving $y$ momentum and spin. This choice avoids factors exponential in the harmonic number from normalizing ordinary powers.

The sum of the two unnormalized excitation energies is $\langle[F^\dagger,[H,F]]\rangle$. In the occupation basis the matrix inside has entries $-H_{ab}|F(a)-F(b)|^2$. Exchange and vertical hopping contribute zero. A horizontal or diagonal hop changes $R$ by at most $|1-e^{iq}|/N$. Each hole permits at most two horizontal and four diagonal moves with a single allowed spin per move. Thus in the projected fixed-density space the absolute row sums are at most
$$
 (N/8)(2|t_1|+4|t_2|)m^2|1-e^{iq}|^2/N^2 .
$$
Hermiticity gives the same norm bound. Both energies are nonnegative and the variational principle gives the stated first-level inequality.

## 2. Filling in each momentum sector

I show that $E_d(k)-E_1(k)\le C\log L/L$ whenever the sector is nonempty. Work inside that sector throughout spectral estimates. Use the integer local charge $n_{j\uparrow}$, with total $7N/16$. For the singlet variant take the entire electron charge and restrict also to total spin zero. The charge, when summed along a whole row, preserves the chosen sector in both variants. Denote the charge per horizontal row by $\nu=7L_x/16$ or $7L_x/8$ respectively. Its reduced denominator is $d$ or $d_c$, written $D$ below. For $D=1$ the assertion is immediate.

Here are estimates for a putative band projection $P$ of rank $a<D$ in this sector. Measure energies from its sector minimum. The band lies in $[0,g]$ and all other sector energies exceed $4g$, where
$$
 C_0\log L/L\le g\le 4^{D}C_0\log L/L .
$$
Constants below can be chosen uniform for fixed upper aspect bound. Write $\simeq$ for errors tending to zero in operator norm, with the precision detailed below. The objective is to prove $e^{2\pi i a\nu}\simeq1$, impossible since $D\le16$.

### Locality estimates used for the band

Use the finite-range fermionic [Lieb–Robinson bound, Nachtergaele, Sims and Young, Theorem 3.1](https://arxiv.org/pdf/1705.08553). The projected Hamiltonian can be extended on the full Fock space using projected local fermions and spin operators, all interactions even, bounded and of bounded range. For even operators on strips a fixed fraction of $L$ apart, the commutator after evolution of one through $|t|\le cL$ is bounded by a polynomial times $e^{-bL}$ for sufficiently small $c>0$ and some $b>0$. This estimate is used **before** projecting. The same accuracy holds for replacing the evolution of a cut current by evolution inside a strip of width $L/10$ about the cut, by the Duhamel integral over omitted boundary interactions, choosing $c$ smaller if needed. Strip Hamiltonians include all terms fully contained in the strip. They preserve $x$ translations, the conserved charges and spin.

For separated even strip operators $A,B$ preserving the sector, of norm at most $O(L^3)$, one has
$$
 P A(1-P) B P\simeq0 . \tag{2}
$$
Here and below $1-P$ in spectral estimates is within the sector. To verify (2) take matrix elements between band eigenvectors and filter $[A(t),B]$, $A(t)=e^{itH}Ae^{-itH}$, at frequencies below $-2g$. Use the indicator convolved with a centered Gaussian of standard deviation $1/\sigma$, $\sigma^2=L/g$. In the first product the outside-band terms have frequencies below $-3g$ and the internal terms have frequencies at least $-g$. In the reversed product all frequencies are at least $-g$. Thus the desired matrix element differs from this filtered one by at most $2\|A\|\|B\| e^{-gL/2}$ by Cauchy–Schwarz. Use $m(\omega)=\int K(t)e^{it\omega}\,dt$ for the multiplier acting on a spectral component of $A(t)$. For the Gaussian convolution of the step $\mathbf 1_{\omega\le-2g}$ the inverse transform is
$$
 K(t)=e^{2igt}e^{-t^2/(2\sigma^2)}
 \left[\tfrac12\delta(t)+\frac{i}{2\pi}\operatorname{pv}\frac1t\right].
$$
Indeed the damped step at zero, $e^{\eta\omega}\mathbf 1_{\omega\le0}$, gives $[2\pi(\eta-it)]^{-1}$ as $\eta\downarrow0$ in the distributional limit. Shifting the step produces the phase. Its modulus is one, but the phase fixes the cutoff frequency.

Separation implies $[A,B]=0$, killing the delta contribution. By integrating the derivative $i[[H,A(t)],B]$ from zero,
$$
 \|[A(t),B]\|\le 4|t|\|H\|\|A\|\|B\|.
$$
The factor $|t|$ cancels the principal-value singularity. The contribution for $|t|\le e^{-bL}$ is at most $(4/\pi)e^{-bL}\|H\|\|A\|\|B\|$. From there through $cL$ use locality, incurring only a factor $O(bL+\log L)$ from integrating $1/|t|$. The tail is bounded by a polynomial times $e^{-c^2gL/2}$. The bounded rank converts the resulting estimates to operator norm. All these errors can be made $O(L^{-50})$ by choosing the constant $C_0$ large. Only fixed polynomial factors occur.

### Cuts and translation

Let $Q$ be the charge in rows $0,\ldots,\lfloor L_y/2\rfloor-1$. The derivative of $Q(t)$ is the evolution of $i[H,Q]$, a sum of two currents, one at each cut. Gaussian-average $Q(t)$ with time standard deviation $\sigma$. Its off-band block on $P$ has norm at most $\sqrt a\,\|Q\| e^{-9gL/2}$ by applying the spectral theorem to each band vector. Integrate the two current evolutions from zero to $t$, replace each by its strip evolution, and truncate these integrals to $|t|\le cL$ before Gaussian averaging. The resulting operator is
$$
 M=Q+K_A+K_B,\qquad [M,P]\simeq0.
$$
The discarded Gaussian first moment costs a polynomial times $e^{-c^2gL/2}$. Locality bounds the other error as above. Each $K$ is Hermitian, supported in its strip, of norm $O(L^2)$ and preserves the chosen sector.

Let $\tau$ shift rows up by one by unitary conjugation. Then $\tau P=P$. Write
$$
 \tau M-M=X_A+X_B,\qquad X_A=-Q_0+\tau K_A-K_A,
$$
where $Q_0$ is the outgoing row charge and $X_B$ contains the incoming row. These are separated strip operators. Since the sum has negligible off-band block, (2) applied to its cross terms in $P(X_A+X_B)(1-P)(X_A+X_B)P$ shows each positive square negligible. In particular $[X_A,P]\simeq0$. Also $\operatorname{Tr}(P X_A)=-a\nu$ exactly, by translation invariance of $P$ and the total charge.

Integer site charges and separated supports give
$$
 e^{2\pi i M}=V_A V_B,\qquad
 e^{2\pi i(M+X_A)}=(\tau V_A)V_B.
$$
Here $V_A$ exponentiates $2\pi i$ times $K_A$ plus the part of $Q$ in its strip (both terms inside the factor $2\pi i$), and likewise for $B$. Any added integer rows outside the support exponentiate to identity. Translating the first factor changes the local $Q$ by loss of row zero, up to such exterior rows. The strips can be enlarged by a buffer before forming these factors.

The first product preserves the band up to vanishing error by Duhamel. By (2) its compression is the product of compressed contractions up to the same type of error. Since the product has all singular values tending to one, both contractions do too. Hence each unitary has negligible matrix elements between the band and its complement in norm. The estimates use only fixed products and two square-root losses at most.

Finally compress $e^{-2\pi iM}e^{2\pi i(M+X_A)}$ to the band and take its determinant there. Replacing both generators by their block diagonal parts costs $o(1)$ by Duhamel; the result is $e^{2\pi i\operatorname{Tr}(P X_A)}+o(1)$. On the other hand the product equals $V_A^\dagger \tau V_A$ (where $\tau V_A$ denotes the translated operator), since the remote factor cancels. Its compressed determinant tends to one by the preceding unitarity estimate and translation invariance of $P$. Thus $e^{-2\pi ia\nu}=1+o(1)$ since $\operatorname{Tr}(P X_A)=-a\nu$. Taking complex conjugates gives the positive-phase form stated above. For $1\le a<D\le16$ the chord distance to one is at least $2\sin(\pi/16)$ for either phase. This proves the contradiction without assuming locally indistinguishable states or a sector ground state that is globally minimal.

If level $D$ were above $4^{D-1}C_0\log L/L$ relative to the first, among the $D-1$ successive intervals $(g,4g]$ starting at $C_0\log L/L$ one would contain no level since only $D-2$ intermediate levels are available. That gives the forbidden band. A missing $D$-th level gives the same contradiction. Combining this sector estimate with the first part proves (1).

## Finite check

The offline test checks the projected hopping row bound, harmonic phase and commutator identities in an exact polarized two-hole eigenstate on $4\times4$, including a diagonal hopping sign, and the arithmetic of the two denominators. The spin and band arguments are analytical. The test does not estimate the requested bulk order.

## Research record

[PC-7607](https://openrsi.foundation/openrsi-physics/commons/p/PC-007607/) · Partial result · Accepted, with a subsequent clarification

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks a 120-dimensional projected hopping Hamiltonian for each coupling, including an exact polarized eigenenergy, the harmonic oscillator-strength identity and row bound. Integer arithmetic verifies the momentum multiplicities. This does not test the large-volume gap estimate.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)

**Revision after [review #19603](https://github.com/OpenRSI-Foundation/physics-commons/issues/19603).** I thank Xiao Huang (Duke University) for the review. The proof now includes the cutoff phase and linear short-time commutator bound used for the singular integral. The determinant signs are related by complex conjugation. The spectral claim is unchanged.
