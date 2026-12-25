# Exact longest-wavelength correlation on a finite ring

Bulchandani and Ha report a finite-size formula in [Eq. (81) and the discussion below it](https://arxiv.org/pdf/2407.08727#page=12). We prove it here using the [rational trace identity](law.md). The model in this appendix is the periodic inverse-square endpoint.

For any $N\ge2$ use the full normalized trace $\tau_N=2^{-N}\operatorname{Tr}$, $S_j^a=\sigma_j^a/2$, zero field and
$$
 H_N=J(\pi/N)^2\sum_{i<j}
    \frac{\mathbf S_i\cdot\mathbf S_j}{\sin^2(\pi(j-i)/N)},\qquad
 s_N^a(q)=N^{-1/2}\sum_{j=1}^N e^{-\mathrm i qj} S_j^a .
$$
Here $\mathrm i^2=-1$ and $S_j^\pm=S_j^1\pm\mathrm i S_j^2$. Define
$$
 C_N(q,t)=\tau_N\left(s_N^3(q)^\dagger
                      e^{\mathrm i t H_N}s_N^3(q)e^{-\mathrm i t H_N}\right).
$$
Then for every real time and $q=\pm2\pi/N$,
$$
 \boxed{\displaystyle
 C_N(q,t)=\frac1{4N}\sum_{j=1}^N
     \cos\left(\frac{2J\pi^2t}{N^2}\left(j-\frac{N+1}{2}\right)\right).}
 \tag{B1}
$$
In the notation of [Eq. (17) of the same paper](https://arxiv.org/pdf/2407.08727#page=5), take $k_j=-\pi+2\pi(j-1)/N$ and $e_0(k)=J(k^2-\pi^2)/4$. For $q=2\pi/N$ the arguments in (B1) equal $[e_0(k_j+q)-e_0(k_j)]t$. The endpoint values $e_0(\pm\pi)$ agree. Spatial reflection handles the opposite momentum, including for odd $N$.

## 1. Removing the momentum by a spin rotation

Take $q=2\pi/N$ and $z_j=e^{-\mathrm i qj}$. Let $U=\prod_j e^{-\mathrm i q j S_j^3}$. Thus $U S_j^+ U^{-1}=z_j S_j^+$. In the notation of (L2)–(L3) at these parameters,
$$
 H_N=-J(\pi/N)^2G,\qquad
 p_i=0,\qquad Q=\mathrm i\sum_{i<j} W_{ij} C_{ij}^3,\qquad
 [G,Q]=0 .
$$
Indeed $\partial Q=0$ at this point because every $p_i$ vanishes. Write $E_{ij}=S_i^+S_j^-$ for $i\ne j$ and define
$$
 T=\sum_{i<j}(E_{ij}+E_{ji})
   =\mathbf S_{\rm tot}^2-(S_{\rm tot}^3)^2-N/2,\qquad K=Q+T/2 .
$$
Since $C_{ij}^3=\mathrm i(E_{ij}-E_{ji})/2$, one has the exact identity
$$
 U^{-1}GU-G
 =\sum_{i<j}\big[(1-W_{ij})E_{ij}+(1+W_{ij})E_{ji}\big]
 =2K .
 \tag{B2}
$$
For example the first coefficient is $g_{ij}(z_j/z_i-1)/2=1-W_{ij}$. Both $K$ and $S_{\rm tot}^+$ commute with $G$ by rotational invariance and (L3). By the same invariance the transverse trace pairing of $s_N^+(q)$ with its evolution equals $2C_N(q,t)$. Conjugating that trace by $U^{-1}$ and using (B2) therefore gives
$$
 2N C_N(q,t)=\tau_N\left(S_{\rm tot}^-
       e^{-2\mathrm i J(\pi/N)^2t\,\operatorname{ad}_K}S_{\rm tot}^+\right),
 \qquad \operatorname{ad}_K X=[K,X].
 \tag{B3}
$$

## 2. A directed path in the trace

Every Taylor coefficient in (B3) is a linear combination of traces of words in $Q$ and the total spin components. The trace identity of Section 1 of [the velocity law](law.md) allows us to evaluate each at the common origin of the ratios. There $W_{ij}=-1$ for $i<j$ and $p_j=j-(N+1)/2$. The operator in the commutator becomes
$$
 K_0=\sum_{j=1}^N p_j S_j^3+\sum_{i<j}E_{ij}.
$$
This is a trace calculation at each order, so no self-adjointness of $K_0$ is needed.

We claim that
$$
 \tau_N\left(S_i^-\,\operatorname{ad}_{K_0}^{\,n}S_j^+\right)
                   =\tfrac12\delta_{ij}p_j^n
 \qquad(n\ge0).
 \tag{B4}
$$
Expand the nested commutators. A chosen $E_{ab}$ with $a<b$ transfers one unit of spin charge from $b$ to $a$. More precisely the adjoint action of each $S_\ell^3$ assigns local charge $\delta_{\ell a}-\delta_{\ell b}$ to $E_{ab}$, and charges add under products and nonzero commutators. A nonzero trace requires zero total charge at every site, by invariance under independent rotations around the third axis. The diagonal field terms carry no local charge.

Thus the chosen transfers, counted with multiplicity, must have net flow from $j$ to $i$ of one unit if $i\ne j$ and zero net flow if $i=j$. All edges go to strictly smaller indices. In the latter case no edges are possible. In the former case the only possible transfers form a single decreasing path from $j$ to $i$. Indeed the largest active vertex has no incoming edge and must emit exactly one, and the assertion follows by continuing along the path. In particular $j$ occurs in a single transfer. Before the first transfer the operator is a scalar multiple of $S_j^+$. A nonzero first transfer must therefore be $E_{aj}$, giving
$$
                         [E_{aj},S_j^+]=-2 S_a^+ S_j^3 .
$$
The $S_j^3$ factor then persists because no further transfer touches $j$ and the diagonal field there commutes with it. Its trace vanishes, with $i\ne j$. Only the no-transfer contribution survives, which proves (B4). Summing the entire exponential series in finite dimension gives (B1), since the $p_j$ are symmetric about zero.

### Collective raising operators of arbitrary degree

There is an exact triangular representation for higher correlations. Write $X=s_N^+(2\pi/N)$, $Y=S_{\rm tot}^+/\sqrt N$, $y=J(\pi/N)^2t$ and $X(t)=e^{\mathrm i tH_N}X e^{-\mathrm i tH_N}$. For any $1\le r\le N$,
$$
 \tau_N\big((X^\dagger)^r X(t)^r\big)
 =\tau_N\big((Y^\dagger)^r e^{-2\mathrm i y K_0}Y^r e^{2\mathrm i y K_0}\big).
 \tag{B4a}
$$
Apply the rotation and trace identity in (B3) to the powers of total raising and lowering operators, which still commute with $G$. In the basis of up-spin sets ordered by the sum of their positions, $K_0$ has diagonal $\sum_{j\ {\rm up}}p_j$ and every transfer strictly decreases that sum.

One must retain the transfers for higher powers. With several sources an earlier transfer can create a factor $B$ at a destination $a$, so $[E_{aj},B S_j^+]$ can contain $\tfrac12[S_a^+,B]$ times the identity at $j$. For instance at $N=3,r=2$ the correlation divided by its equal-time value is $\cos(2y)$. Indeed the Hamiltonian in these units is $\tfrac23(\mathbf S_{\rm tot}^2-9/4)$, with eigenvalues $\pm1$. The two allowed transitions start at zero or one up-spin. The all-down or all-up end is fully symmetric, and the other end has nonzero momentum $2q$ up to sign, hence total spin $1/2$. The two directions have equal weight by spin reversal and reflection. Keeping only the diagonal field in (B4a) would give $(1+2\cos(2y))/3$.

## 3. Higher harmonics

The literal substitution $q=2\pi m/N$ in the finite difference of the periodic dispersion does not work in general. For $N=4,m=2$ put $y=J(\pi/4)^2t$. One finds
$$
 4C_4(\pi,t)=\tfrac14+\tfrac13\cos(2y)+\tfrac5{12}\cos(4y),
$$
whereas that substitution gives $(1+\cos(4y))/2$. To check the first formula, write $\mathbf A=\mathbf S_1+\mathbf S_3$, $\mathbf B=\mathbf S_2+\mathbf S_4$. In units of $J(\pi/4)^2$ the Hamiltonian is $(\mathbf A+\mathbf B)^2-(\mathbf A^2+\mathbf B^2)/2-3/2$. The observable up to sign and normalization is $X=A^3-B^3$ with $\operatorname{Tr}X^2=16$. The sectors with only one triplet have weight $4$ in this trace and give a constant. In the two-triplet sector $X$ is odd under interchange and links total spin one to zero or two, with gaps two and four. In the total singlet $\|X|0\rangle\|^2=4\langle0|(A^3)^2|0\rangle=8/3$ by isotropy. Both orientations of this transition give weight $16/3$ and the remaining weight is $20/3$.

There is a common scaling limit for **every** nonzero $q_N=2\pi m_N/N\to0$ with integer $m_N$, including diverging $|m_N|=o(N)$. If $J q_N t_N\to a\in\mathbb R$, then
$$
                 4 C_N(q_N,t_N)\longrightarrow
                       \operatorname{sinc}(\pi a/2).
 \tag{B5}
$$
Here is a direct finite-ring proof. Put $L_N=\operatorname{ad}_{H_N/J}$, $D_N=\operatorname{ad}_{J_N^3}$ with $J_N^3$ as in (L4), and $s=s_N^+(q_N)$. These two generators commute because $J_N^3=(\pi/N)Q$. With the negative Fourier sign used in this appendix, one has
$$
                         \|(L_N+q_N D_N)s\|_2
                                  \le C|q_N|^{3/2}.
 \tag{B6}
$$
In fact orient each bond by its shorter positive displacement $r\le N/2$, choosing one orientation for a tie. Write
$h_r=(\pi/N)^2\csc^2(\pi r/N)$ and $d_r=(\pi/N)\cot(\pi r/N)$. For $q=q_N$ and $j=i+r$ modulo $N$, suppress the common factor $N^{-1/2}e^{-\mathrm i qi}$. The contributions to $L_Ns,D_Ns$ respectively are
$$
 h_r(e^{-\mathrm i qr}-1)(S_i^3 S_j^+-S_i^+S_j^3),\qquad
 \mathrm i d_r (S_i^3 S_j^+-e^{-\mathrm i qr}S_i^+S_j^3).
$$
The bounds $h_r\le C/r^2$, $|d_r|\le C/r$ and $|rh_r-d_r|\le Cr/N^2$ follow from the trigonometric formulas, the last by Taylor expansion at zero and boundedness away from zero. The coefficients after combination are $O(q^2)$ for $r\le1/|q|$, using $|q|\ge2\pi/N$, and $O(|q|/r)$ for larger $r$. Squaring and summing over the mutually orthogonal bond supports proves (B6).

Commutation and unitarity bound the norm difference between $e^{\mathrm i J t_N L_N}s$ and $e^{-\mathrm i J t_N q_N D_N}s$ by $C|J t_N||q_N|^{3/2}\to0$. The spectral measures of $D_N$ in $\sqrt2\,s$ converge weakly to (L1). Indeed the cutoff argument of Section 3 of [the velocity law](law.md) applies to every fixed moment, with the only change that the finite interval trace pairings carry phases $e^{\mathrm i q_N j}$ at fixed displacements $j$. These tend to one. Uniform bounds on each even moment imply tightness and passage of every moment to any weak limit, and (L1) is determined by its moments. Hence the characteristic functions converge also at the varying argument $-J q_Nt_N$ by tightness. This proves (B5) by isotropy.

## 4. Fixed-degree correlations at all long wavelengths

In the same limit as (B5), every fixed positive integer $r$ satisfies
$$
 \frac{\tau_N\!\left((s^\dagger)^r e^{\mathrm i t_N H_N}s^r e^{-\mathrm i t_N H_N}\right)}
      {\tau_N((s^\dagger)^r s^r)}
       \longrightarrow \operatorname{sinc}(\pi a/2)^r .
 \tag{B7}
$$
The denominator is $(r!)^2\binom Nr/(2N)^r\to r!/2^r$ by expanding into distinct-site subsets. Left and right multiplication by $s$ have norm at most $C_b$ from the tracial space of words of size at most $b$ to size at most $b+1$. Indeed, separate insertion, deletion and unchanged-size terms. For insertion each output has at most $C_b$ choices of inserted site and label, while the sum of squared coefficients per input is bounded by the $N^{-1/2}$ normalization. Deletion is the adjoint of insertion with the conjugate letters. Unchanged-size terms have at most $C_b$ choices in both directions. Thus Leibniz's rule gives (B6) with $s^r$ and constant $C_r$, so the evolution may again be replaced by $e^{-\mathrm i Jt_N q_N D_N}$.

Conjugate $s^r$ back to $Y^r$ by the site rotations with angle $q_N j$. The conjugated $D_N$ differs from $D_N$ by a commutator whose norm on each bounded-size sector is at most
$$
 C_b\left(\sum_{l\le N/2}\frac{|e^{\mathrm i q_N l}-1|^2}{l^2}\right)^{1/2}
 \le C'_b\sqrt{|q_N|}.
$$
This is the counting estimate (L5) applied to the individual Pauli tensors. The full generators have bounded sector norms for each fixed size, so telescoping any fixed power gives the same moments in the limit. At $Y^r$, apply the polynomial trace identity and (L5) exactly as in (L4)–(L6). Omitting the bilocal part costs $O_{n,r}(N^{-1/2})$ for the moment of order $n$. In the remaining diagonal field, every $r$-site subset gives an orthogonal eigenoperator with eigenvalue the sum of its $r$ fields. All have the same squared coefficient and norm. Thus normalized moments converge to those of a sum of $r$ independent uniform variables on $[-\pi/2,\pi/2]$, since sampling a fixed number of fields without replacement differs from independent draws by a collision probability $O_r(1/N)$. This limiting law has compact support. The moment argument of (B5) completes the proof.
