# Edge memory under dense perturbations that need not preserve the rotation symmetry

[Physics Commons PC-4276](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4276) · Partial result

For every integer $N>2$, consider the half-line limit of open chains. In an explicit family of static, spatially dense perturbations we obtain the following bounds for the charge-subtracted infinite-temperature **edge** autocorrelation.

* In the pure field case at least $(N^2-4)/(N^2-1)$ of the original weight is at $\pm2\epsilon$ combined. For $N=3$ this is $5/8$, enough to force sign reversals of the full correlation forever, regardless of all other spectral weight.
* Arbitrary sufficiently small relative changes of the local perturbations are allowed, including changes that destroy the rotation symmetry. The first zero is then between $1/(4|\epsilon|)$ and $\pi/(2|\epsilon|)$, uniformly for all sufficiently long chains. There is a subsequent revival. This time measures loss of positive memory by precession.
* For a family with noncommuting terms of order $|\epsilon|$ on every bond, alternating signs at the specified sampling times are guaranteed for times at least of order $|\epsilon|^{-2}$. More generally the guaranteed duration is set by a spatially weighted perturbation norm. The thermodynamic limit can be taken first throughout.

Only the pure field case is asserted to have an infinite lifetime. For the larger family the bounds on oscillation lifetime are one-sided. The eventual spectral type, envelope decay and bulk memory remain open.

## 1. Model and comparison

Write $\Omega=\sum_{a=1}^N|aa\rangle$, $e_i=|\Omega\rangle\langle\Omega|_{i,i+1}$ and $H_0=\sum_i P_i$ with $P_i=e_i/N$. Let $X,Y,Z$ be the usual Pauli matrices on colors 1 and 2, zero on the other colors, with $[Y,Z]=2iX$. Set $G=\sum_i Y_i$. The interactions are fixed half-line sequences restricted to length $L$. Use

$$
H=H_0+\epsilon\sum_i\left(Y_i+i[s_i,H_0]+W_i\right),
\quad S=\sum_i s_i,\quad 0<|\epsilon|,\quad \|s_i\|\le s\le1.
\tag{1}
$$

Here $s_i$ is Hermitian on site $i$, $W_i$ Hermitian on a bounded interval starting at $i$, $\|W_i\|\le\delta_i$, with $\sup_i\delta_i<1$. The coefficients can all be independent of $\epsilon$. Each grouped term is bounded and breaks original reduced-word sectors. Take a frozen alternating 1,3 string with 1 at $i$, and replace that 1 by 2. Both strings are annihilated by $H_0$, so the commutator gives zero between them, while $Y_i$ has matrix element of modulus one. Even the whole sum breaks sectors for the uniform small neighborhood below if the total norm of the $W_j$ incident on each site is less than one. One may impose this additional restriction to preclude cancellations. An example with $W_i=0$ and order-one $s_i$ is $s_i=Z_i$ on every site. The perturbation then breaks the $G$ symmetry since $[G,i[S,H_0]]=-2[\sum_i X_i,H_0]\ne0$.

Use $O=\sqrt{N/2}\,Z_1$ of norm one in the normalized trace inner product $(A,B)=N^{-L}\operatorname{Tr}(A^\dagger B)$. Let $C(t)=(O_\perp,O_\perp(t))$ where the projection removed contains the identity, $H$ and specified conserved charges. The argument works even for removal of the entire zero-frequency subspace. Weight fractions always refer to the original unit norm.

Qingyun Qian's [#7002](https://github.com/OpenRSI-Foundation/physics-commons/issues/7002), [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/885ea607aaa01248418e629140735478d4202fbb/problems/PC-004276-result/proof.md), gave the exact frequency pair for a commuting field plus certain extra word-preserving terms, with weight at least $((N-2)/(N-1))^2$ from the reduced word, as in [Hart, Eq. (40)](https://arxiv.org/abs/2308.00738). We use the larger TL edge constant found by Yixiong Chen in [#7401, §3.1](https://github.com/OpenRSI-Foundation/physics-commons/issues/7401) for PC-3065. The new ingredient is a sequence of exact TL commutant vectors with **exponentially small increments in tracial norm**. This controls their commutator with an extensive interaction and gives the statements beyond the commuting field. The improved pure-field weight is claimed for $s_i=W_i=0$, without the extra bonds of #7002.

## 2. A localized TL edge vector

Let $q+q^{-1}=N$, $q>1$, $d_n=(q^{n+1}-q^{-n-1})/(q-q^{-1})$ and $\rho_n=d_{n-1}/d_n$, including $\rho_0=0$. On $n$ remaining sites take $V_n=\bigcap_i\ker e_i$, with projector $p_n$ of rank $d_n$. The usual open TL decomposition is

$$
\mathcal H_L=\bigoplus_n\Delta_{L,n}\otimes V_n,\qquad
D_{L,n}=\dim\Delta_{L,n}=\binom{L}{(L-n)/2}-\binom{L}{(L-n)/2-1}
$$

with $0\le n\le L$ of the right parity, zero otherwise. The TL generators act on $\Delta$ only. See [Moudgalya and Motrunich](https://arxiv.org/abs/2108.10324) and [Ferydouni and Nachtergaele](https://arxiv.org/abs/2609.38074). In detail, the recursion

$$
p_{n+1}=p_n\otimes I-\rho_n(p_n\otimes I)e_n(p_n\otimes I)
$$

splits $V_n\otimes\mathbb C^N$ into $V_{n+1}$ and the image of the isometry $J_n=\sqrt{\rho_n}(p_n\otimes I)(I_{n-1}\otimes|\Omega\rangle)$ from $V_{n-1}$, where $I_{n-1}$ acts on the preceding sites. This follows by taking the last partial trace $\operatorname{Tr}_n p_n=\rho_n^{-1}p_{n-1}$ and induction. Iterating gives the ballot counts. The reflected decomposition is equally valid. The changes of branching act trivially on the residual $V_n$ index because planar maps between bare $V_n,V_m$ vanish for unequal labels and are scalar for equal labels. Any terminal cup or cap is killed by a projector.

For a traceless symmetric single-site $A$ of $\operatorname{Tr}(A^\dagger A)=N$ define
$$
M_n(A)=p_n A_1 p_n,\qquad M_0=0,\qquad
B_L(A)=\bigoplus_n I_{\Delta_{L,n}}\otimes M_n(A),\qquad B_0=0 .
$$

These vectors commute with each $e_i$. Their coefficients on the multiplicity spaces are chosen independently of the physical length. Put $\beta_n=\operatorname{Tr}(M_n^\dagger M_n)/d_n$. For $n\ge2$,

$$
\operatorname{Tr}_n M_n=\rho_n^{-1}\eta_n M_{n-1},\qquad
1-\eta_n=\rho_n\rho_{n-1}(1-\eta_{n-1})
=\frac{N}{d_nd_{n-1}},\qquad \eta_1=0 .
$$

Indeed the four terms from the two projectors give $(N-2\rho_{n-1})M_{n-1}$ plus $\rho_{n-1}^2$ times the compression of $(\operatorname{Tr}_{n-1}M_{n-1})\otimes I$. The initial partial trace vanishes. Taking the scalar product with $A_1$ gives $\beta_n=\eta_n\beta_{n-1}$ for $n\ge2$, with $\beta_1=1,\beta_0=0$. Since $d_nd_{n-1}-N=d_{n+1}d_{n-2}$ this yields

$$
\beta_n=\frac{d_{n+1}}{(N^2-1)d_{n-1}}\quad(n\ge1),\qquad
\beta_\infty=\frac{q^2}{N^2-1}.
\tag{2}
$$

Compare $B_L\otimes I$ with $B_{L+1}$ on a branch from $V_n$. The diagonal compressions of $M_n\otimes I$ are $M_{n+1}$ and $\eta_n M_{n-1}$ by $J_n$ and the partial trace. The new vector has diagonal blocks $M_{n+1}, M_{n-1}$. For $n\ge2$, expanding the squared difference in **unnormalized** trace, including the off-diagonal blocks by using $\operatorname{Tr}[(M_n^\dagger M_n)\otimes I]=N d_n\beta_n$, gives

$$
E_n=d_{n+1}(\beta_n-\beta_{n+1})+
d_{n-1}(\beta_{n-1}-\beta_n)
=\frac{N}{d_n}(\beta_n+\beta_{n-1}).
$$

For $n=0,1$ direct substitution in the block expansion gives $E_0=N,E_1=2$. Thus $E_n\le 2N$ and $\sum_n D_{L,n}\le2^L$ imply

$$
\|B_{L+1}-B_L\otimes I\|_2\le\sqrt2\,a^L,\qquad a=\sqrt{2/N}<1 .
\tag{3}
$$

Hereafter all 2-norms are normalized. This is a tracial localization result, with no operator-norm locality assumed.

## 3. Overlap and sensitivity to spatially dense errors

Write $b_L=\|B_L(A)\|_2^2$ and $Q_L(A)=B_L(A)/\sqrt{b_L}$. The weights $D_{L,n}d_n/N^L$ concentrate at $n/L=(q-q^{-1})/N$ by comparison with the tilted binomial of up probability $q/N$. Hence $b_L\to\beta_\infty$. Also $b_L\ge q^2/N^2$ for $L\ge1$ since $\beta_n\ge\beta_\infty$ for $n\ge1$ and the zero-label probability is at most $1/N^2$ by the Catalan count. In the branching from the **left** edge the two diagonal compressions of $A_1$ at label $n\ge1$ are $M_n$ and $-\rho_n\rho_{n+1}M_n$. For the second use the reflected $J_{n+1}$, expand $p_{n+1}$ at its first bond and use $\operatorname{Tr}A=0$, $A^T=A$. Thus

$$
(A_1,B_L(A))=N^{-L}\sum_{n\ge1}
(D_{L-1,n-1}-\rho_n\rho_{n+1}D_{L-1,n+1})d_n\beta_n .
$$

On the concentrating labels the ratios of the two ballot counts to $D_{L,n}$ tend respectively to $q/N,q^{-1}/N$ by the binomial formula. Therefore

$$
c_L=(A_1,Q_L(A))\longrightarrow
\sqrt{\beta_\infty}\,(q-q^{-3})/N
=\sqrt{\frac{N^2-4}{N^2-1}}\ge\sqrt{5/8}.
\tag{4}
$$

Equations (2)–(4) also hold for a complex symmetric ladder probe, by sesquilinearity. In particular the normalized overlap of $Q_L(\sqrt{N/4}(Z\pm iX))$ with $O$ is $c_L/\sqrt2$. From (3), $|c_L-c_\infty|\le 2(N/q)\sqrt2\,a^L/(1-a)$. This provides an explicit length cutoff.

For any $R=\sum_i R_i$ supported termwise from $i$ rightwards with $\|R_i\|\le r_i$, the vector $B_{i-1}$ commutes with $R_i$. Telescoping (3) proves the volume-independent estimate

$$
\|[R,Q_L(A)]\|_2\le
\frac{2\sqrt2\,N}{q(1-a)}
\sum_{i=1}^L a^{i-1}r_i .
\tag{5}
$$

## 4. Spectral windows and sign changes

Use $U=\exp(i\epsilon S)$ as a change of frame, so the physical probe is represented by $U^\dagger O U$. Then

$$
U^\dagger H U=H_0+\epsilon G+R,\qquad
r_i=|\epsilon|\left[\delta_i+(8s^2+2s)|\epsilon|\right].
$$

Indeed for a single bond let $f(t)=e^{-itS}P_i e^{itS}$. The first two terms involving the bond in the transformed Hamiltonian equal $f(\epsilon)-\epsilon f'(\epsilon)$, differing from $P_i$ by at most $8s^2\epsilon^2$ since $\|f''\|\le16s^2$. Each field term costs at most $2s\epsilon^2$, and the onsite unitary preserves the support of $W_i$. The probe changes by at most $2s|\epsilon|$ in 2-norm.

Define the frequency residual bound

$$
\gamma=\frac{2\sqrt2\,N}{q(1-a)}
\sum_{i\ge1}a^{i-1}r_i .
\tag{6}
$$

The real rotation generated by $G$ fixes $\Omega$ on every bond. In the TL branch basis it acts by the same rotation on the remaining $n$ legs since every inserted cup is invariant. Hence $Q_\pm=Q_L(\sqrt{N/4}(Z\pm iX))$ satisfy $[G,Q_\pm]=\pm2Q_\pm$. With the self-adjoint commutator $\mathcal L=[U^\dagger HU,\cdot]$, (5) implies

$$
\|(\mathcal L\mp2\epsilon)Q_\pm\|_2\le\gamma .
$$

For disjoint closed windows of radius $w<2|\epsilon|$ about $\pm2\epsilon$, the norm of the corresponding $Q_\pm$ outside its window is at most $\gamma/w$. Cauchy–Schwarz on the overlap with the transformed probe gives the following lower bound on **combined** spectral weight in the windows,

$$
m(w)\ge
2\left(\frac{c_L}{\sqrt2}-2s|\epsilon|-\frac{\gamma}{w}\right)_+^2 .
\tag{7}
$$

Subtraction of any stationary projection affects only the atom at zero. For $\gamma=0$ take exact atoms and omit $\gamma/w$. With $s_i=W_i=0$, (4) proves the asserted pure-field bound. In particular $(-1)^k C(k\pi/(2|\epsilon|))\ge 2(N^2-4)/(N^2-1)-1$ in the half-line limit.

Here are sufficient explicit conditions for finite $\gamma>0$. Take $L$ large enough for the error bound after (4) to be below $0.002$, and require

$$
s|\epsilon|\le 10^{-3},\qquad
\gamma\le |\epsilon|/2000,\qquad w=200\gamma .
$$

Then $c_L\ge0.788$, $w\le0.1|\epsilon|$ and $m(w)>0.60$. The conditions allow arbitrary sufficiently small fixed relative perturbations, with no rotation symmetry required. For a finite interaction range one can also require $\sup_i\delta_i$ below the reciprocal range to ensure every site has a surviving sector-breaking matrix element in the sum.

The tracial autocorrelation of a Hermitian probe is a cosine transform of a positive measure. The remaining weight outside the windows is at most $0.40$. For $0\le t\le1/(4|\epsilon|)$ this gives $C(t)\ge0.60\cos(0.525)-0.40>0.11$. At the sampling times $t_k=k\pi/(2|\epsilon|)$,

$$
(-1)^k C(t_k)\ \ge\ 0.60\cos(0.4)-0.40>0.15
\quad\text{whenever } w t_k\le0.4 .
$$

This includes $k=1,2$, proving the first-zero bounds and a revival. For $W_i=0$ and fixed $s>0$, (6) is $O(\epsilon^2)$, so the guaranteed sequence extends over times of order at least $|\epsilon|^{-2}$. For $s=0$ and errors beginning at $i=\ell+1$, (6) is $O(|\epsilon| a^\ell\sup_i\delta_i)$. This exhibits the dependence on the distance to additional perturbations. If only the first zero is measured, an oscillatory component can be mistaken for irreversible decay.

All these estimates pass to the thermodynamic limit before any long-time statement. For a fixed half-line interaction the finite-volume autocorrelation of the original local probe converges at each fixed time by finite-range locality, continuously at zero. Its spectral probability measures therefore converge weakly. The lower bound on each closed union of windows or atoms passes to the limit by the closed-set inequality. A stationary subtraction in that limit removes only zero-frequency mass. Finite-volume subtractions also obey the estimates along every convergent subsequence of the subtracted constants.

## 5. Scope and checks

[Han et al.](https://arxiv.org/abs/2604.06461) discuss quantum fragmentation and its diagnosis. [Han, Chen and Lake](https://arxiv.org/abs/2401.11294) address a pair-flip system coupled at its boundary. [Gopalakrishnan and Vasseur](https://arxiv.org/abs/2610.20724) analyze transverse coherences with quantum-group symmetry and an additional dynamical assumption for one of their time-domain bounds. Here the sign bounds follow directly from the positive spectral measure, with a majority of its weight in the two windows. There is no extrapolation to generic order-one symmetry breaking, periodic chains, or a nonzero zero-frequency average after subtraction.

Run `python -B -I -X utf8 check.py`. The script constructs small-chain branch matrices directly, tests (2)–(4) and the commutant property, and evaluates the spatial and spectral bounds. The asymptotic argument is analytical.
