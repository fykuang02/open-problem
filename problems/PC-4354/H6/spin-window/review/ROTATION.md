# The dressed rotation and its uniform error bounds

This note checks and derives the rotation used for H6. The local second generator and the cost observable are due to Jiewen Wang, [#6249, v5, Section 1](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/proof.md). The logarithmic profile, angular separation and undressed spectral estimate follow Feng-Yuan Kuang, [#5393](https://github.com/fykuang02/PC-4354-H6/blob/v1/submission/H6.tex). We give a summability proof of the full remainder and keep the bonds crossing both cutoffs in the perturbation estimate.

## 1. Geometry

Use the Hamiltonian, pair normalization and even torus in the main statement. Write $\tau_i$ for translation by $i$. Take $0<q\le1$, $|a|\le1$, and $\beta=1/T$ with $T\ge0.24983$. Fix a sufficiently large constant $a_0$ independently of volume. We need only $r=|x-y|\ge8a_0$, since $\|\Delta_i\|\le\sqrt 2$. Put $R=r/4$. The two disks of radius $R$ have a gap of at least $r/2$, and $R\le L/(4\sqrt2)$, so each disk and a fixed-width collar use Euclidean coordinates on the torus. Let

$$
\ell(z)=\left[\log\frac{R}{\max(a_0,|z|)}\right]_+,\qquad
\phi_i=q(\ell(i-y)-\ell(i-x)),\qquad
d_{i\mu}=\phi_{i+e_\mu}-\phi_i,\qquad \delta_g=q^2/4 .
$$

For $\chi(z)=\mathbf1_{\{a_0<|z|<R\}}$, introduce

$$
t_{\mu\nu}(z)=\chi(z)\frac{z_\mu z_\nu}{|z|^4},\quad
w(z)=t_{11}(z)+t_{22}(z),\quad k_c=t_{11}-t_{22},\quad k_s=2t_{12},
$$

taking all kernels zero off the annulus. Use $w_i=w(i-x)+w(i-y)$ and $W_0=\sum_i w_i$. We will use

$$
W_0=4\pi\log(R/a_0)+O(1),\qquad
\sum_i|w_{i+v}-w_i|=O_v(1),\qquad
\max_{i,\mu}|d_{i\mu}|\le 2q/a_0,\qquad
\sum_{i,\mu}|d_{i\mu}|^4=O(q^4).
\tag{1}
$$

The first two estimates follow by integrating over unit cells and by comparing fixed shifts. Derivatives of the kernels in the open annulus are $O(|z|^{-3})$. A fixed-width layer at either cutoff radius $\rho$ has $O(\rho)$ sites with values $O(\rho^{-2})$. The last two estimates follow by the Lipschitz bound on $\ell$ and by summing the fourth power of $Cq/\max(a_0,|z|)$ over the two disks enlarged by one lattice step. In particular the nonnegative envelope

$$
h_i=w_i+q^{-2}\sum_\mu d_{i\mu}^2
\quad\text{satisfies}\quad \sum_i h_i^2=O(1).
\tag{2}
$$

This distinction matters on boundary bonds. For instance, at integral $a_0$ a bond starting at distance $a_0$ and directed radially outward can have $w_i=0$ and $d_{i\mu}\ne0$.

## 2. Generators and the trace inequality

Write $D=\sum_i n_{i\uparrow}n_{i\downarrow}$, $n_i=n_{i\uparrow}+n_{i\downarrow}$, and on the oriented bond $(0,e_\mu)$ put

$$
F_\mu=\sum_\sigma c^\dagger_{0\sigma}c_{e_\mu\sigma},\qquad
K_\mu=F_\mu+F_\mu^\dagger,\quad J_\mu=F_\mu-F_\mu^\dagger,
\quad B_\mu=-[D,J_\mu].
$$

The canonical anticommutation relations give
$$
B_\mu=\sum_\sigma(c^\dagger_{0\sigma}c_{e_\mu\sigma}+c^\dagger_{e_\mu\sigma}c_{0\sigma})
(n_{e_\mu,-\sigma}-n_{0,-\sigma}).
$$
Thus $B_\mu$ is Hermitian. It is a spin scalar since $D=\sum_i n_i(n_i-1)/2$ and $J_\mu$ are spin scalars. Define
$$
X=\sum_i\phi_i n_i,\qquad Y=\sum_{i,\mu}d_{i\mu}\tau_iB_\mu,
\qquad G=e^X e^{aY},\qquad S=\operatorname{Re}(GHG^{-1}),
$$
where the real part means the Hermitian part. All these operators commute with total number and spin rotations, in particular with both spin counts. They are real in an occupation basis.

For $P=\Delta_x^\dagger\Delta_y$, the bonds meeting its support have zero $d$. The remaining even terms of $Y$ commute with $P$. The charge of each pair has magnitude two, giving $GPG^{-1}=(R/a_0)^{-4q}P$. On a fixed spin-count sector cyclicity and $\|P\|\le2$ imply
$$
|\operatorname{Tr}P e^{-\beta H}|\le 2(R/a_0)^{-4q}\operatorname{Tr} e^{-\beta S}.
\tag{3}
$$
Indeed for $M=M^\dagger$ and $J=-J^\dagger$, the product formula and Schatten Hölder bound the trace norm of $e^{M+J}$ by $\lim_{n\to\infty}\|e^{M/n}e^{J/n}\|_n^n=\operatorname{Tr} e^M$. Apply this with $M=-\beta S$ and the skew part of $-\beta GHG^{-1}$ as $J$. Positive summation gives (3) at fixed total number and with grand canonical weights.

## 3. Absolute control of higher orders

Let $\operatorname{ad}_A B=[A,B]$. In the expansion of $e^{\operatorname{ad}_X}e^{a\operatorname{ad}_Y} H$, taking the adjoint of the term of orders $(m,n)$ multiplies it by $(-1)^{m+n}$. We claim that the terms with $m+n\ge4$ have bounded sum in operator norm, uniformly in $L,x,y$.

Split $H$ into a bounded number of terms rooted at each $i$, separating hopping orientations and retaining the on-site interaction separately. Split each $B_\mu$ by hopping orientation as well. These pieces are eigenoperators of $\operatorname{ad}_X$ with eigenvalues $0$ or signed bond differences. Set
$$
D_n(i)=\max_{\operatorname{dist}(i,j)\le n+2,\ \mu}|d_{j\mu}|,
$$
using graph distance. A nonzero nested commutator with $n$ bond pieces of $Y$ grows from a root by attaching one bond at a time, each intersecting the preceding support because all pieces are even. After $k$ attachments at most $k+2$ sites are present. The next bond and orientation have at most $C(k+2)$ choices. The product of these counts divided by $n!$ is bounded by $C_0 C_1^n$, also after including the bounded local norms and commutator factors of two. Every attached bond supplies a factor bounded by $D_n(i)$. The derivation rule implies that the nested commutator is itself an eigenoperator of $\operatorname{ad}_X$, with eigenvalue of magnitude at most $(n+1)D_n(i)$. Thus the sum of the norms at root $i$ and orders $(m,n)$, including both factorial denominators, is bounded by
$$
C_0 C_1^n\frac{(n+1)^m}{m!}D_n(i)^{m+n}.
$$

By (1) and the volume bound on graph balls,
$\sum_i D_n(i)^4\le C(n+3)^2 q^4$. Choose $a_0$ large enough that $d_*=2/a_0$ satisfies $C_1d_*e^{d_*}<1$. For $m+n\ge4$, use $D_n(i)^{m+n}\le D_n(i)^4d_*^{m+n-4}$. Extending the resulting positive majorant to all $m,n\ge0$ bounds the total tail by
$$
C q^4 d_*^{-4}e^{d_*}\sum_{n\ge0}(n+3)^2(C_1d_*e^{d_*})^n=O(q^4).
$$
This estimate includes all roots outside the disks and paths crossing the periodic seam.

## 4. Quadratic cost

The commutator with $X$ gives $[X,H]=\sum_{i,\nu}d_{i\nu}\tau_iJ_\nu$ and $[X,[X,H]]=-\sum_{i,\nu}d_{i\nu}^2\tau_iK_\nu$. Set $W=[X,Y]$, a skew-Hermitian spin scalar. The order-two expression is
$$
S=H+\tfrac12[X,[X,H]]+a[Y,[X,H]]+a[W,H]
-\tfrac12 a^2[Y,[H,Y]]+O(1).
\tag{4}
$$
Here the mixed term follows by Jacobi. The coefficients of $W$ in bounded bond operators are $O(d_{i\mu}^2)$ since each orientation in $B_\mu$ acquires another signed difference.

For each fixed displacement $v$, the replacement
$$
d_{i+v,\mu}d_{i,\nu}\longmapsto q^2\sum_{p=x,y}t_{\mu\nu}(i-p)
$$
has total absolute error $O_v(q^2)$ summed over $i$. Away from fixed-width collars of the circles, Taylor's formula gives an error $O_v(q^2|i-p|^{-3})$ on the annuli and zero where the field is locally constant. In a collar at radius $\rho$ use $O_v(q^2/\rho^2)$ on $O_v(\rho)$ sites. Only a bounded set of displacements occurs in (4) because disjoint even terms commute.

Let $\widehat B_\mu=\sum_j\tau_j B_\mu$, and define the local operators
$$
E_{\mu\nu}=-2a[\widehat B_\mu,J_\nu]+a^2[\widehat B_\mu,[H,B_\nu]],
\qquad Q_{\mu\nu}=\delta_{\mu\nu}K_\mu+\tfrac12(E_{\mu\nu}+E_{\nu\mu}).
$$
The sums in these commutators are finite near the indicated bond. Use $Q=Q_{11}+Q_{22}$, $O_c=Q_{11}-Q_{22}$, $O_s=Q_{12}+Q_{21}$ and
$$
\mathrm{Rad}=\sum_i w_i\tau_i Q,\qquad
A=\sum_{p=x,y}\sum_i\left(k_c(i-p)\tau_i O_c+k_s(i-p)\tau_i O_s\right).
$$
Centering each quadratic commutator at its inner bond and using $2t_{11}=w+k_c$, $2t_{22}=w-k_c$, $2t_{12}=k_s$, we obtain
$$
S=H-\delta_g(\mathrm{Rad}+A)+a[W,H]+O(1).
\tag{5}
$$

For comparison with the finite checker, $\sum_v[P,\tau_v R]$ and $\sum_v[\tau_v P,R]$ agree modulo termwise translations, by translating each term of the first sum by $-v$ and relabeling. The weighted cost of each such translation is $O(1)$ by (1). Under signed permutations of the axes, both $J_\mu$ and $B_\mu$ acquire the orientation sign and a shift if reversed. Thus the diagonal $Q_{\mu\mu}$ permute up to shifts and the radial density can be replaced by its dihedral average with total norm error $O(1)$. On the even torus the simultaneous particle–hole map $c_{i\sigma}\mapsto(-1)^{i_1+i_2}c^\dagger_{i\sigma}$ fixes $K_\mu$, negates $J_\mu,B_\mu$ and sends $D$ to $D-N+L^2$. It fixes $Q_{\mu\nu}$ and $W$ since $X$ goes to a scalar minus $X$, and $Y$ goes to $-Y$. Consequently the same interpolation below respects the chemical-potential reflection $\mu\mapsto8-\mu$.

## 5. Interpolation and trace comparison

For $0\le b\le1$ put
$$
H_b=H-\delta_g A-b(\delta_g\mathrm{Rad}-a[W,H]).
$$
Write $Z(F)=\operatorname{Tr} M e^{-\beta F}$ on the space in question, with $M=I$, $M=e^{\beta\mu N}$, or a strictly positive function of total spin at fixed $N$. These weights commute with $S,H,H_b,W$. Equation (5) gives $\log Z(S)\le\log Z(H_1)+O(1)$ by the eigenvalue perturbation bound in each eigenspace of $M$. The constants are independent of the weight. For the normalized weighted expectation at $H_b$, differentiating the trace gives
$$
\log Z(H_1)-\log Z(H_0)=\beta\int_0^1\langle\delta_g\mathrm{Rad}-a[W,H]\rangle_b\,db.
$$

The operators $W$ and $H-H_b$ are sums of bounded, even, finite-range terms rooted at $i$ with coefficients bounded by $Cq^2h_i$ by (2) and (4). For the term $[W,H]$ keep the root of the term of $W$. The commutator of these two sums has norm $O(1)$ by finite overlap and $\sum_i h_i h_{i+v}\le\sum_i h_i^2$. Since $\langle[W,H_b]\rangle_b=0$, we obtain $\langle[W,H]\rangle_b=O(1)$. Also, for each fixed local $B$, even or odd,
$$
\sum_i w_i\|[H_b-H,\tau_i B]\|=O_B(1).
\tag{6}
$$
This follows by the same overlap estimate with $\sum_i w_i h_{i+v}$ and applies to local energy tests.

Suppose $Z(H_0)\le C Z(H)$ and $\langle\mathrm{Rad}\rangle_b\le\kappa W_0+O(1)$, with $\beta\kappa$ bounded. Then
$$
Z(S)/Z(H)\le C'(R/a_0)^{\pi\beta\kappa q^2}.
$$
Together with (3) this yields exponent $4q-\pi\beta\kappa q^2$. When using a total-spin weight for a target spin-projection sector, apply (3) first **in the target sector**. The same conclusion holds if its trace of $e^{-\beta S}$ is dominated by $Z(S)$ and $Z(H)$ is at most a fixed constant times its unweighted partition function. These comparisons are proved in the adjacent-spin argument. For $q=\lambda/8$ and $\kappa=16T/(\pi\lambda)$ the exponent is $\lambda/4$.

## 6. Temperatures at least $u=319/1000$

Set $a=0$ and $q=u\pi/8$. Write $P$ for the one-particle adjacency matrix, $P_+$ its positive part, and $D_w=\mathrm{diag}(w_i)$. Let $d\Gamma$ include both spins. Then
$$
\mathrm{Rad}=d\Gamma(\sqrt{D_w}P\sqrt{D_w})+O(1)
\le 2\operatorname{tr}(D_w P_+)I+O(1).
$$
Indeed $|w_i-\sqrt{w_i w_j}|\le|w_i-w_j|$ for neighboring sites, so the error has bounded norm by (1). The matrix inequality $P\le P_+$ survives congruence and second quantization, and each positive one-particle eigenvalue can occur at most twice.

The constant diagonal entry of $P_+$ is the discrete momentum average of $(2\cos k_1+2\cos k_2)_+$. Its difference from the continuum average is $O(1/L)$ by Lipschitz continuity. The continuum signed function has zero mean, so its positive part has half its mean absolute value. Substituting $k_1=s+t$, $k_2=s-t$ modulo $2\pi$ preserves normalized uniform measure by the surjective torus homomorphism. The average of $|4\cos s\cos t|$ is $16/\pi^2$, hence $\kappa=16/\pi^2$ works because $W_0/L=O(1)$. The angular condition is $q^2/T\le u\pi^2/64<1/\pi$ with angular norm sum at most two. The exponent is at least $u\pi/4$, which exceeds $0.250125$. All bounds in this range hold directly in every fixed spin-count sector.
