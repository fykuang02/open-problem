# H15 · Four projected fields and two pair amplitudes

Use the [H15](https://openrsi.foundation/openrsi-physics/hubbard-2d/H15/) parameters $t=1$, $t'=-1/5$, $U=8$ and total density tending to $7/8$. Take periodic rectangles with both lengths tending to infinity, with an even vertical length for $q=(0,\pi)$. The same bounds apply to the other axial mode by exchanging axes. With $V$ the volume, put

$$
\Delta_x=\frac{1}{4\sqrt2}\sum_{e=\pm e_1,\pm e_2}
 \eta_e(c_{x\uparrow} c_{x+e,\downarrow}-c_{x\downarrow}c_{x+e,\uparrow}),
\qquad \eta_{\pm e_1}=1,\quad \eta_{\pm e_2}=-1,
\qquad B_q=V^{-1}\sum_x e^{-iq\cdot x}\Delta_x .
$$

For a sequence of unit vectors $\Omega$ at fixed total counts set $A_q=2\limsup\|B_q\Omega\|$. These are the uniform and **site-centered** amplitudes in [H15 #9270, Section 1](https://github.com/xiaohuang-6/hubbard-2d-h15-certified-bounds/blob/ce0fc22bf6973da1d6afaea056cd689b9554b8d8/proof.md). In the second mode the vertical bonds cancel identically.

Suppose $\limsup\langle H\rangle_\Omega/V\le E$ and $\|(H-\langle H\rangle_\Omega)\Omega\|=o(V)$. Then the bounds in each row are strict.

| Energy cap $E$ | $A_{(0,0)}$ | $A_{(0,\pi)}$ |
|---:|---:|---:|
| $-0.500000$ | $0.44501$ | $0.28276$ |
| $-0.658714$ | $0.39580$ | $0.24087$ |
| $-0.662600$ | $0.39435$ | $0.23971$ |

For energy-density minimizers the [additional stationarity argument](STATION.md) sharpens the last line to $0.37820$ and $0.16173$ in the two-dimensional limit.

The implication uses the energy cap and the stated variance condition. Ground states automatically satisfy the variance condition, including arbitrary superpositions in a degenerate ground space. It also holds for any sequence with mean excess energy $o(V)$ above its sector minimum, since the sector width is $O(V)$. Choosing maximizing vectors on each volume bounds the ground-space supremum. We give no lower bound on either amplitude.

## 1. From a second moment to a one-point function

For $B=B_q$, locality of even operators gives $\|B\|=O(1)$, $\|[H,B]\|=O(1)$ and $\|[B,B^\dagger]\|=O(1/V)$. In each double sum, only $O(V)$ pairs of overlapping supports contribute. Work on a subsequence realizing $\limsup\|B\Omega\|$, assumed positive. For fixed $m$ form

$$
 \phi_j=B^j\Omega/\|B^j\Omega\|,\qquad j=0,\ldots,m-1.
$$

All denominators are bounded below for sufficiently large volumes at fixed $m$. Indeed, with $r_j=\|B\phi_j\|$, one has for $j\ge1$

$$
 r_j^2\ge\|B^\dagger\phi_j\|^2-O(1/V)
 \ge|\langle\phi_{j-1},B^\dagger\phi_j\rangle|^2-O(1/V)
 =r_{j-1}^2-O(1/V).
$$

This proves the claim inductively. The vectors have distinct total counts. The unit vector $\psi=m^{-1/2}\sum_{j<m}\phi_j$ satisfies

$$
 \mathrm{Re}\,\langle B\rangle_\psi=\frac1m\sum_{j=0}^{m-2}r_j
 \ge(1-1/m)\|B\Omega\|-o(1).
$$

The commutator bound for each fixed power and the variance hypothesis give $\|(H-\langle H\rangle_\Omega)\phi_j\|=o(V)$. Thus $\psi$ retains the limiting energy cap and density. Average this state with its rotation $\uparrow\mapsto\downarrow$, $\downarrow\mapsto-\uparrow$. This preserves singlets and the Hamiltonian and makes the two mean spin densities equal to $p\to7/16$. Denote the resulting expectation by $\langle\cdot\rangle$. It suffices to bound $2\mathrm{Re}\,\langle B\rangle$ uniformly in fixed $m$, then send $m\to\infty$.

## 2. The exact anticommutators

Use the projected fields from [H19 #10620, Section 6](https://github.com/fykuang02/open-problem/blob/07f068d1d4e27dc7c8ec2574c78d8737275e2dca/problems/PC-4354/H19/README.md),

$$
 u_{x\sigma,0}=(1-n_{x\bar\sigma})c_{x\sigma},\qquad
 u_{x\sigma,1}=n_{x\bar\sigma}c_{x\sigma}.
$$

Fourier transform with $V^{-1/2}e^{-ik\cdot x}$. Write $v=(u_{k\uparrow,0},u_{k\uparrow,1},u^\dagger_{q-k,\downarrow,0},u^\dagger_{q-k,\downarrow,1})^T$ and $M_{ij}(k)=\langle v_j^\dagger v_i\rangle$. Positivity of both orders gives

$$
 0\preceq M(k)\preceq S,\qquad
 S_{ij}=\langle\{v_i,v_j^\dagger\}\rangle,\qquad
 S=\begin{pmatrix}D_p&dT\\ -\bar d T&D_p\end{pmatrix},\quad
 D_p=\mathrm{diag}(1-p,p),\quad T=\begin{pmatrix}0&1\\-1&0\end{pmatrix},
$$

$$
 d=V^{-1}\sum_x e^{-iq\cdot x}\langle c_{x\uparrow}c_{x\downarrow}\rangle,\qquad
 |d|\le\sqrt{p(1-p)}\le1/2 .
$$

Different sites anticommute. At a single site only the products $u_{\uparrow,0}u_{\downarrow,1}=c_\uparrow c_\downarrow$ and $u_{\downarrow,0}u_{\uparrow,1}=-c_\uparrow c_\downarrow$ survive among the opposite-spin annihilator products. This gives the stated off-diagonal block of $S$, and the bound on $d$ follows from a principal minor of $S$. In particular $d$ need not vanish. Write $\mathrm{av}$ for averaging over all torus momenta and $D$ for mean double occupation. Fourier orthogonality and the same products yield

$$
 \mathrm{diag}(\mathrm{av}\, M)=(p-D,D,1-2p+D,p-D),\qquad
 \mathrm{av}\, M_{\mathrm{upper,right}}=
 \begin{pmatrix}0&0\\-d&0\end{pmatrix}.
$$

Both diagonal blocks of $\mathrm{av}\, M$ are diagonal. These formulas require no translation invariance.

## 3. A dual inequality

Let $x=\cos k_1$, $y=\cos k_2$, $z=y$ for the uniform mode and $z=-y$ for $(0,\pi)$. Set $\epsilon(x,y)=-2(x+y)+4xy/5$. Fourier transformation of the singlet and exchange of the two fermions in the second term give

$$
 B_q=V^{-1}\sum_k f(k)c_{k\uparrow}c_{q-k,\downarrow},
 \qquad f(k)=(x-(y+z)/2)/\sqrt2 .
$$

Let $J$ be the two by two all-ones matrix and take rational parameters $s>0$, $m_0,b,a,c,g$. Put

$$
 h=\sqrt2\,s,\quad
 L=\begin{pmatrix}-m_0&b\\b&4-m_0\end{pmatrix},\quad
 R=\begin{pmatrix}a&c\\c&g\end{pmatrix},
\quad
 K(x,y)=\begin{pmatrix}
 \epsilon(x,y)J+L & hf(k)J+R\\
 hf(k)J+R & -\epsilon(x,z)J-L
 \end{pmatrix}.
$$

The parameter $m_0$ is a free multiplier. In particular it need not be a supporting chemical potential. Direct substitution gives

$$
 \mathrm{av}\,\mathrm{Tr}(K M)=\langle H\rangle/V-2h\,\mathrm{Re}\langle B_q\rangle
 +m_0(1-2p)-4p-2c\,\mathrm{Re}\,d. \tag{1}
$$

The down-spin hole contribution is $-\epsilon(x,z)(1-\langle n_{q-k,\downarrow}\rangle)$ and its constant term averages to zero. The two copies of the entry $4$ give $4D-4(p-D)$. The anomalous block contributes with the displayed minus sign because $c_\downarrow c_\uparrow=-c_\uparrow c_\downarrow$.

For any real symmetric matrix field $Y$ with $Y\succeq0$ and $Y+K\succeq0$ one has

$$
 \mathrm{Tr}(KM)\ge-\mathrm{Tr}(YM)\ge-\mathrm{Tr}(YS).
$$

Choose $Y$ continuous and periodic. Let $\bar Y$ be its normalized integral over $[-\pi,\pi]^2$. Taking momentum Riemann sums and using (1) and $|d|\le1/2$ yields, with zero-based matrix indices,

$$
 A_q\le\frac{E+C}{\sqrt2\,s},\qquad
 C=\frac{9(\bar Y_{00}+\bar Y_{22})+7(\bar Y_{11}+\bar Y_{33})}{16}
   +|c-\bar Y_{03}+\bar Y_{12}|-\frac74+\frac{m_0}8 . \tag{2}
$$

Indeed $\mathrm{Tr}(YS)$ contains $2(Y_{03}-Y_{12})\mathrm{Re}\,d$, and (1) subtracts $2c\,\mathrm{Re}\,d$ when bounding the pair amplitude. This accounts for the single absolute value **after** integration. The Riemann error tends to zero uniformly in $d$ and $p$ since both are bounded. Section 1 then gives (2).

The same limiting bounds hold along allowed $q_L$ tending to either listed mode. Use the actual $q_L$ in $v$ and $d$ and retain the target $Y$. The exact dispersion in the hole block is $\epsilon(\cos(q_{L,1}-k_1),\cos(q_{L,2}-k_2))$. The form factor is the sum of the two differences of cosines at $k$ and $q_L-k$, divided by $2\sqrt2$. Their changes are uniformly $O(|q_L-q|)$. The resulting error in (1) tends to zero since $\mathrm{Tr}M\le2$.

## 4. A finite certificate for the entire Brillouin zone

Set $n=256$, $\theta_j=\pi j/n$ for $0\le j<2n$ and $\rho=1-5/(4n^2)$. The regular polygon with vertices $\rho^{-1}e^{i\theta_j}$ contains the unit circle strictly, since $\cos(\pi/(2n))\ge1-\pi^2/(8n^2)>\rho$. Express $e^{it}$ in the triangle formed by the origin and its two surrounding vertices. Assign the barycentric weight of the origin equally to all $2n$ vertices. This gives nonnegative continuous periodic weights $w_j(t)$ of sum one with

$$
 \cos t=\sum_j w_j(t)\rho^{-1}\cos\theta_j,
 \qquad (2\pi)^{-1}\int_{-\pi}^\pi w_j(t)\,dt=\frac{1}{2n}.
$$

At a dividing ray both choices have zero weight on the opposite vertex, so the weights agree. The integral follows by rotation covariance. Use product weights in the two coordinates. The matrix $K$ is affine in each cosine separately. Thus it equals the weighted mean of the matrices at the expanded nodes $(\cos\theta_j/\rho,\cos\theta_l/\rho)$. It suffices to certify both inequalities there and interpolate $Y$ with the same weights. Its integral is exactly the unweighted mean of the node witnesses. Equal cosines are folded, leaving indices $0,\ldots,n$ of multiplicities $1,2,\ldots,2,1$.

Run [verify_nambu.py](verify_nambu.py) under Python 3.10 or newer with NumPy.

~~~text
python -I -B -O verify_nambu.py
~~~

All entries of each parameter row are in millionths, in the order $E,s,m_0,b,a,c,g$ and a seed. Zero seed selects the uniform mode and nonzero seed selects the axial mode. The seed helps propose witnesses only. The six rows give $6(257)^2=396294$ independent pairs of cone tests.

- The program uses the half-angle identity with outward integer square roots, starting from exact $1,0,-1$. It checks enclosure width at most $100/10^{12}$ before the expansion by $\rho^{-1}$. Taking the integer midpoint and expanding incurs error less than $2\cdot10^{-10}$ per cosine. Expanded arguments have absolute value less than two.
- In the program the scale named $U$ equals $10^8$, unrelated to the physical repulsion. The rational dispersions and field coefficient are rounded by flooring in these units. The other entries have exact integer scales. The absolute partial derivatives in each cosine are at most four since $s<4$. Thus each entry of the scaled $K$ differs from its integer approximation by less than two. The operator norm error is below eight by the absolute row sums.
- NumPy proposes integer symmetric matrices $Y_{\rm int}$. For a trial real $d$ and $p=7/16$ it factors $S=CC^T$, takes the negative part of $C^TKC$ with sign reversed, and conjugates back by $C^{-T}$ and $C^{-1}$. The program tunes this unknown trial parameter only to reduce the absolute value in (2). It adds a small diagonal offset before rounding. None of the eigenvalue, tuning or rounding calculations needs to be trusted.
- For every node the verifier checks strict positivity of $Y_{\rm int}$ and $Y_{\rm int}+K_{\rm int}-8I$ with Python integers. For a real symmetric four by four matrix with first entry $a$, first off-diagonal column $v$ and trailing block $W$, it checks $a>0$ and the three leading minors of $aW-vv^T$. Therefore $Y=Y_{\rm int}/10^8$ is an admissible witness at the exact node.
- It sums the diagonal and off-diagonal entries with integer multiplicities and tests $0<E+C$ and $(E+C)^2<2s^2 A_{\rm cap}^2$ using rational arithmetic. This proves the strict entries of the table. Failure to generate a suitable numerical proposal would stop the verification.

The checker concerns the displayed energy-to-amplitude implication. A ground-state application also requires the indicated variational energy cap.

## 5. Independent operator checks

Run `python -I -B -S -O audit_nambu.py` for a separate calculation using a sparse Fock basis on a $4\times4$ torus. [The test](audit_nambu.py) uses Gaussian integers and direct fermion signs. Three superpositions containing both fourteen- and twelve-particle components give nonzero real and imaginary parts of $d$ in both modes. For all 96 momentum blocks it checks the two orders of the product against $S$. It then checks the mean matrix and compares (1) with real-space hopping, onsite interaction and all oriented singlet terms for free multipliers of both signs. These finite tests illustrate the algebra. They are independent of the continuous-momentum proof and the energy trial.
