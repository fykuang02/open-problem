# Tractable transverse fields from a rational local rotation of a saturated Heisenberg chain

## The condition

Use the open-chain Pauli normalization of [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15746), with exchange $+1$ and $\|h_j\|\le4$. Put $d_j=4+h_j^z\ge0$ and $g_j=h_j^x+i h_j^y$. Let
$$
 D=4I-\operatorname{diag}(\deg)+\operatorname{Adj}
$$
on the path of $n$ sites. Thus $D$ is half the one-spin-flip Hamiltonian at saturation in the **original** sign convention. Compute
$$
 L^2=\min_{u\in\mathbb C^n}\big(n\|u\|_2^2+n^4\|g+Du\|_2^2\big).
 \tag{1}
$$

**Result.** For fixed constants $A,B>0$, under
$$
 \sum_j d_j\le A/n,\qquad L\le B n^{-\eta},
$$
the promise problem is in deterministic polynomial time for every fixed rational $\eta>0$. At $\eta=0$ it is in deterministic time $\exp(O((\log n)^2/\log\log n))$ times a polynomial in the input size. Both statements allow every fixed inverse-polynomial decision gap and spatially varying transverse directions.

[Peng and Wu](https://zenodo.org/records/25697128) give a hardness construction allowing fields on either side of the cap and explicitly leave the cap-four problem open. [Qingyun Qian, #18685](https://github.com/OpenRSI-Foundation/physics-commons/issues/18685) obtains the same algorithmic conclusions under $\|g\|_2\le B n^{-2-\eta}$ with this longitudinal budget. I use the saturation-sector approach and the repulsive-sector calculation in [Qian's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e804bf494e7805475d0df795b5d99aaa188cfbe8/problems/quantum-information/PC-091687-saturation-sector-truncation/submission/solution.md). The choice $u=0$ contains that regime.

For an eigenvector component of $g$ at eigenvalue $\lambda$ of $D$, the penalty in (1) is $n^4/(1+n^3\lambda^2)$ times its squared norm. This follows by scalar minimization. Thus away from the soft end, say $\lambda\ge c>0$, the allowed transverse norm grows to order $n^{-1/2-\eta}$. No spectral computation is needed. The minimizer solves
$$
 (I+n^3 D^2)u=-n^3 Dg
$$
over Gaussian rationals.

For a localized example take $u$ supported on two well-separated interior sites with values $a$ and $ia$ for rational $a\asymp n^{-1/2-\eta}$, and set $g=-Du$, $d_j=|g_j|^2$. For large $n$ the cap holds since $|g_j|^2+(-4+|g_j|^2)^2=16-7|g_j|^2+|g_j|^4$. Both budgets hold for suitable constants, yet $\|g\|_2=\sqrt{12}\,a$. Even a global change of spin axis cannot remove this example. Projecting onto the plane perpendicular to any common axis, the field differences between the two central sites and adjacent sites in the same support components include two transverse directions of order $a$ with longitudinal components of order $a^2$. At least one projected difference has norm of order $a$ since the two transverse unit vectors are orthogonal.

## 1. Rotating before cutting off sectors

Let $s_j=|1\rangle\langle0|$ create a down spin, $N_j=s_js_j^\dagger$, and $Z_j=1-2N_j$. Use the basis change
$$
 V_j=\frac{1}{\sqrt{1+|u_j|^2/4}}
 \begin{pmatrix}1&-\bar u_j/2\\ u_j/2&1\end{pmatrix},
 \quad H'=(\otimes V_j)^\dagger H(\otimes V_j).
$$
For a local operator the two scalar denominators per site combine to a rational. Subtract the rotated all-up expectation. After this subtraction write $H'=H_*+W_0+W_1+W_1^\dagger+W_2+W_2^\dagger$, with $H_*$ the unrotated exchange at longitudinal field $-4$ minus its vacuum expectation. The perturbations have the forms
$$
\begin{aligned}
 W_0 &= \sum_j a_j N_j +\sum_{\{j,l\}}
 (b_{jl}N_j N_l+c_{jl}s_js_l^\dagger+\bar c_{jl}s_ls_j^\dagger),\\
 W_1 &= \sum_j (r_j+e_j)s_j +\sum_{j\sim l} f_{jl}s_j N_l,\qquad r=g+Du,\\
 W_2 &= \sum_{\{j,l\}} z_{jl}s_j s_l .
\end{aligned}
$$
Braces indicate unordered nearest neighbors, $j\sim l$ both orientations. With constants uniform for sufficiently large $n$,
$$
\begin{aligned}
 \|a\|_1+\|b\|_1+\|c\|_1&=O(n^{-1}),\\
 \|r\|_2&=O(n^{-2-\eta}),& \|e\|_1&=O(n^{-3/2-\eta}),\\
 \|f\|_2&=O(n^{-1/2-\eta}),&\|z\|_2&=O(n^{-1-2\eta}). \tag{2}
\end{aligned}
$$

Here is the expansion justifying (2). Write $t_j=|u_j|$, so $\|t\|_2\le B n^{-1/2-\eta}$ and $\|g\|_2\le\|r\|_2+4\|t\|_2$ since $\|D\|\le4$. The field's lower-left entry is
$$
 \frac{g_j+(4-d_j)u_j-\bar g_j u_j^2/4}{1+t_j^2/4}.
$$
The field's diagonal contribution changes by $O(d_j+t_j^2+|g_j|t_j)$ from saturation. On an exchange bond $j,l$, apply the rotation to $Z_jZ_l+2(s_j s_l^\dagger+s_j^\dagger s_l)$. To first order $V^\dagger ZV=Z-u s-\bar u s^\dagger$ and $V^\dagger sV=s+\bar u Z/2$. Thus the raising-by-one part to first order is
$$
 (u_l-u_j)s_jZ_l+(u_j-u_l)Z_j s_l.
$$
Flipping all $u$ signs on the bond amounts to conjugating the transformed bond by $Z_jZ_l$. Hence corrections to this odd part start at cubic order, while changes in the number-preserving and pair parts start at quadratic order. Taylor bounds are uniform on $t_j,t_l\le1$ by the explicit rational denominators. The independent one-flip remainder therefore has absolute sum bounded by a constant times
$$
 \sum_j(d_j t_j+t_j^3+|g_j|t_j^2).
$$
Use $\|t\|_\infty\le\|t\|_2$, the degree bound two and Cauchy–Schwarz to get (2). The conditional one-flip part can be much larger than $r$, but it creates adjacent down spins.

## 2. Energy norms for the boundary blocks

Change phases on alternate sites so that $H_*$ has hopping $-2$. This leaves the bounds (2) unchanged. On a $k$-particle vector $x$ let $p_j=s_j^\dagger$ delete a down spin and let $p_0=p_{n+1}=0$. Define
$$
 K(x)=2\sum_{j=0}^n\|p_jx-p_{j+1}x\|^2,\quad
 R(x)=4\sum_{j=1}^{n-1}\|p_jp_{j+1}x\|^2,\quad
 G(x)=K(x)+R(x)+n^{-2}\|x\|^2.
$$
Expansion gives $\langle H_*\rangle_x=K(x)+R(x)+2\langle N_1+N_n\rangle_x$ (both endpoint terms at $n=1$). The kinetic form is the exterior-power sum of a tridiagonal matrix of diagonal 4 and off-diagonal $-2$, since an allowed hop passes no occupied site. Its one-body eigenvalues are $4-4\cos(\pi l/(n+1))\ge8 l^2/(n+1)^2$, $1\le l\le n$. Summing the $k$ lowest shows that with $w=k+1$,
$$
 \|x\|\le C n w^{-3/2}\sqrt{G(x)},\qquad
 M_x=\max_j\|p_jx\|\le C\sqrt{n/w}\sqrt{G(x)}. \tag{3}
$$
Indeed telescoping the squared norms and using Cauchy–Schwarz gives $M_x^2\le\sqrt{2K(x)}\sqrt{k}\|x\|$. This also gives
$$
 |\langle W_0\rangle_x|\le C M_x^2/n\le K(x)/4+C' k\|x\|^2/n^2 .
$$
Here a hop expectation is bounded by $\|p_jx\|\|p_lx\|$. Absorbing the linear $k$ by part of the cubic kinetic bound leaves
$$
 \langle H_*+W_0\rangle_x \ge cG(x)-C n^{-2}\|x\|^2 \tag{4}
$$
for fixed $c>0$.

For $y$ in sector $k+h$, $h=1,2$, the key estimate is
$$
 |\langle y,W_h x\rangle|\le C n^{-\eta}w^{-1/2}\sqrt{G(x)G(y)}. \tag{5}
$$
For the $r$ term use $\|r\|_2\sqrt{k+1}\|x\|\|y\|$ by summing the deletion norms squared. For the $e$ term use $\|e\|_1 M_y\|x\|$. For the conditional term use
$$
 |\langle y,s_jN_l x\rangle|=|\langle p_jp_l y,p_l x\rangle|.
$$
Cauchy–Schwarz on oriented bonds gives $C\|f\|_2\sqrt{R(y)} M_x$. For two creations the bound is $C\|z\|_2\sqrt{R(y)}\|x\|$. Substituting (2)–(3) yields (5), with the slowest decay in $w$ from the conditional term. This use of the repulsion is why the first-order rotation error need not be small in operator norm compared with the level spacing.

## 3. Cutting off and computing

Sum $G$ over the sectors of a general vector. On sectors $k\ge m_0$ for a sufficiently large constant $m_0$, (3)–(5) give $H'\ge c_1 G$ as forms. Indeed the negative term in (4) has relative bound $O(w^{-3})$ and the cross terms have relative bound $O(w^{-1/2})$ with at most four neighbors. On the full space we have $H'\ge c_2 G-C_2 n^{-2}I$. To see this also for small $k$, (2)–(3) bound the conditional term by
$$
 \delta G(y)+C_\delta n^{-1} M_x^2
 \le\delta G(y)+\delta G(x)+C_{\delta,m_0} n^{-2}\|x\|^2
$$
for each fixed $\delta>0$ by the telescoping inequality. The pair term costs at most $\delta G(y)+C_\delta n^{-2}\|x\|^2$ and the $e$ term has the same bound by (3). The $r$ term is $O_{m_0}(n^{-2})(\|y\|^2+\|x\|^2)$ there. Apply these bounds to links with lower endpoint below $m_0$ and take $\delta$ small.

Let $\psi$ be any normalized ground vector of the shifted $H'$, energy $E\le0$ by the vacuum trial. Then $G(\psi)\le C n^{-2}$. Write $v_m=P_{\ge m}\psi$, $t_m=\sqrt{G(v_m)}$. Project the eigen-equation and test against $v_m$. Only links of length one or two across the cutoff enter, so (5) and tail coercivity yield
$$
 c_1 t_m^2\le\langle v_m,(H'-E)v_m\rangle
 \le C n^{-\eta} m^{-1/2}t_{m-2}t_m
 \quad (m\ge m_0+2).
$$
This yields a constant step-two cutoff at any fixed polynomial accuracy for $\eta>0$, and a factorial gain for $\eta=0$. More precisely, after $l$ steps from a fixed large cutoff, $t_m\le (C/n)(C n^{-\eta})^l/\sqrt{l!}$. Since $\|v_m\|\le n t_m$, the retained norm is eventually at least $1/2$ for the chosen large cutoff. The retained component has the same excess quadratic form in $H'-E$ as $v_m$ because $(H'-E)\psi=0$. On the tail $H_*\le C G$ by the endpoint terms of $K$, $W_0$ is form bounded by (3), the crossing estimates apply internally, and $|E|\le C n^{-2}$. Consequently the tail excess form is at most $C G(v_m)$, so the truncated energy exceeds $E$ by at most $C t_m^2$.

Taking $l$ a sufficiently large constant (depending on the fixed gap exponent and $\eta$) for $\eta>0$, or $l=O(1+\log n/\log\log n)$ at $\eta=0$, makes the error less than a quarter of the promise gap. The constants need not be optimized for this fixed-promise time bound. Bounded exceptional sizes can be solved in full. Restore the shift and test the truncated matrix at the rational midpoint by Hermitian inertia, for example via realification and exact rational elimination. Its dimension is at most $(n+1)^m$ with $m=m_0+O(1+l)$. The linear system and all local coefficients have polynomial bit complexity by determinant bounds. This proves the stated times.

This does not address hardness at general cap-four fields. In particular (1) still charges a transverse vector at the alternating soft end of the band nearly its full unrotated penalty.

## Research record

[PC-91687](https://openrsi.foundation/openrsi-physics/commons/p/PC-091687/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy constructs chains through eight spins and tests the saturation matrix, one-flip remainder, relative block estimates on the chosen examples and the tail energy identity. The two-defect test extends to 128 sites using the linear system only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
