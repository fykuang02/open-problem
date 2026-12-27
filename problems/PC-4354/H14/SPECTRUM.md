# A momentum-resolved inequality for the exact canonical ground space

All energies in this note are **total** energies. Use [the H14 conventions](README.md), $V=L^2$, $n=5V/12$. No pair field is applied. Write $k=2\pi j/L$ and $B_k=V^{-1}\sum_x e^{ik\cdot x}\Delta_x$. Translations send $c_x$ to $c_{x+y}$ under conjugation by $T_y$. The momentum label $p$ means $T_y\psi=e^{ip\cdot y}\psi$.

## 1. A finite inequality with explicit constants

Let $E_{a,b}(p)$ be the bottom of the indicated two spin counts and momentum, with $+\infty$ for an empty sector. Write $\mathcal P_L$ for momenta represented in the canonical ground space at energy $E_0$. Define
$$
 d_{L,p}(k)=E_{n-1,n-1}(p-k)+E_{n+1,n+1}(p+k)-2E_0,\qquad
 d_L(k)=\min_{p\in\mathcal P_L} d_{L,p}(k).
$$
Set
$$
 b_L(k)=
 \begin{cases}
 \min\{1,\ (1/2+10/d_L(k))/V\},& d_L(k)>0,\\
 1,& d_L(k)\le0 .
 \end{cases} \tag{S1}
$$
Use $1/(+\infty)=0$. **Every** density matrix on the exact ground space satisfies
$$
 \langle B_k^\dagger B_k\rangle\le b_L(k). \tag{S2}
$$
One may minimize over just the occupied ground momenta. The estimate requires no sign assumption on the energies for removing or adding a pair separately. It holds also at $k=0$.

Use $H'=H-2N+V=H_{\rm kin}+\sum_x h_x'$, where $N=N_\uparrow+N_\downarrow$ and $h'_x=(1-2n_{x\uparrow})(1-2n_{x\downarrow})$ is site parity. This constant and linear recentering cancels in $d_{L,p}$. We prove below
$$
 \|[B_k,B_k^\dagger]\|\le\frac1{2V},\qquad
 \|[B_k^\dagger,[H',B_k]]\|\le\frac{11}{2V} . \tag{S3}
$$
First take a unit ground vector of momentum $p$. Let $a=\|B_k\psi\|^2$, $b=\|B_k^\dagger\psi\|^2$. Write $E'_0$ for its energy under $H'$ and $u_\mp$ for the corresponding shifted energy differences to the sectors $(n\mp1,n\mp1,p\mp k)$. Then $u_-+u_+=d_{L,p}(k)$. In nonempty sectors both $u_\pm\ge-9$. Indeed, start in such a minimizing state and return to the canonical counts by one normalized particle operation per spin as in [RECOVERY, Section 4](RECOVERY.md). Per operation the kinetic energy change is at most $5/2$ in absolute value. In the momentum basis the removal formula averages $-\varepsilon_l$ with weights proportional to the expected occupations, and the addition formula averages $\varepsilon_l$ with vacancy weights. The sums over Kraus operators are basis independent. The occupation or vacancy weights before normalization are numbers $a_l\in[0,1]$ with mean $\rho\ge5/12$. Since the grid mean and second moment of $\varepsilon_l$ are zero and four, respectively,
$$
 \left|\frac{1}{V\rho}\sum_l\varepsilon_l(a_l-\rho)\right|
 \le2\sqrt{(1-\rho)/\rho}\le 2\sqrt{7/5}<5/2.
$$
For the interaction, $[h'_x,c_{x\sigma}^{\sharp}]=-2 c_{x\sigma}^{\sharp}h'_x$ and all other site terms commute. In the channel difference formula each summand is thus bounded in absolute expectation by twice the occupation or vacancy, since the projector commutes with parity. This costs at most two after normalization. The returned state has energy at least $E'_0$ regardless of its momentum, proving the lower bound.

When both sectors are nonempty, the double commutator expectation equals
$$
 \langle B_k\psi,(H'-E'_0) B_k\psi\rangle+
 \langle B_k^\dagger\psi,(H'-E'_0) B_k^\dagger\psi\rangle
 \ \ge\ \min(a,b)d_{L,p}(k)-9|a-b|.
$$
For finite energies this follows by writing $a u_-+b u_+$ as the common mass times the sum and one excess term. By (S3), $|a-b|\le1/(2V)$ and thus $\min(a,b)d_{L,p}(k)\le10/V$. Also $a\le\min(a,b)+1/(2V)$. If a sector is empty its vector is zero, so $a\le1/(2V)$ directly. Since $B_k^\dagger B_k$ is translation invariant, dephasing between momenta leaves $a$ unchanged, proving (S2) in general.

The same proof for a ground vector of definite momentum with $ab>0$ bounds the **sum of the two actual Rayleigh energy differences** of the normalized vectors $B_k\psi,B_k^\dagger\psi$ by $10/(V\min(a,b))$. It gives no individual positive lower bound. In particular if $a\ge\eta>1/(2V)$ then
$$
 [d_{L,p}(k)]_+\le \frac{10}{V\eta-1/2}. \tag{S4}
$$

## 2. Fourier algebra and the kinetic estimate

Use $c_{x\sigma}=V^{-1/2}\sum_l e^{il\cdot x}c_{l\sigma}$, $\varepsilon_l=-2(\cos l_1+\cos l_2)$ and $D_l=\cos l_1-\cos l_2$. Reorder the second term of the singlet by CAR. With $t=-k-l$,
$$
 B_k=\frac1V\sum_l f_l c_{l\uparrow}c_{t\downarrow},\qquad
 f_l=\frac{D_l+D_t}{2\sqrt2}.
$$
The pairs at distinct $l$ have disjoint modes. Their annihilator-creator commutators are $1-n_{l\uparrow}-n_{t\downarrow}$ of norm one. Hence the two norms in (S3), for the kinetic term alone in the second, are bounded by $S_0/V$ and $\sqrt{S_0 S_2}/V$, respectively, where
$$
 S_i=V^{-1}\sum_l |f_l|^2(\varepsilon_l+\varepsilon_t)^i,\qquad i=0,2 .
$$
Put $X=\cos^2(k_1/2)$, $Y=\cos^2(k_2/2)$. The two coordinates of $l$ are independent under this average. The first four moments of each shifted cosine $\cos(l_i+k_i/2)$ are $0,1/2,0,3/8$ by grid orthogonality for $L\ge6$. The addition formulas give
$$
 S_0=(X+Y)/4\le1/2,\qquad S_2=3(X^2+Y^2)-4XY,\qquad S_0S_2\le1 .
$$
For the last inequality scale the larger of $X,Y$ to one by homogeneity, ignoring the zero case. At $(1,z)$ the deficit $4(1-S_0S_2)=(1-z)(3z^2+2z+1)$ is nonnegative. This proves the first part of (S3) and a kinetic cost of $1/V$.

## 3. Interaction reduced to three spatial orbitals

Write $B_k=\sum_{ij}U_{ij}c_{i\uparrow}c_{j\downarrow}$. The matrix $U$ is symmetric. On neighbors $U_{ij}=\eta_{ij}(e^{ik\cdot i}+e^{ik\cdot j})/(4\sqrt2 V)$, with zero elsewhere. Each row has Euclidean norm at most $1/(\sqrt2 V)$ and absolute sum at most $\sqrt2/V$, hence $\|U\|_{\rm op}\le\sqrt2/V$ by symmetry.

Fix $x$. Keep its mode and choose an orthonormal basis on the opposite sublattice whose first annihilator $a$ is the normalized row combination $\sum_j U_{xj}c_j/r$, $r=\|U_{x,\cdot}\|_2$. If $r=0$ the commutator is zero. The same spatial change of modes is used for both spins. For a change $c'=Sc$ the coefficient matrix becomes $\overline S U S^\dagger$, preserving symmetry, bipartite support and operator norm. The row of $a$ couples to $x$ with coefficient $r$ and to the rest of the original sublattice by a row of norm $s$ satisfying $r^2+s^2\le2/V^2$. Choose a normalized annihilator $b$ there for this combination, or an arbitrary orthogonal one when $s=0$. This yields
$$
 B_k=rF+sG+B_{\rm rest},\qquad
 F=x_\uparrow a_\downarrow+a_\uparrow x_\downarrow,\quad
 G=a_\uparrow b_\downarrow+b_\uparrow a_\downarrow .
$$
Here $x_\sigma$ denotes $c_{x\sigma}$. The remaining summands have neither $x$ nor $a$ and commute with $[h'_x,F]$ even after taking adjoints. Parity anticommutes with $F$ and commutes with $G$. Consequently
$$
 [B_k^\dagger,[h'_x,B_k]]
 =2h'_x\left(-r^2 K+rsT\right),\quad
 K=F^\dagger F+FF^\dagger,\qquad T=G^\dagger F-FG^\dagger .
$$
In the occupation basis of the six modes $(x_\uparrow,x_\downarrow,a_\uparrow,a_\downarrow,b_\uparrow,b_\downarrow)$ define the nonnegative integer matrix $M=4|K|_{\rm entry}+7|T|_{\rm entry}$. After multiplication by $V^2$ the operator above is dominated entrywise in modulus by $M/4$, since $2r^2V^2\le1$ and $(2rsV^2)^2\le 4z(2-z)\le3<(7/4)^2$ for $z=r^2V^2\le1/2$. Evenness permits an ordinary tensor identity on all unused modes.

An integer certificate for $\|M\|\le18$ uses $W=M^\mathsf T M$ and the positive vector $v=(I+W+W^2+W^3)\mathbf1$. Direct multiplication gives $Wv\le324v$ component by component. Indeed [verify_spectrum.py](verify_spectrum.py) generates the six annihilators by occupation signs, checks the double commutator coefficients and verifies these 64 integers. Conjugating $W$ by the diagonal of $v$ bounds every row sum by 324. Entrywise domination gives the norm bound by applying $M$ to the vector of absolute values. Each site therefore contributes at most $9/(2V^2)$. Summing over sites and adding the kinetic estimate proves (S3).

The certificate also compares the real-space coefficients with the Fourier formula at every pair of momenta on the $6\times6$ torus using exact sixth roots of unity. The general grid argument is analytic. The code does not diagonalize the H14 many-body Hamiltonian or certify a lower bound on $d_L$.
