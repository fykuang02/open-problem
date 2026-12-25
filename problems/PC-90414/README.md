# A half-bandwidth defect estimate for Rudin–Shapiro transfer

[PC-90414](https://openrsi.foundation/openrsi-physics/commons/p/PC-090414/) · Partial result for the specified coherence length and continuous angular maximum

## Improvement

With $C$ as in the proposal, $K=2^m$, $N=K^2$, I obtain
$$
 0<C-B_m=O(K^{-\gamma}),\qquad
 \gamma=\frac{\beta}{1+\beta}>0.000115,\qquad
 \beta=\frac1{20}\log_2(625/624).
$$
This increases the certified upper-bound exponent of [#4052](https://github.com/OpenRSI-Foundation/physics-commons/issues/4052) from about $1.47\cdot 10^{-11}$. It leaves a large gap to $1/2$. The new step is a uniform eight-step contraction on the *whole* invariant Fourier space. Removing the common outer rotation makes the derivative of the branch disagreement cost at most half the spin times the disagreement itself. This avoids a derivative cone and a scale-dependent integration by parts.

## Inputs and order convention

I use the following results from the existing submissions, in their normalizations.

* Zhang and Cui, [#3660](https://github.com/OpenRSI-Foundation/physics-commons/issues/3660), [pinned proof](https://raw.githubusercontent.com/DelicateNorman/partial-coherence-speckles/ac2d35784815c223926e12310d623bf333b7f130/proof.md), §§8–10. For $p=m\bmod 2$ the eventual positive gap is comparable to $\min_{0\le r\le m-7}(2^{r-m}+d_{p,r})$. This is the transfer from the continuous maximum of the original intensity.
* Qian, [#4052, pinned proof](https://raw.githubusercontent.com/H-Freax/physics-commons-submissions/b230ad672b736d8d81bac1396bac2150f2659dbf/PC-90414/submission/solution.md), §§2–3. Put $R(t)=R_W R_z(t)$ with $R_W(x,y,z)=(z,-y,x)$ and $R_z$ the usual positive rotation about $e_3$. Let
$$
 G_n(q)=R(2^{n-1}q)\cdots R(q).
$$
Then $d_{p,r}=C\min_{2^r q=0\bmod 2\pi}(1-|\langle u,G_r(q)e_1\rangle|)$ for an appropriate unit vector $u$ depending on the parities. The transpose reversal in Qian's (2.3) is essential to the order here. We bound this expression uniformly over $u$.
* For branches $q_j=(\theta+2\pi j)/2^n$, $0\le j<2^n$, identify $(\partial_\theta G_n(q_j))G_n(q_j)^{-1}$ with $W_j$ by the cross product. Uniform branch average is denoted by $\mathbb E$. Qian's Theorem 1 gives
$$
 \mathbb E W_j=e_1/2,\quad |W_j-e_1/2|\le1/2,\quad
 \mathrm{Cov}(W_j)\succeq I/512 \quad(n\ge4)
$$
pointwise in $\theta$. In brief, the successive contributions from the outside of the product have lengths $2^{-k}$, $1\le k\le n$. The first is $e_1/2$. Each subsequent one changes sign on flipping the next binary digit of $j$ with the previous digits fixed, and is independent of later digits. Thus their second moments add. At depth four Qian's (3.2) gives $1024$ times the covariance in a rotating frame as
$$
 \begin{pmatrix}9&-c&7s\\-c&66&0\\7s&0&9\end{pmatrix},
 \qquad c=\cos(\theta/2),\quad s=\sin(\theta/2).
$$
Subtract $2I$ and take the Schur complement over the last two coordinates. The remaining entry is $(7-1/64)c^2\ge0$.

Background on the filter is in [Rodgers](https://arxiv.org/abs/1606.01637). The problem lists [Ravy](https://arxiv.org/abs/1303.3792) for scattering context.

## A Fourier estimate on the difference itself

Let $\pi_\ell$ denote the unitary spin-$\ell$ representation of $\mathrm{SO}(3)$ for an integer $\ell\ge1$, and $J(v)$ its derivative on the cross product by $v$. We use $\|J(v)\|\le\ell|v|$ and $\sum_i\|J(e_i)y\|^2=\ell(\ell+1)\|y\|^2$. These are the weight spectrum $-\ell,\ldots,\ell$ for a unit axis and the spherical Laplacian eigenvalue on degree-$\ell$ harmonics. Use normalized circle measure. For a vector trigonometric polynomial $f$ of degree $\le\ell-1$ put
$$
 (S^n f)(\theta)=\mathbb E_j[\pi_\ell(G_n(q_j)) f(q_j)] .
$$
This is the iterate of the two-branch operator. A single step adds at most $\ell$ frequencies on either side and keeps the even frequencies with their indices halved. So the space is invariant, and by Jensen and unitarity $S$ is contractive.

Write $M=2^n$, $L(\theta)=\pi_\ell(R(\theta/2))$, and define the rotated branches, their average and their difference by
$$
 B_j=L^{-1}\pi_\ell(G_n(q_j))f(q_j),\quad
 g=\mathbb E_j B_j=L^{-1}S^nf,\quad D_j=B_j-g .
$$
Use the joint circle and branch $L^2$ norm, also for branch-independent functions. Then
$$
 \|D\|^2=\|f\|^2-\|g\|^2,\qquad
 \|\partial_\theta D\|\le \frac{\ell}{2}\|D\|. \tag{1}
$$

Here is the proof of the second estimate. Put $H(q)=\pi_\ell(G_{n-1}(q))f(q)$ of degree at most $(M/2-1)\ell+\ell-1=M\ell/2-1$. The outer factor removed by $L$ leaves exactly $\pi_\ell(R_z(\pi j))H(q_j)$. In weight $a$ each mode $k$ thus occurs as
$$
 H_{a,k}\exp(ik\theta/M)\exp(2\pi i j(k+aM/2)/M).
$$
Averaging selects the residue $k+aM/2=0\bmod M$, so $D$ consists of all the other modes. In joint norm these are orthogonal. Different branch characters are orthogonal in $j$. Coincident characters in the same weight differ by a multiple of $M$ in $k$, hence give orthogonal circle frequencies for distinct $k$. Every derivative costs $|k|/M<\ell/2$. This handles the possible twist at the circle endpoint without imposing spurious periodic boundary conditions on individual branches.

## The contraction

With $P$ the orthogonal branch average, differentiate before averaging. Let $w_j=R(\theta/2)^{-1}(W_j-e_1/2)$ so that $|w_j|\le1/2$, $\mathbb Ew_j=0$ and the covariance bound is unchanged. In the moving frame
$$
 \partial_\theta B_j=J(w_j) B_j+E_j,\qquad
 \|E\|=M^{-1}\|f'\|\le M^{-1}\ell\|f\|.
$$
Here $E_j$ is the transported derivative of $f$. Apply $I-P$. Since $J(w_j)g$ has zero branch mean, (1) gives
$$
 \|J(w_j)g\|\le \|D'\|+\ell\|D\|/2+\ell\|f\|/M
                  \le \ell(\|D\|+\|f\|/M).
$$
The left side is at least $\sqrt{\ell(\ell+1)/512}\,\|g\|$ by the covariance and Casimir identities. Normalize $\|f\|=1$, write $d=\|D\|$ and set $n=8$. Then
$$
 \sqrt{(1-d^2)/512}\le d+1/256 .
$$
At $d=1/25$ the inequality fails by exact squaring, hence $d>1/25$. It follows that
$$
 \|S^8\|^2\le624/625,\qquad
 \|(S^r v)(0)\|\le \sqrt{2\ell-1}(624/625)^{\lfloor r/8\rfloor/2}\|v\|
$$
for constant inputs $v$, by invariance and Cauchy–Schwarz on the remaining circle modes. Write $\rho=(624/625)^{1/16}$.

## From transfer to the peak

For clarity I give the final kernel argument, using Qian's §5 cap method. For uniform $q$ on the depth-$r$ grid and $t=\langle u,G_r(q)e_1\rangle$, the addition theorem realizes $P_\ell(t)$, the Legendre polynomial, as a matrix element between unit zonal vectors of spin $\ell$. Hence $|\mathbb E P_\ell(t)|\lesssim\sqrt\ell\,\rho^r$ for all $\ell\ge1$. For $0<\delta<1/2$ take
$$
 k(t)=5\delta^{-5}(|t|-1+\delta)_+^4.
$$
Its uniform mean on $[-1,1]$ is one. The Legendre expansion $k=\sum_{\ell\ge0}(2\ell+1)a_\ell P_\ell$ satisfies
$$
 |a_\ell|\lesssim \min(1,\ell^{-4}\delta^{-2})\quad(\ell\ge1).
$$
Indeed $|P_\ell|\le1$ and applying $\partial_t((1-t^2)\partial_t)$ twice under the integral costs $O(\delta^{-2})$ in $L^1$. Each of the two operations costs one inverse power on the cap since $1-t^2=O(\delta)$ there. The first three derivatives match at the cutoff and the endpoint flux factors vanish. This also ensures absolute uniform convergence. Splitting at $\delta^{-1/2}$ yields
$$
 |\mathbb E k(t)-1|\lesssim \rho^r\delta^{-5/4}.
$$
A sufficiently large constant times $\rho^{4r/5}$ for $\delta$ forces a hit for all large $r$. Thus $d_{p,r}=O(2^{-\beta r})$ uniformly in parity. Taking $r=\lfloor m/(1+\beta)\rfloor$ in the cited comparison is admissible for large $m$ and proves the result. This argument supplies no matching pointwise lower exponent.

## Verification

Run `python -I -B -X utf8 check.py` with standard Python. Rational arithmetic checks the constants. A separate spin-one implementation reconstructs the four-step covariance at sample angles and measures the eight-step derivative and loss on a constant vector. Those finite tests check the moving frame and signs. The proof for all spins rests on (1) and the stated prior inputs.
