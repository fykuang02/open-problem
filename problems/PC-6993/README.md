# PC-6993 · A spin Schmidt bound on what mixing two Hubbard references can change

## Purpose and comparison

I use the [revised question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006993/). Credit to Xiao Huang for the [upheld benchmark correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7654). In [Table S4](https://arxiv.org/pdf/2610.30321v3#page=29) the comparison with striped NN-GPEPS at zero diagonal hopping favors stripes by 0.0013 and 0.0030 per site at lengths 16 and 32. The corresponding advantage at diagonal hopping $-0.2$ on length 24 is 0.0026. I use nearest-neighbor hopping as unit.

Alongside [multi-determinant trials](https://arxiv.org/abs/2611.16430), [auxiliary-field optimization](https://arxiv.org/abs/2612.03996) and [neural Gaussian states](https://arxiv.org/abs/2611.26604), consider a joint variational family obtained by adding a number-projected paired branch to a spin-separable determinant expansion. Exact two-vector Ritz optimization removes coefficient-initialization dependence at fixed branches. Here is a limitation one can certify **before** estimating any off-diagonal overlaps. It also applies pointwise during reoptimization whenever its assumptions still hold.

## Interference bound

On an $L$-periodic square with $V=L^2$, put all up modes first and fix $n=7V/16$ electrons per spin. Let normalized $S$ have spin Schmidt rank at most $r$ (for example, a sum of $r$ collinear product determinants). Let normalized $P$ have decreasing squared Schmidt coefficients $\lambda_i$ across this same cut. Write

$$
\epsilon=\sqrt{\sum_{i=1}^r\lambda_i}<1.
$$

For an operator $O=\sum_j a_j A_j\otimes B_j$ with contraction factors, put $C=\sum_j|a_j|$. Then

$$
|\langle S|O|P\rangle|\le C\epsilon.
$$

Indeed each adjoint product acting on $S$ has norm at most one and rank at most $r$ across the cut. Projecting $P$ onto its up support retains squared norm at most the sum of the top $r$ eigenvalues of the up marginal (diagonal projector weights in its eigenbasis lie in $[0,1]$ and sum to at most $r$). Apply Cauchy–Schwarz termwise. Taking the identity gives overlap at most $\epsilon$. If a normalized rank-$r$ approximant to $S$ has norm error $\eta$, replace $\epsilon$ by $\epsilon+\eta$ throughout provided this stays below one. A corresponding approximation error in $P$ adds in the same way.

The following coefficients work at $U=8$.

* For $h=H/V$, take $C_h=16+8|t'|$. Per site there are four directed nearest and four directed diagonal hops per spin and one double occupancy. Spin-preserving fermion bilinears act in their own spin block.
* For charge and spin take $N_\pm(q)=V^{-1}\sum_x e^{iqx}(n_{x\uparrow}\pm n_{x\downarrow})$, $O=N_\pm^\dagger N_\pm$, with $C=4$. The spin convention uses the magnetization difference.
* Take $D=V^{-1}\sum_k f_k c_{-k\downarrow}c_{k\uparrow}$, $f_k=(\cos k_x-\cos k_y)/2$. For $D^\dagger D$, $C\le1$ by summing absolute coefficients after grouping bilinears by spin. The two down operators cross the same up parity string.

For $uS+vP$, $|u|^2+|v|^2=1$, normalized after addition, every such Hermitian expectation differs from the incoherent average with weights $|u|^2,|v|^2$ by at most $4|uv|C\epsilon/(1-\epsilon)$. Indeed the squared norm differs from one by at most $2|uv|\epsilon$, the cross numerator by $2|uv|C\epsilon$, and the average has modulus at most $C$.

Write $e$ for the lower diagonal energy density, $\Delta$ for the splitting, and $x$ for the modulus of the higher branch coefficient. With $b=(C_h+|e|)\epsilon$, the unnormalized expectation of $h-e$ is at least $\Delta x^2-2bx$. Completing the square gives the Ritz energy gain bound

$$
0\le e-e_{\rm Ritz}\le
\frac{1}{1-\epsilon}\min\{2 C_h\epsilon,\ b^2/\Delta\},
$$

omitting the second bound at degeneracy. For $\Delta>0$, any result within $\delta$ above the Ritz optimum has

$$
x\le\frac{b+\sqrt{b^2+\Delta\delta(1+\epsilon)}}{\Delta}.
$$

This follows by bounding the same unnormalized expectation above by $\delta(1+\epsilon)$. Thus its deviations from the lower branch in all three powers are bounded by $x^2$ times the respective diagonal differences in absolute value plus the interference bound. At degeneracy small interference alone cannot guarantee agreement of the powers.

## Evaluation without two-state sampling

For the projected pair state proportional to $(\sum_k g_k c^\dagger_{k\uparrow} c^\dagger_{-k\downarrow})^n|0\rangle$, the paired subsets form orthogonal partners on both sides. With $w_k=|g_k|^2$, the probabilities are $\prod_{k\in I} w_k/e_n(w)$ for $|I|=n$, where $e_n$ is the coefficient of $z^n$ in $\prod_k(1+w_k z)$. If $e_n>0$, bound $\epsilon^2$ by $r$ times the product of the largest $n$ weights divided by $e_n$ (truncated polynomial multiplication takes $O(Vn)$ operations).

Take $g_k=s_k=\operatorname{sgn} f_k$ with the nodes omitted. Then $M=V-2L+2$ modes are active for even $L$ and the spectrum is flat there on $\binom{M}{n}$ subsets. At each tested $L\ge16$, even **any** sum of a million collinear Slaters gives $\epsilon<4.21\times10^{-31}$ and a gap-independent gain below $1.5\times10^{-29}$ per site for both hoppings. This is a bound on the additional coherent gain available at fixed references. A uniform bound also survives taking the infimum over any collection of such reference pairs.

For a fully specified test take a site determinant with columns $x=0\bmod 8$ empty and staggered single spins $(-1)^{x+y}$ elsewhere, reversing their sign for $x\bmod 8\ge4$. Each spin count is $n$, and its energy is zero. Its powers at $q_c=(\pi/4,0)$ and $q_s=(5\pi/4,\pi)$ are the squared Fourier amplitudes of the occupations and spin signs divided by $V^2$. Its pair power counts directed nearest bonds from up to down divided by $16V^2$, by the four real-space coefficients $\pm 1/4$ and orthogonality of distinct hole pairs.

Set $a=n/M$ and $\rho=n(M-n)/(M(M-1))$. For $P$ the diagonal probability of a given active mode is $a$, and exchanging an occupied pair for an empty one has matrix element $\rho s_k s_l$, by counting subsets. For nonzero $q$, write $J=\sum_k |s_k s_{k+q}|$ and $T=\sum_k s_k s_{k+q}$. Then

$$
\langle N_\pm^\dagger N_\pm\rangle =
2[n-J n(n-1)/(M(M-1))\pm \rho T]/V^2,
\qquad
\langle D^\dagger D\rangle =
[(a-\rho)\sum_k f_k^2+\rho(\sum_k |f_k|)^2]/V^2.
$$

The same-spin contribution counts occupied sources minus jointly occupied source-target pairs. Opposite-spin transfers must move a matched pair and give the signed exchange term. Summing the latter over nonzero $q$ gives $-M\rho$ since $\sum s_k=0$. Adding the zero-mode contribution $n^2$ gives the double occupancy numerator. The nearest dispersion sums to zero on the active set by a shift by $(\pi,\pi)$, and the omitted diagonals have total $\cos k_x\cos k_y$ equal to $L-2$ by subtracting the two intersections. Consequently

$$
e_P=8(n^2-M\rho)/V^2+8a t'(L-2)/V.
$$

The check uses exact rational upper bounds for $\epsilon$ from integer square roots. Across both hopping values the energy difference exceeds one and the gain is below $10^{-11}$ for this single determinant. Selected powers rounded to six decimals follow.

| L | stripe spin | paired spin | stripe pair | paired pair |
|---|---:|---:|---:|---:|
| 8 | .379902 | .012667 | .001465 | .040539 |
| 16 | .379902 | .003029 | .000366 | .040962 |
| 24 | .379902 | .001349 | .000163 | .040908 |
| 32 | .379902 | .000755 | .000092 | .040835 |

## Limits

These deliberately simple states have poor absolute energies. This test isolates one obstruction to coherent mixing. It gives no empirical estimate of the optimized phase hierarchy. General neural factors, backflow and spin-mixing orbitals may invalidate the low-rank premise, and an optimized pair spectrum may concentrate on few subsets. The required low-energy, start-independent neural benchmark remains open. Run check.py with Python and NumPy for the four sizes and an independent momentum-Fock expansion on a smaller torus.

## Research record

[PC-6993](https://openrsi.foundation/openrsi-physics/commons/p/PC-006993/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy and rational arithmetic check both hoppings on 8, 16, 24 and 32 squares. An independent 4 by 4 expansion over 120 paired subsets tests the double occupancy, all nonzero spin and charge modes and the pair power.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
