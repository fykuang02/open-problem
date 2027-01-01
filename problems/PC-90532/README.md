# Uniform canonical source comparison and a projected dimer bound

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90532](https://openrsi.foundation/openrsi-physics/commons/p/PC-090532/). For [#3836](https://github.com/OpenRSI-Foundation/physics-commons/issues/3836) I work on the even periodic cubic lattice ($L\ge4$, $V=L^3$) at $N_\uparrow=N_\downarrow=V/4$. I use the strong-coupling rotation of [#4851](https://github.com/OpenRSI-Foundation/physics-commons/issues/4851) ([proof](https://github.com/QingyunQian/OpenProblemHunter/blob/64f59db80269b82033c5bdf3a227104187929134/problems/PC-090532-canonical-pairs/README.md)). That work gives a nearest-neighbor bound $1/8-\theta\log(4)/12-O(h)$ for $\theta\le1$. The full two-particle orbital comparison of [#13130](https://github.com/OpenRSI-Foundation/physics-commons/issues/13130) ([paper](https://github.com/yuema137/physics-commons-tasks/blob/c0a9505103f4752bee7140a77f00cf1bf91314a9/results/pc-090532-pair-orbitals/orbitals.tex)) addresses a different issue. Here I compare the **whole onsite-pair density matrix** to a hard-core model in a joint limit and strengthen the local bound uniformly. For general background see [Datta, Fernández and Fröhlich](https://arxiv.org/abs/math-ph/9809007).

## Claims

Write $h=t/u$, $\theta=Tu/t^2$, $b_x=c_{x\downarrow}c_{x\uparrow}$, $d_x,e_x$ for double and empty projections. Work in units $t^2/u$ with the shift $uV/4$ added before scaling. For **every** Hermitian $V\times V$ matrix $Q$ of operator norm at most one add the dimensionless source
$W=\sum_{xy} b_x^\dagger Q_{xy}b_y$.
Define

$$
R_p=-2\sum_{\langle xy\rangle}
 (d_xe_y+e_xd_y+b_x^\dagger b_y+b_y^\dagger b_x).
$$

Let $f_H(Q)$ be the shifted scaled free energy per site including $W$, and $f_p(Q)$ that of $R_p+W$ on the no-singles space with exactly $V/4$ pairs. Uniformly in $0<\theta\le\Theta$ for each finite $\Theta$, all $L$ and small $h$,

$$
|f_H(Q)-f_p(Q)|\le C_\Theta h^2 .                              \tag{1}
$$

No row-sum bound on $Q$ is required. At zero source put $G_{xy}=\langle b_y^\dagger b_x\rangle$ in each system. Then with trace norm,

$$
V^{-1}\|G_H-G_p\|_1 \le C_\Theta\min(1,h\sqrt{V/\theta}).        \tag{2}
$$

This includes the condensate density difference by testing the constant-mode projector. Independently, with $H_2(p)=-p\log p-(1-p)\log(1-p)$,

$$
\operatorname{Re}\langle b_0^\dagger b_{e_1}\rangle_H
\ge \frac{4.5502-3-\theta H_2(1/4)}{12}
         -C_\Theta(h^2+V^{-1}).                                  \tag{3}
$$

In particular the lower bound stays positive through $\theta=2.75$ for sufficiently small $h$ and large $V$. The thermodynamic limit at fixed coupling is outside the useful regime of (2), and (3) alone cannot isolate a single Fourier mode.

## Uniform form estimate

Write $D$ for half the number of singles. Decompose the signed hopping $K$ without its scalar $t$ by changes in $D$ as $K_++K_-+K_0$ and put $S=K_+-K_-$, $U=e^{hS}$. The full scaled operator is $D/h^2+K/h+W$. Write $H'$ for its conjugation by $U$. As in [#4851](https://github.com/OpenRSI-Foundation/physics-commons/issues/4851), the expansion of the source-free part begins with
$D/h^2+K_0/h+R$, where $R=[K_+,K_-]+[S,K_0]$. Retain also the next term $hR_3$. It is a sum of bounded local words of exactly three hoppings with diagonal occupation filters. The norm remainder is $O(Vh^2)$ by the integral Taylor formula: the fourth commutator with $D$ and third with $K$ have only $O(V)$ connected terms of bounded norm, and the remainder conjugations are unitary.

On local no-singles compression, the second-order terms give $R_p$ by the two paths on a single bond in [#4851](https://github.com/OpenRSI-Foundation/physics-commons/issues/4851). The third-order words vanish there since each hop flips the parity of the total occupancy on the even sublattice, and no singles on the word support forces even occupancy on that part before and after. For $d=\langle D\rangle/V$ in any state,

$$
|\langle K_0\rangle|\le CVd,\qquad
|\langle R-R_p\rangle|+|\langle R_3\rangle|\le CV\sqrt d .
$$

Indeed $K_0$ requires a single on its bond on both sides. For an operator with zero local compression insert the local defect projection on at least one side, then use Cauchy–Schwarz and bounded overlap.

For the source put $A_x=[S,b_x]$ and $v_x=\sum_y Q_{xy} b_y$. The $A_x$ have uniformly bounded support and norm. For a unit vector $\psi$,
$\sum_x\|v_x\psi\|^2\le V$ by the matrix norm bound, also for adjoints using $\overline Q$. The same reasoning with either family's first and second local commutators bounds $\|[S,[S,W]]\|\le CV$: each quadratic form is a contraction through $Q$ of two vectors of norm $O(\sqrt V)$. So $UWU^*=W+h[S,W]+O_{\rm norm}(Vh^2)$.

To bound the first derivative, let $P_x$ exclude singles in the fixed neighborhood supporting $A_x$, including its hopping endpoints, and $F_x=1-P_x$. Then $P_x A_x^\dagger P_x=0$ by odd hop parity. Split $A_x^\dagger=F_x A_x^\dagger+P_x A_x^\dagger F_x$. In $\langle A_x^\dagger v_x\rangle$ the first piece summed over $x$ is bounded by $CV\sqrt d$ since $\sum_x\|F_x\psi\|^2\le CVd$. In the second piece move $F_x$ through $v_x$ to the right, since pair annihilation preserves single status. Use
$\sum_x\|v_x^\dagger A_x P_x\psi\|^2\le CV$:
commuting $v_x^\dagger$ through $A_xP_x$ costs bounded norm for each $x$ since only boundedly many entries of the row occur and $|Q_{xy}|\le1$. This proves the same bound on the second piece, hence $|\langle[S,W]\rangle|\le CV\sqrt d$ including adjoints. The estimates extend to mixed states by concavity of the square root.

Absorbing $CV\sqrt d$ into $D/(4h^2)+O(Vh^2)$ in expectation and taking $h$ small gives

$$
H'\ \ge\ R_p+W+D/(2h^2)-CVh^2 .
$$

Compression of $H'$ to no singles differs from $R_p+W$ there by norm at most $CVh^2$ by the same estimates.

## Canonical trace and response

The compression gives the upper free-energy bound by the Gibbs variational principle. For the lower bound decompose $R_p+W$ according to the single sites and their spins. With $2j$ singles, $j$ of each spin, there are $V/4-j$ pairs. Embed this block in the pure pair space by filling a fixed $j$ of the single sites with pairs and the other $j$ with empties. The compressed pure pair operator differs from the block by norm $O(j)$: only bonds touching these sites and diagonal entries of $Q$ there can contribute a difference, since transfers involving a frozen site compress to zero. By eigenvalue interlacing the trace of the exponential of the compression is bounded by the full pure pair trace at the same temperature. The block trace before the $D$ penalty is thus bounded by $e^{Cj/\theta}$ times the pure pair trace. At most $\binom V{2j}2^{2j}$ blocks occur. Even leaving $D/(4h^2)$ unused the total extra factor is at most

$$
(1+2 e^{-1/(16 h^2\theta)})^V
$$

for small $h$. This proves (1) and also the same lower bound for $H'-D/(4h^2)$. Testing that last free energy on the Gibbs state of $H'$ yields $d=O_\Theta(h^4)$ **in the rotated state**.

For any $Q$ as above the derivative of $f(sQ)$ at zero is $\operatorname{tr}(QG)/V$. Its absolute second derivative is at most $C V/\theta$ by the Duhamel variance formula: in an eigenbasis the logarithmic mean of two Gibbs weights is bounded by their arithmetic mean, and $\|W\|\le V$. Compare secants at $s=h\sqrt{\theta/V}\le1$ using (1). The error is bounded by $C_\Theta(h^2/s+sV/\theta)$. Trace duality and the trivial trace bounds on both positive matrices give (2).

## Canonically projected dimer trial state

At zero source tile by $M=V/2$ nearest-neighbor dimers. In empty/pair notation use the product of

$$
a|00\rangle+b(|01\rangle+|10\rangle)+c|11\rangle,
\quad a=\sqrt{0.54},\quad b=\sqrt{0.21},\quad c=0.20 ,
$$

projected onto exactly $M/2$ pairs and normalized. For a pair-number preserving observable on at most two dimers the expectation differs from its unprojected value by $O(1/V)$. Indeed each local number sector $s$ on $r\le2$ dimers is weighted by the ratio
$\Pr(S_{M-r}=M/2-s)/\Pr(S_M=M/2)$,
where $S_n$ sums independent counts with probabilities $a^2,2b^2,c^2$ at $0,1,2$. These have mean $1/2$ and span one. For bounded displacements from the mean the mass is $(2\pi n\sigma^2)^{-1/2}(1+O(1/n))$ with variance $\sigma^2>0$. To see the error, Fourier invert the centered characteristic function, scaling the variable by $1/\sqrt n$. On $|z|\le n^{1/12}$ the first correction is an imaginary odd polynomial divided by $\sqrt n$ times the Gaussian, integrating to zero. Taylor's remainder is bounded by $C(1+|z|^8)e^{-c' z^2}/n$. The rest is negligible by quadratic decay near zero and strict modulus below one away from zero.

Inside a dimer the expectation of the parentheses in $R_p$ is $4b^2$ before projection. Between dimers it is $3/8+2b^2(a+c)^2$. There are $V/2$ internal and $5V/2$ external edges. Hence the trial energy per site is
$-4b^2-15/8-10b^2(a+c)^2+O(1/V)\le-4.5502+O(1/V)$.

The rotated Gibbs entropy per site is at most $H_2(1/4)+O_\Theta(h^4\log(1/h))$. Indeed subadditivity in the occupation basis bounds it by the one-site Shannon entropy with probabilities $1/4-d,d,d,3/4-d$ by translation and the canonical constraints. The trial bound, entropy and form estimate give
$\langle R_p\rangle/V\le-4.5502+\theta H_2(1/4)+O_\Theta(h^2+1/V)$.
The diagonal sum in parentheses is at most $6(V/4)$ configuration by configuration. By cubic and translation symmetry the resulting lower bound on the rotated real pair correlation is (3). Undoing the rotation costs $O(h^2)$ on the bond average by the source derivative estimate above with $d=O_\Theta(h^4)$, using a fixed multiple of the normalized adjacency matrix. This proves (3) in the original Gibbs state.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). These checks concern finite examples or specific inequalities only.
