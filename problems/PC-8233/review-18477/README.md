# PC-8233 · Checking the moving cut at the two gates of Figure 4

[Original proof and numerical example](https://github.com/fykuang02/PC-8233/tree/8788b684ef94dae0cbf0c5fa5ab9276602882f9b) · [Submission #6576](https://github.com/OpenRSI-Foundation/physics-commons/issues/6576) · [Review #18477](https://github.com/OpenRSI-Foundation/physics-commons/issues/18477)

Xiao Huang pointed out that the original check chose two generic noncommuting rotations. The [new calculation](check.py) starts from the two-site unitary of M. T. Tan and T. Prosen, [arXiv:2603.19363v1](https://arxiv.org/html/2603.19363v1), and checks both angle choices in Figure 4. The original proof remains angle-independent.

## From the gate to the moving cut

Use the paper's Eqs. (3), (4), (6) and (24), with $X,Y,Z$ the Pauli matrices. Write $a=e^{i\psi}\cos\theta$, $b=e^{i\phi}\sin\theta$. The gate is

$$
U=e^{-i[\pi(X\otimes X+Y\otimes Y)/4+J Z\otimes Z]}
\left(\begin{pmatrix}a&b\\-\bar b&\bar a\end{pmatrix}\otimes I\right),
$$

$$
J=11\pi/160,\quad \psi=(1+\sqrt5)\pi/4,\quad
\phi=(1+\sqrt2)\pi/2,\quad \theta\in\{21\pi/80,39\pi/80\}.
$$

The second on-site factor can be any diagonal phase rotation since the output bit operators are $I,Z$. The script also checks the choice $e^{i\pi Z/7}$ against $I$. It projects $U^\dagger(\sigma^\beta\otimes\sigma^\alpha)U$ onto $\sigma^a\otimes\sigma^b$ with the trace divided by four as in Eq. (11), reconstructs all six operators, and checks orthogonality. Applying the two Hadamard changes of bit basis yields the rotations $R_+,R_-$ of Eq. (20). The off-diagonal sign blocks vanish and both determinants are one to numerical precision.

Use $N=L/2$, initial operator $X$ and time $t$ in single layers. After each collision the last bit moves to the first position. The retained block consists of the first and last $h$ bits and the qutrit, so $\ell_A=2h$. At $N=11$ the script evolves all coefficients twice, directly in the Pauli basis by Eq. (13) and by the sign update of Eq. (21). It compares the amplitudes after a basis change at every layer from 0 to 90. The rank checks at $h=2$ include complete turns and all three positions of an incomplete turn relative to the exterior.

## Summing over the exterior at L = 50

At $t=mN$ the coefficient for fixed labels is $2^{-N/2}(CBD)^m e_x$, where $C,D$ are the two retained products and $B$ the intervening exterior product. To form the reduced matrix, the two amplitudes in an outer product must share the same exterior labels. Since each label is uniformly summed and the exterior product repeats on every turn, the required moment is

$$
\mathbb E[B^{\otimes 2m}]
=\left(\frac{R_+^{\otimes 2m}+R_-^{\otimes 2m}}{2}\right)^{N-2h}.
$$

Regroup its row and column indices into pairs, one pair per copy of $B$. Splitting the copies into two groups of $m$ gives the Gram matrix of the products of $m$ entries of $B$. For one turn, the retained coefficients multiplying $B_{jk}$ are $C_{ij}(De_x)_k$. For two turns they are $C_{ij}(DC)_{kl}(De_x)_n$ multiplying $B_{jk}B_{ln}$. Each retained amplitude carries the remaining normalization $2^{-h}$. The script checks the entire resulting reduced matrix against direct enumeration at $N=11$ for $h=1,2,3$ and $m=1,2$, then uses the moment formula at $N=25$. This sums the exterior without sampling.

For example, these are the entropies in nats at the paper's $L=50$ and $\ell_A=4$. Times are actual layer counts before the plotting offset.

| $\theta$ | $t$ | Numerical rank | Proof bound $d_m$ | Entropy |
|---|---:|---:|---:|---:|
| $21\pi/80$ | 25 | 9 | 10 | 1.9455629 |
| $21\pi/80$ | 50 | 35 | 35 | 3.1225756 |
| $39\pi/80$ | 25 | 9 | 10 | 1.0285588 |
| $39\pi/80$ | 50 | 35 | 35 | 0.8820133 |

## Reproduction

Run **python -I -B -X utf8 check.py** in this directory with NumPy. The [recorded output](output.txt) used CPython 3.14.0 and NumPy 2.4.3. A second run with one BLAS thread gave the same printed values. Matrix comparisons use maximum entrywise error below $2\cdot10^{-11}$. Numerical rank counts reduced eigenvalues above $10^{-12}$. The entropy sum keeps eigenvalues above $10^{-15}$. Small eigenvalues and ranks near the cutoff can depend on rounding. The printed bounds use the case split in the proof, including the early rank-three refinement.

This checks two complete turns at the figure's size, with more times at a smaller size. It establishes neither exact numerical ranks nor a matching lower bound, a growth law or a saturation value. The analytic upper bound in the original proof does not use these thresholds.

The supplement and its script were prepared with OpenAI Codex (GPT-6) and checked by the runs described above.
