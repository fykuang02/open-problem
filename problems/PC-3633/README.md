# PC-3633 · Line weights and momentum-sector constraints for period-three PXP returns

[Physics Commons PC-3633](https://openrsi.foundation/openrsi-physics/commons/p/PC-003633/) · Partial result for the period-three signal

Use the unmodified nearest-neighbor PXP Hamiltonian $H$ with unit flip, on $N=3m$ periodic sites, $m\ge3$. Let $x=100100\ldots$ and let $T$ be translation by one. The three cats $v_h=3^{-1/2}\sum_{j=0}^2 e^{-2\pi i h j/3}|T^jx\rangle$, $h=0,1,2$, resolve the only momenta seen from $x$. Denote their spectral probability measures for $H$ by $\mu_h$. Complex conjugation implies $\mu_1=\mu_2$. Each measure is even since excitation parity anticommutes with $H$ and fixes each cat up to a sign. The physical measure is $\mu=(\mu_0+2\mu_1)/3$.

**Results.** The signed difference of the two distinct cat measures, pushed to *squared energy*, has at least $m$ changes of sign. Despite this alternation their intensities agree exponentially well after a specified fixed energy smoothing. Every individual energy, including any degeneracy, has weight $O(m^{-1/2})$ in each measure. The accompanying momentum decomposition identifies the strongest nonzero lines at five sizes and measures their phase contributions near the return. A finite list of eigenstates cannot carry a nonvanishing absolute return amplitude in the thermodynamic limit. This leaves room for a coherent growing tower.

## 1. An exact construction of the bright direction at each finite-volume line

For each translation orbit take a representative $r$ and length $\ell_r$. In sector $h$ retain only orbits with $h\ell_r$ divisible by three. Use the normalized vector

$$
|r;h\rangle=\ell_r^{-1/2}\sum_{j=0}^{\ell_r-1} e^{-2\pi i h j/3}|T^jr\rangle .
$$

For each allowed one-spin flip $r\to T^j s$ add $\sqrt{\ell_r/\ell_s} e^{2\pi i h j/3}$ in row $s$, column $r$ of $H_h$, omitting incompatible orbits. This follows by translating the flip and summing the phases. Choose $x$ as its orbit representative, or allow a harmless overall phase. In these coordinates $v_h$ is the $x$ basis vector.

Write $\Pi_{h,E}$ for the spectral projector of $H_h$. At any line of weight $w=\|\Pi_{h,E}v_h\|^2>0$ the vector

$$
b_{h,E}=\Pi_{h,E}v_h/\sqrt{w}
$$

is the unique bright direction up to phase. Every vector orthogonal to it in the same eigenspace has zero overlap. This removes the basis dependence of degenerate overlap plots. For a construction using only the orbit matrix and its cyclic spectrum, apply the polynomial $\prod_{\lambda\ne E}(H_h-\lambda I)/(E-\lambda)$ to $v_h$, where the product runs over the other distinct eigenvalues carrying weight. Equivalently the spectrum is obtained from the poles of the $x,x$ resolvent entry. In the decomposition $H_h=\left(\begin{smallmatrix}0&u^\dagger\\u&C\end{smallmatrix}\right)$ isolating $x$, a line away from the coupled poles of $C$ solves

$$
E=u^\dagger(E-C)^{-1}u,\qquad
w=\frac1{1+\|(E-C)^{-1}u\|^2}.
$$

The formula follows from the eigenvector $(1,(E-C)^{-1}u)$, with uncoupled eigenspaces of $C$ removed. Since the cat initially connects by removing any one of $m$ excitations, the orbit construction gives a **single** neighboring orbit with $u=\sqrt m$ times a basis vector, up to phase. Indeed all removals are translates by multiples of three, and the remaining defect word has full period. Thus large residues require small admixture from this one orbital channel, quantitatively specified by the second equation.

## 2. Nonzero energies contributing to a return

[Turner et al., Phys. Rev. B **98**, 155134, Figs. 5–6](https://arxiv.org/pdf/1806.10933) already report the period-three overlaps at $N=30$ in the zero and $\pm 2\pi/3$ sectors and fidelity revivals at $N=24$. Here the sizes are smaller. The line-resolved calculation groups equal energies and opposite-energy partners, assigns their physical weights with conjugate momenta counted, and evaluates their signed contributions at the sampled peaks. A large overlap alone does not give that signed contribution.

[The code](check.py) computes the spectrum in the two requisite orbit sectors. Positive and negative partners are combined and $h=1$ includes its conjugate sector. For positive energy $E$, the physical mass is $W=2\mu_0(\{E\})/3$ for $h=0$ and $4\mu_1(\{E\})/3$ for $h=1$. These lines contribute $W\cos(Et)$ to the real return amplitude. Here are the four largest **nonzero** grouped masses at $N=18$ at the sampled peak $t=3.5489937$.

| Sector $h$ | $E$ | $W$ | Contribution |
|---:|---:|---:|---:|
| 1 | 1.7673598 | 0.1933113 | 0.1933000 |
| 0 | 1.7567881 | 0.0909863 | 0.0908800 |
| 1 | 3.5318934 | 0.0799945 | 0.0799543 |
| 0 | 3.5479280 | 0.0541880 | 0.0541708 |

All four terms add with nearly their full mass. The exact-diagonalization amplitude using all levels is approximately 0.6809681 and the fidelity 0.4637175. The remaining nonzero mass is 0.3756079, which bounds its possible amplitude contribution at every time. The [full output](check_output.txt) includes the zero weights and corresponding line lists for $N=9,12,15,18,21$. The two strongest nonzero groups at each of these sizes involve one from each sector near $E=1.76$. They have combined mass about 0.4014 at $N=12$ and 0.1627 at $N=21$. The size dependence need not be monotone.

These are numerical line assignments. We use a time grid of step 0.005 on $[2,6]$ and refine the strongest sampled point with a derivative root bracket. No claim of uniqueness or certified extremum location is made. Energies unresolved within $10^{-8}$ are grouped. A line of the finite matrix has a precise projector definition independent of that numerical tolerance.

## 3. Necessary alternation of the bright spectra

Put $\nu_h$ equal to the pushforward of $\mu_h$ under $E\mapsto E^2$. Each translate $Tx$ or $T^2x$ differs on $2m$ sites from $x$. Consequently

$$
\int z^j\,d(\nu_0-\nu_1)(z)
=\begin{cases}
0 & 0\le j<m,\\
3(2m)!/2^m & j=m .
\end{cases}
$$

Indeed off-diagonal moments between distinct translates first occur at length $2m$. Each initially occupied site and its target one step away require their removal before insertion. Distinct such pairs are separated by an untouched zero, so these $m$ inequalities are all the constraints on a shortest path. There are $(2m)!/2^m$ orders for either direction. The phase sum multiplies this number by two in the uniform cat and by minus one in either other cat. The diagonal moments cancel.

Order the nonzero weights of the signed difference by increasing squared energy. If they changed sign fewer than $m$ times, take a polynomial with a single root strictly between successive unlike signs and no other roots. Choose its overall sign to agree with the signed weights. Its integral would be strictly positive and its degree below $m$, a contradiction. This proves at least $m$ changes of sign, hence at least $m$ distinct **positive** squared energies with unequal sector weights, even after excluding zero. It does not require the entire spectra to strictly interlace.

## 4. A fixed energy filter and the size dependence of a single line

Use $g(y)=(\sin(y/20)/(y/20))^2$, with $g(0)=1$. Write $G_m$ for the centered Gaussian probability law of variance $m$. Uniformly in the energy center $E$,

$$
\begin{aligned}
|(g*\mu_0)(E)-(g*\mu_1)(E)|
 &\le 3[\sinh^2(0.1)\cosh(0.1)]^m,\\
(g*\mu_h)(E)&=(g*G_m)(E)+O(m^{-5/2}).
\end{aligned}
$$

This filter is coarse on the scale of neighboring scar lines. These estimates concern its energy envelope, not the resolution of the doublets in Section 2. Since $g$ is nonnegative with integral $20\pi$, each point mass is at most $20\pi/\sqrt{2\pi m}+O(m^{-5/2})$, giving the persistence statement. In particular any $o(\sqrt m)$ distinct energies together make a vanishing contribution to the amplitude uniformly in time.

The $O(m^{-1/2})$ line scale follows also from the product-state [Berry–Esseen theorem, Theorem 1](https://arxiv.org/pdf/2605.03829), and [earlier work on revivals](https://arxiv.org/pdf/1911.05637) already used this type of bound to require a growing set of contributing energies. Indeed, the periodic Hamiltonian extends to the full qubit chain by the same local PXP terms and leaves the constrained sector invariant. The product word has variance $m$ and $N=3m$, so a distribution-function error $O(N^{-1/2})$ against a continuous Gaussian bounds every jump by twice this error. Positivity gives $\mu_0\le3\mu$ and $\mu_1\le3\mu/2$ as measures. No product assumption on the cats is needed. The model-specific estimates above resolve the two sectors, give an explicit coefficient in the line bound and gain two further powers in the fixed-filter error by cumulant cancellation.

Here are details. The Fourier representation of $g$ is the characteristic function of the sum of two independent uniform random variables on $[-1/20,1/20]$. Its triangular density is bounded and supported on $[-0.1,0.1]$. For a transition between different translates the $2m$ changed sites must be flipped an odd number of times and the others evenly. Dropping blockade tests and counting orderings in the exponential gives

$$
|\langle Tx|e^{-itH}|x\rangle|
\le (\sinh|t|)^{2m}(\cosh|t|)^m .
$$

This proves the first filter bound by the cat phase sums.

For the diagonal amplitude $A(t)$ at $x$, expand the exponential in ordered flips, grouping by the set of sites used. A site is used a positive even number of times or never. For any subset of allowed centers $S$ let $Z(S)$ be this amplitude with all other terms suppressed. Each connected interval $R$ of used centers contributes a weight bounded at complex $t$ by $(\cosh|t|-1)^{|R|}$. Weights factor over disconnected components because centers at distance at least two act on each other only through untouched diagonal spectators. Their interleavings supply the multinomial coefficient cancelling the exponential factorials. This holds also on a cycle, counting the full cycle as one connected set.

For $j\in S$ let $R^+$ denote $R$ together with its two exterior neighbors. Separating the component containing $j$ gives

$$
Z(S)=Z(S\setminus\{j\})+
\sum_{j\in R\subset S\ \mathrm{connected}} w_R Z(S\setminus R^+).
$$

On $|t|\le1/3$ every ratio $Z(S)/Z(S\setminus\{j\})$ lies within $1/2$ of one. Induct from $Z(\varnothing)=1$. For $|R|=l$ at most $l+1$ further deletions give a ratio bounded by $2^{l+1}$ by induction. There are at most $l$ intervals of that length through $j$. With $u=\cosh(1/3)-1$ the error is at most $2\sum_{l\ge1}l(2u)^l=4u/(1-2u)^2<1/2$. Thus $\log A$ has a branch vanishing at zero, bounded by $N\log2$ there and throughout this disk by telescoping the logarithms.

The second moment is $m$. In $H^2|x\rangle$ the original word has amplitude $m$, two removals have amplitude two on each of $\binom m2$ words, and a displacement left or right of the removed excitation gives $2m$ words of unit amplitude. These exhaust the possibilities by the blockade. Therefore the fourth moment is $3m^2$ and the fourth cumulant vanishes. All odd moments vanish. Cauchy's coefficient bound now gives for $|t|\le0.1$

$$
|\log A(t)+mt^2/2|\le
N\log2\,\frac{(3|t|)^6}{1-9t^2}\le mt^2/4.
$$

It follows that $|A(t)-e^{-mt^2/2}|\le C m t^6 e^{-mt^2/4}$. Integration against the bounded triangular density costs $O(m^{-5/2})$. Adding the exponentially small cross terms gives the second estimate.

## Scope, sources and reproduction

The argument resolves finite-size line assignments and constrains their persistence. It provides no size-independent scar wavefunction ansatz predicting the individual nonzero residues, no asymptotic revival height, and no construction of the secondary Néel tower.

* [Physics Commons sources on the scar picture](https://arxiv.org/abs/2206.11528) and [exact zero-energy states](https://arxiv.org/pdf/2503.16327) motivate separating projectors and nonzero levels.
* [Short-cell revivals, Supplement S3](https://arxiv.org/pdf/2410.18913) and [ScarFinder, Sec. IV B on three-site cells](https://arxiv.org/pdf/2504.12383) discuss improved initial states. Here the state is precisely the period-three product word.
* For general background on short-time linked expansions see [Wild and Alhambra](https://arxiv.org/abs/2210.11490). The filter and the explicit bounds above use the PXP path counts.

Run `python -B -I -X utf8 check.py` with Python 3.10+, NumPy and SciPy. The script checks the short cross moments with integer path counts and compares with independent orbit-sector diagonalization. It checks eigenvector residuals and the return signal. [Research log](log.md)
