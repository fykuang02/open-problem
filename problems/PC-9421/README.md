# Ballistic word fluctuations and the charged Rényi crossover in a phase-scattering chain

For [PC-9421](https://openrsi.foundation/openrsi-physics/commons/p/PC-009421/) I solve a particular interacting integrable circuit. A binary word of incident particles has a ballistic probability cost. Its **ordered adjacent pairs** give a second extensive contribution to the entanglement. This makes the fluctuation problem a two-state transfer even at noninteger Rényi index. I give the finite-time boundary correction as well as the Euler limit. Ordinary particle-transfer statistics alone fail to determine the answer.

[The space-time approach of Bertini et al.](https://arxiv.org/abs/2203.17264) motivates the slope test. [Foligno, Calabrese and Bertini](https://arxiv.org/pdf/2407.21786) study charged dual-unitary circuits and multiple regimes of growth. The particular gates below have a large set of extra propagating charges, so I compute their own spatial transfer explicitly. For context on the ballistic fluctuation and integrable quench problems see [charged moments from BFT](https://arxiv.org/abs/2602.12185) and [large-scale dynamics of integrable quenches](https://arxiv.org/abs/2609.09139). I do not apply a generic chaotic-circuit saturation assumption or import a numerical slope from a different Hamiltonian.

## The interacting example

Each cell in an infinite chain has two registers in order $L,R$. Each register is vacant or carries one particle of color $q\in\mathbb F_d$ for prime $d$. Its $U(1)$ charge is its occupation. A time step swaps neighboring registers, first across cell boundaries then within cells. On each swap of two occupied registers multiply by
$$
 \omega^{qq'},\qquad \omega=e^{2\pi i/d}.
$$
All other swaps have unit amplitude. Thus $R$ labels move one cell right per tick and $L$ labels one left. Arbitrary finite words of labels on one chirality give translating projectors and commuting local sums. Scattering factorizes. Three adjacent labels exchanged in either braid order acquire precisely the product of the same three pair phases. The gate is unitary also after spatial reshuffling since its nonzero entries implement a phased permutation in both directions.

This is an interaction between particles. A pair of incident uniform color superpositions scatters to a maximally entangled pair by Fourier orthogonality. Even restricting to a single nonzero color and the vacancy gives a phase on joint occupation that cannot be absorbed into one-particle phases. Propagation of the labels is particularly simple, with no velocity dressing. A nonlocal transformation removing scattering phases would also transform the interval bipartition. The result concerns this constant-speed, factorized scattering class, and does not establish a theory for XXZ or Rule 54.

Initially each cell $k$ has exactly one particle in
$$
 \sqrt{p_k}\,|0\rangle_L|+\rangle_R
 +\sqrt{1-p_k}\,|+\rangle_L|0\rangle_R ,
 \qquad |+\rangle=d^{-1/2}\sum_q|\mathrm{occupied},q\rangle.
$$
Here $|0\rangle$ written alone denotes the vacancy. The cells form a product. A diagonal trajectory measurement has independent bits $x_k$ with $\Pr(x_k=1)=p_k$, meaning the right register is occupied.

## Exact spatial transfer

Use cells $1,\ldots,\ell$ at integer time $t$, $w=2t$ and $m=\min(\ell,w)$. Reindex initial pairs by $i=k+t$ so their right and left ends are at $i$ and $i-w$. The split pairs form two ordered words
$$
 X=[1,m],\qquad Y=[\ell+w-m+1,\ell+w].
$$
Write their bits as $x_i$ with probability $p_{i-t}$ for 1. In $X$ we keep right ends and in $Y$ left ends. There are $\ell-m$ pairs wholly inside. If $w>\ell$, the intervening word $G=[\ell+1,w]$ lies wholly outside.

A right end $i$ crosses a left end $j$ exactly for $1\le j-i\le w$. All final phases commute in the label basis. Discard phases within either subsystem, since they act as local unitaries of that bipartition commuting with its charge. The exterior records each split bit in orthogonal vacancy and particle subspaces. Tracing it leaves separate blocks with weights $P(X)P(Y)$ and charges
$$
 Q=\ell-m+\sum_{i\in X}x_i+\sum_{i\in Y}(1-x_i).
$$
Within a split word $W$, the remaining phase matrix connects right particles $x_i=1$ to left particles $x_j=0$ with $i<j$. A bilinear phase on uniform colors, $\omega^{u^TMv}$, gives a uniform mixture of Fourier labels on the image of $M$ after tracing $v$. This follows by writing each fixed $v$ as a Fourier character of $u$. The rank is exactly
$$
 R(W)=\#\{i\colon x_i x_{i+1}\text{ is the two-letter word }10\}.
$$
Indeed the columns at successive runs of zeroes give prefix indicators of the preceding ones. Each distinct nonzero prefix adds one independent vector. For $Y$ use the transpose with the same rank. The two words have disjoint color variables.

For $w\le\ell$ this is the entire contraction. For $w>\ell$ an outside zero in $G$ adds the all-ones indicator on the occupied right ends of $X$. It increases rank precisely when the last bit $a$ of $X$ is 1. Dually a one in $G$ adds a dimension on $Y$ precisely when its first bit $b$ is 0. Multiple copies of a column add no further rank. Conditional on the outside word, the two new variables use disjoint sets of outside colors, hence are independent. All old Fourier coordinates stay uniform and independent of them by choosing a basis extending the original image. Empty or redundant coordinates may be represented by a deterministic zero.

Put $\delta_0$ for the point mass at zero on $\mathbb F_d$ and $U$ for the uniform law. Let $f_a=U$ for $a=1$ and $\delta_0$ otherwise, and $g_b=U$ for $b=0$ and $\delta_0$ otherwise. With $A=\Pr(G\text{ all zero}), B=\Pr(G\text{ all one})$, define
$$
 \nu_{ab}=A f_a\otimes\delta_0+B\delta_0\otimes g_b
 +(1-A-B)f_a\otimes g_b,\qquad E_{ab}=\sum_{u,v}\nu_{ab}(u,v)^n .
$$
For absent $G$ set $E_{ab}=1$. This mixture must be formed **before** taking the power. It accounts for every unsplit outside pair that can affect the interval. The remaining unsplit inside pairs contribute pure states.

For $n>0$, $z=e^{i\lambda}$, $h=d^{1-n}$, define
$$
 M=\begin{pmatrix}1&1\\h&1\end{pmatrix},
 \quad D_i^X=\operatorname{diag}\big((1-p_{i-t})^n,p_{i-t}^n z\big),
 \quad D_i^Y=\operatorname{diag}\big((1-p_{i-t})^n z,p_{i-t}^n\big).
$$
On each word let $T_W=D_1^W M D_2^W M\cdots M D_m^W$ with subscripts taken in that word's actual order and location. Then the entire charged moment is
$$
 \boxed{Z_n=z^{\ell-m}\,\mathbf1^T T_X E T_Y\mathbf1 .}\tag{1}
$$
At $t=0$ take $Z_n=z^\ell$. In particular the factor $h$ arises from each independent Fourier coordinate contributing $d$ equal probabilities $1/d$. This calculation uses positivity of the reduced density matrix and works for real indices without continuing a replica formula. The entropy follows at $z=1$ by the logarithm divided by $1-n$ or the derivative at one.

## Ballistic fluctuation principle

Project the initial Bernoulli streams to the points reached at speed $\pm1$ as above. A mesoscopic box of either split stream has local bit probabilities $\pi=(1-p,p)$ and local charge increment $c_b=b$ or $1-b$. Let $f_{ab}$ denote empirical frequencies of ordered neighboring bits, with equal left and right marginal $f_a$ up to boundary errors. For real counting field $\theta=\log z$ the action per pair is
$$
 \max_f\left\{
 -\sum_{ab} f_{ab}\log\frac{f_{ab}}{f_a\pi_b}
 +(n-1)\sum_b f_b\log\pi_b
 +(1-n)f_{10}\log d
 +\theta\sum_b f_b c_b\right\}.\tag{2}
$$
The first term is the large-deviation cost of the incident word with a minus sign. The next two weight its probability and the collision entropy. To check (2) directly set $K_{ab}=M_{ab}\pi_b^n e^{\theta c_b}$. For positive entries let $\Lambda,r$ be its Perron eigenvalue and right eigenvector. Subtracting the action from $\log\Lambda$ gives the nonnegative conditional relative entropy against $K_{ab}r_b/(\Lambda r_a)$, zero at its stationary frequencies. Thus no independent-particle entropy postulate is needed.

Integrate (2) over the two advected windows and add $(\ell-m)\theta$ in lattice units. The resulting $\log Z_n$ has subextensive error for piecewise smooth Euler profiles bounded away from 0 and 1. In boxes of length tending to infinity and negligible relative size, freezing the profile changes the log weights by little-o of the volume. Removing one transition per box costs a bounded log factor. $E$ also has bounded positive entries for fixed $n$. These observations prove the prescription. For complex fields (1) remains exact including zeros. Near zero field the same leading eigenvalue applies for homogeneous streams by spectral separation, with no branch prescription at distant eigenvalue crossings.

For constant $p$ put $a=(1-p)^n$, $b=p^n$. At zero field
$$
 \Lambda_n=\tfrac12\left(a+b+\sqrt{(a-b)^2+4ab d^{1-n}}\right),\qquad
 S_n=\frac{2\min(\ell,2t)}{1-n}\log\Lambda_n+O(1).
$$
For the von Neumann entropy the density multiplying $2m$ is $H_{\rm bin}(p)+p(1-p)\log d$, directly from the mean number of $10$ transitions. The extra two variables have joint entropy at most $2\log d$. The early slope can also be read at **one** isolated cut by contracting along space. Each added split trajectory contributes a factor $\pi_b^n$ and the traced Fourier sum contributes $d^{1-n}$ exactly on closing a run of ones. The boundary memory is just the preceding bit. Two added trajectories per tick therefore give the spatial transfer eigenvalue $\Lambda_n^2$ per edge, or slope $4\log\Lambda_n/(1-n)$ for two cuts as in (1). This is the space-time check for these gates. It does not assume a published slope for this specific initial state.

## What particle transfer knows

For the coherent color preparation the same formula has a trajectory interpretation at a cut. Weight each incident binary word by its probability to the power $n$, insert the charge counting factor and tilt its number of $10$ events by $d^{1-n}$. The Euler answer follows by multiplying over the two windows with a bounded correction for a real tilt. Knowing the scattering law and preparation is essential. Replace $|+\rangle$ by an occupied particle of definite color $q=0$. Every particle trajectory and all multi-time occupation statistics are unchanged, including transferred charge and its Euler fluctuations, because all Heisenberg occupation projectors are simply translated. Every scattering phase is now unity. Equation (1) holds with $h=1$ and $E_{ab}=1$. The von Neumann entropies differ by $2m p(1-p)\log d+O(1)$ for homogeneous density. Thus even within this one model a universal functional of the physical $U(1)$ transfer law alone is impossible. Additional conserved color information is outside that comparison.

## Reproduction

Run **python -I -B -X utf8 check.py** with NumPy. It evolves basis amplitudes by individual collisions for small inhomogeneous systems, traces the exterior and compares charge-block spectra through their moments at three counting fields and four indices. Tests include both sides of the crossover, an empty and a nonempty middle word, and the homogeneous transfer eigenvalue.
