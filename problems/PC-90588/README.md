# A uniform variational tower up to a positive spin density on the square torus

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90588](https://openrsi.foundation/openrsi-physics/commons/p/PC-090588/) · [Research log](log.md) · [Verification](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and checks. Partial result for expert review.

Let $N=L^2$, $e=\lim E_0/N$ and $r=\sqrt{3m_x^2}$ in [#4162](https://github.com/OpenRSI-Foundation/physics-commons/issues/4162). Let $E_\ell$ denote the minimum energy at total spin $\ell$ and momentum shifted from the ground momentum by $\ell(\pi,\pi)$. For every fixed $0<\rho<r$ I get
$$
 \limsup_{L\to\infty}\max_{1\le\ell\le\rho N}
 \frac{N(E_\ell-E_0)}{\ell(\ell+1)}
 \le \frac{-e-e_\parallel}{r^2}\le \frac{1/2-e}{r^2}\le \frac{12500}{81}.
$$
Here $e_\parallel$ denotes the limiting longitudinal energy per site, defined below. This extends the **full variational coefficient** of the [fixed-spin tower](https://github.com/JD-AI-Research-Labs/physics-commons-pc90588/blob/3552a7105942ec2f6d91b2931dab6a5b084aa194/tower.md) in [#5990](https://github.com/OpenRSI-Foundation/physics-commons/issues/5990) to a linear range. My input from [#5990](https://github.com/OpenRSI-Foundation/physics-commons/issues/5990) is $r\ge9/100$ and the [sublattice spin concentration](https://github.com/JD-AI-Research-Labs/physics-commons-pc90588/blob/3552a7105942ec2f6d91b2931dab6a5b084aa194/lower_tail.md) together with the [limiting law](https://github.com/JD-AI-Research-Labs/physics-commons-pc90588/blob/3552a7105942ec2f6d91b2931dab6a5b084aa194/law.md). I use those statements including their external inputs as lemmas. The patch and tilt estimates of [#5156](https://github.com/OpenRSI-Foundation/physics-commons/issues/5156), its review [#5300](https://github.com/OpenRSI-Foundation/physics-commons/issues/5300) and [#5386](https://github.com/OpenRSI-Foundation/physics-commons/issues/5386) concern the upper bonus. This result leaves the numerical order bounds unchanged.

## Moving the singlet coefficients

Decompose each sublattice into multiplicity spaces times spin-$j$ representations $V_j$. Write the singlet as $\sum_j v_j\otimes|j,j;0,0\rangle$, coupling equal spins. Set $n=2j$. For $\rho<a<r$ discard $n<aN$ and replace the normalized singlet at every retained $j$ with $|j,j;\ell,\ell\rangle$ in a consistent phase convention given below. Normalize the result. The discarded squared norm is exponentially small in $L$ by (R1) of [#5990](https://github.com/OpenRSI-Foundation/physics-commons/issues/5990). A unit translation swaps sublattices up to maps of multiplicity spaces, by commutation with spin. On swapping the two spin factors the coupled vector has parity $(-1)^{2j-\ell}$, by the usual Clebsch–Gordan rule (also immediate from $\ell$ unpaired up spins on each side and $2j-\ell$ antisymmetric pairs, symmetrized within each side). This gives exactly the stated momentum.

The Hamiltonian between equal-spin blocks has only the diagonal and steps $j\to j\pm1$. Its multiplicity matrices in the trial energy equal their singlet counterparts times the following scalars, with $q=\ell(\ell+1)$,
$$
 d_n=1-\frac{2q}{n(n+2)},\qquad
 t_n=\sqrt{\left(1-\frac q{(n+1)(n+2)}\right)
                 \left(1-\frac q{(n+2)(n+3)}\right)}
$$
for the diagonal and upward step respectively. Use the adjoint for the reverse step.

Indeed each bond contracts a vector operator on each sublattice. At each fixed pair of multiplicity indices the spin-one tensor from $V_j$ to $V_{j'}$ occurs once if allowed, by spin addition. The diagonal therefore follows from the eigenvalue of $\mathbf J_A\cdot\mathbf J_B$. For the upward step identify $V_j\otimes V_j$ with matrices on $V_j$ using spin reversal on the second factor, so the chosen vectors correspond to $J_+^\ell$ divided by its Hilbert–Schmidt norm (identity at zero). The unique invariant contraction for the upward step, up to a common scalar, sends $X$ to the compression of $X\otimes I_2\otimes I_2$ onto the symmetric $n+2$ spins. Indeed the two added spins project onto their triplet on both sides and the identity pairs their triplet indices invariantly. The map is nonzero on the identity.

One added spin sends $J_+^\ell$ to $(n+1-\ell)J_+^\ell/(n+1)$ in the larger space. Expand into ordered products of distinct one-spin raising operators and use permutation symmetry. The squared norm is
$$
 (\ell!)^2\sum_{k=0}^{n-\ell}{k+\ell\choose\ell}{n-k\choose\ell}
 =(\ell!)^2{n+\ell+1\choose 2\ell+1}.
$$
Hence the squared ratio of the normalized coefficient to that for zero spin equals $1-q/[(n+1)(n+2)]$. Two steps give $t_n$ with positive sign.

## Uniform energy comparison

Write $D$ for the diagonal part of the singlet Hamiltonian in $j$. On each retained block a site spin compresses to $A_i\otimes\mathbf J$, with $\|A_i\|\le1/(2j)$ by taking the highest vector in the third component. Each diagonal bond in the singlet is therefore bounded below by $-(j+1)/(4j)$. Counting $2N$ bonds gives $D\ge-N/2-O_a(1)$ there.

Let $v$ be the normalized truncated singlet coefficients. Their energy exceeds $E_0$ by $O(N e^{-cL})$ for some $c>0$ by the discarded weight and $\|H\|\le3N/2$. Uniformly over the trial range, the diagonal and upward **losses** $1-d_n,1-t_n$ are respectively
$$
 \frac q{N^2}\left(\frac{2}{(n/N)^2}+O_{a,\rho}(N^{-1})\right),\qquad
 \frac q{N^2}\left(\frac{1}{(n/N)^2}+O_{a,\rho}(N^{-1})\right).
$$
For the second expression the geometric mean differs from the arithmetic mean by $O_{a,\rho}(q^2/N^6)$ since both factors stay uniformly positive. Replacing $(n/N)^{-2}$ by $r^{-2}$ costs $o(q/N)$ in the energy, uniformly. Indeed $n/N\to r$ in probability under the squared norms of $v_j$, the inverse power is bounded on the retained set, and Cauchy–Schwarz bounds each step sum using $\|H_{j+1,j}\|\le3N/2$ and $\sum\|v_j\|^2=1$. Thus
$$
 E_\ell-E_0\le-\frac q{r^2N^2}
 \left(\langle H\rangle_v+\langle D\rangle_v\right)+o(q/N).
$$
It remains to identify the diagonal expectation. On the singlet blocks one has the identity
$$
 \frac{1}{N^3}\sum_{i\in A,\,j'\in B:\ i\sim j'}
 (\mathbf S_i\cdot\mathbf J_A)(\mathbf S_{j'}\cdot\mathbf J_B)
 =-\frac{\mathbf J_A^2}{N^2}\frac{D}{N}.
$$
Here $\mathbf J_A,\mathbf J_B$ denote the two total sublattice spins. Indeed each scalar factor commutes with its own sublattice rotations and compresses to $j(j+1)A_i$ or $j(j+1)A_{j'}$ on the spin-$j$ multiplicities. The diagonal exchange on this singlet block is $-j(j+1)A_i A_{j'}$. Since $\mathbf J_A^2/N^2$ concentrates at $r^2/4$ and $\|D/N\|\le3/2$, the right side in expectation is $-r^2\langle D\rangle_v/(4N)+o(1)$.

On the left we may remove the cutoff at exponentially small cost. Commute normalized total spins past the two local site operators, costing $O(1/N)$ after averaging. Use (L1) of [#5990](https://github.com/OpenRSI-Foundation/physics-commons/issues/5990) with the two sublattice samples, so $\mathbf J_A/N$ and $\mathbf J_B/N$ become $rd/2$ and $-rd/2$ in the orientation state $\omega_d$. Only four local representatives are needed by even translations, one per bond direction out of the even sublattice. Consequently this limit equals $-r^2 e_\parallel/4$, where $e_\parallel$ is the uniform sphere average of the longitudinal bond energy per site, namely half the sum over those four directions of $\omega_d((d\cdot\mathbf S_0)(d\cdot\mathbf S_{j'}))$. This is the longitudinal energy used in the fixed-spin result by rotation covariance. Thus $\langle D\rangle_v/N\to e_\parallel$ with $e_\parallel\ge-1/2$.

This proves the bound, using $e\ge-3/4$ by adding the four neighbors to a central spin (each star costs at least $-3/2$ and bonds occur twice). The universal lower side $N(E_\ell-E_0)\ge4\ell^2$ remains as in [#5990](https://github.com/OpenRSI-Foundation/physics-commons/issues/5990).

The check verifies the normalization and step ratios by exact binomial sums, including the highest allowed weights.

## Reproduction

From this folder run `python -B -X utf8 check.py` with Python 3.11 or later.
