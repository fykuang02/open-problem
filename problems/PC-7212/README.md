# PC-7212 · A connected correlation across a driven chiral chain with extensive excitation

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007212/) · Partial theoretical result · [Research record](log.md)

**Prediction.** In a lossless one-way network of $N=2M$ driven two-level emitters, a specific reordering of the detunings gives an exactly solvable steady state at mean excitation number $\bar n=Mp$. For $M=2k+1$ its transverse spin cumulant across the chain is

$$
 \boxed{\ \operatorname{cum}\big(Y_1,\ X_2-X_3,\ X_4-X_5,\ \ldots,\
           X_{2M-2}-X_{2M-1},\ Y_{2M}\big)
       =(-1)^{k+1}p^{3k+1}.\ }                                      \tag{1}
$$

Each difference is a single random variable made from two simultaneous outcomes. This is a connected observable of order $M+1$, **not** a claim about an order-$2M$ cumulant. In the bulk the connected third moment on triples of consecutive emitters remains nonzero at fixed $p>1/2$ while the number of such triples grows linearly. Independent tests below give a spin separability bound and a sufficient criterion for genuine $N$-partite entanglement.

For example, $N=42$ and $p=0.9$ give $\bar n=18.9$, the order-22 cumulant $-0.03815$, and a local connected third moment $0.15274$. These are ideal predictions. The steady state is dark at the common output, so the tests require addressable spin measurements or additional readout ports. No experimental realization is claimed.

## 1. Preparation from known dark states

I use the detuning permutation method of [Pichler et al., Eqs. 17–18 and 29–30](https://arxiv.org/pdf/1411.2963). The dark states and permutation construction are prior work. I specialize them so that all required transformations are on disjoint bonds and derive the connected observables and quantitative certification tests.

Let $|0\rangle$ be the ground state, $Z|0\rangle=|0\rangle$, and $s_j=|0\rangle\langle1|_j$. Take identical coupling entirely into the forward guide, negligible delay, resonant drive in a common phase convention, and no other decay or dephasing. With $\hbar=1$, set

$$
 \dot\rho=-i[H,\rho]+\Gamma\,\mathcal D[\textstyle\sum_j s_j]\rho,\qquad
 \mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2,
$$

$$
 H=\sum_j(\Omega X_j-\delta_j s_j^\dagger s_j)
 -\frac{i\Gamma}{2}\sum_{j>l}(s_j^\dagger s_l-s_l^\dagger s_j).
$$

Here $\Gamma$ is the single-emitter guided population decay rate and $\Omega>0$. Start with a list of $M$ copies of $(-\Gamma/2,+\Gamma/2)$. **For the actual device** exchange entries $2j$ and $2j+1$ for every $1\le j<M$. Thus the eight-site list in units of $\Gamma/2$ is $(-,-,+,-,+,-,+,+)$. No coherent two-qubit gates are needed for preparation in the model.

To see the state, first use the unpermuted list. Put $|S\rangle=(|01\rangle-|10\rangle)/\sqrt2$. One pair is dark in

$$
 |D\rangle=\frac{|00\rangle+\alpha |S\rangle}{\sqrt{1+|\alpha|^2}},
 \qquad \alpha=\frac{-\sqrt2\Omega}{-\Gamma/2+i\Gamma/2},
 \qquad p=\frac{|\alpha|^2}{1+|\alpha|^2}
          =\frac{4\Omega^2}{\Gamma^2+4\Omega^2}.
$$

The drive on the vacuum and the detuning plus exchange acting on the singlet cancel in the symmetric one-excitation state. The pair lowering sum annihilates $|D\rangle$, so exchange between complete dimers vanishes on the product. For the permutation introduce the swap $P_{bc}$ and

$$
 U_{bc}=(I+iP_{bc})/\sqrt2,\qquad
 U=\prod_{j=1}^{M-1} U_{2j,2j+1},\qquad
 |\Psi\rangle=U|D\rangle^{\otimes M}.
$$

To check the sign, on a bond to be exchanged, in the order $|10\rangle,|01\rangle$, the detuning and directed exchange matrix is $-\Gamma(Z+Y)/2$ in the two-dimensional subspace. Conjugation by $(I+iX)/\sqrt2$ gives $\Gamma(Z-Y)/2$. Every coupling to the exterior sees only the sum of the two lowering or raising operators. It follows that the jump and uniform drive are unchanged, and the Hamiltonian is transformed to the desired list. The pure state is stationary. The ideal cascaded relaxation to the dimer state is discussed in the cited work, and the unitary equivalence carries it to this ordering. There is no assumption here of a size-independent preparation time.

All swaps conserve total excitation number. It has a binomial distribution with parameters $(M,p)$ even after the permutation. At $p=0.9$, $\Omega=1.5\Gamma$ and the mean density is 0.45 excitations per site. For spin readout I rotate the transverse axes by a common phase so the singlet coefficient in $|D\rangle$ is real and positive. This is equivalent to applying the same number phase on every qubit, which commutes with $U$. The $X,Y$ in the remaining sections refer to this frame.

## 2. Why the long cumulant survives

Write $A,B$ for the vectors of Pauli operators of one original dimer, in site order. Define $s=\sqrt{2p(1-p)}$ and $z=1-p$. Its one-site Bloch vectors and ordered covariance matrix are

$$
 a=(-s,0,z)^t,\qquad b=(s,0,z)^t,\qquad
 D=\langle (A-a)(B-b)^t\rangle
   =\begin{pmatrix}
       -p+s^2&0&-sp\\
       0&-p&0\\
       sp&0&-p^2
     \end{pmatrix}.                                                 \tag{2}
$$

For a gate between $B$ and the first spin $C$ of the next dimer the two output vectors, pulled back to the product state, are

$$
 B'=(B+C+B\times C)/2,\qquad C'=(B+C-B\times C)/2 .                 \tag{3}
$$

This follows from $P=(I+B\cdot C)/2$ and the Pauli commutator. Thus $X_{2j}-X_{2j+1}$ pulls back to $B_y C_z-B_z C_y$. In the order $Y,Z$ the corresponding bilinear matrix and the restricted covariance are

$$
 K=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 D_0=\operatorname{diag}(-p,-p^2).
$$

For any two endpoints in these axes with coordinate columns $u,v$, the cumulant equals

$$
 u^t D_0(KD_0)^{M-1}v.                                             \tag{4}
$$

Here is a direct connected-moment argument. Expand the internal differences multilinearly. In each term a dimer contributes at most one selected operator at each end, and all selected single-site operators commute. In a product of moments indexed by a partition of the observed variables, expand each two-end dimer moment into its product of means plus its covariance. A chosen covariance joins two adjacent variables and is possible only when they belong to the same partition block. Summing the cumulant weights $(-1)^{b-1}(b-1)!$ over partitions with $b$ blocks respecting those joins gives zero unless the joins connect the entire path. Indeed it is the cumulant of a list of constant ones indexed by the connected components, equal to one only for a single component. Every edge is therefore required. The surviving covariances contract to (4).

Since $(K D_0)^2=-p^3 I$, odd $M$ gives (1), and for $M=2k$ replace the right endpoint $Y$ by $Z$ to obtain $(-1)^{k+1}p^{3k}$. The unpermuted product gives zero for $M>1$, because each internal difference then contributes only terms linear in either spin, leaving a missing join.

At fixed $p<1$ the magnitude decays exponentially with $M$. For $p=1-\lambda/M$ at fixed $\lambda>0$ it tends to $e^{-3\lambda/2}$, at the cost of a drive increasing as $\Gamma\sqrt{M/\lambda}/2$. The scaling refers to unnormalized differences. Using differences divided by two introduces $2^{1-M}$. A nonvanishing expectation alone does not imply a low sample cost. High-order cumulants involve subtracting products of empirical moments.

## 3. Intensive third-order tests

For $1\le j<M$, consider the consecutive output sites $(2j-1,2j,2j+1)$ and let $w_1=1$ and $w_j=1/2$ for $j\ge2$. Their connected $X$ moment is

$$
 \kappa_{xxx}(j)=w_j\,s\,p(2p-1).                                   \tag{5}
$$

In fact both outgoing $X$ means in (3) vanish, and $B'_x C'_x=B_x C_x$. The mean of $C_x$ before the gate is $-s$. At the edge the remaining covariance is $D_{xx}$. For $j>1$ the preceding gate mixes $A$ with a spectator from the preceding dimer whose mean is $b$. By (3) its effect on the covariance with $B$ is the left multiplication $D'=(I-[b]_\times)D/2$, where $[b]_\times v=b\times v$. This halves $D_{xx}$. Gates further away have no effect. Thus even the simple sum of the $M-1$ connected third moments is $Msp(2p-1)/2$ for $M\ge2$. This cubic cumulant vanishes in the saturation limit $p\to1$, so the next test is useful near saturation.

For the same triple write $\chi_j$ for the mean Pauli scalar spin chirality and $\chi_j^{\rm conn}$ for its connected part. Use orientation in increasing site order and the convention

$$
 \chi_j=\langle A'\cdot(B'\times C')\rangle,\qquad
 \chi_j^{\rm conn}=\sum_{\alpha\beta\delta}
   \epsilon_{\alpha\beta\delta}\,
   \operatorname{cum}(A'_\alpha,B'_\beta,C'_\delta),
$$

where $A'=A$ at the edge. Then

$$
 \chi_1=4p-p^2,\qquad \chi_{j>1}=3p^2/2,\qquad
 \chi_j^{\rm conn}=w_j p^2[3-8(1-p)^2].                              \tag{6}
$$

For the raw result, under the gate the cross product pulls back to $C-B$ since the difference pulled back to the cross product and the square of the gate is a swap up to phase. The first value is $a\cdot a-\langle A\cdot B\rangle=1-p^2-(1-4p)$. For interior triples replace $A$ by $(b+A-b\times A)/2$ inside this average. The cross term vanishes by the zero entries in (2), giving the stated value.

For the connected result subtract the means in all three factors. Averaging the centered cross product over $C$ leaves a term linear in $B-b$ with matrix

$$
 L=(z^2-1)I+(b-a)a^t/2-ab^t .
$$

To see this, write $b'=(b+a+b\times a)/2$, $c'=(b+a-b\times a)/2$. For a fluctuation $v$ of $B$, the linear part of the centered cross product is
$-v-(v+v\times a)\times c'/2-b'\times(v-v\times a)/2$.
Expanding gives $Lv$. The remaining contraction is $\operatorname{tr}(DL^t)$ at the edge and $\operatorname{tr}(D'L^t)$ inside. Inserting (2) gives (6).

**What each test rules out.** A Gaussian closure of the transverse variables has zero third cumulant. More operationally, suppose each frozen qubit is mapped isometrically from its ground and excited states to the zero- and one-photon states of a separate optical or microwave mode. Then the restriction of $a_{\rm mode}+a_{\rm mode}^\dagger$ is $X$. Each monomial in the distinct-site moments uses a mode at most once. Thus (5) is exactly a connected homodyne moment, impossible for any jointly Gaussian state of those output modes. Equal independent pure-loss efficiencies $\eta$ multiply it by $\eta^{3/2}$. For (1) the factor is $\eta^{(M+1)/2}$ with the analogous orthogonal quadrature for $Y$. This statement does not model a continuously monitored through field.

A non-Gaussian classical distribution can have a third cumulant. A separate bound uses the **raw** $\chi_j$. For a mixture of product spins or a model of random local Bloch vectors of lengths at most one with conditionally independent readouts, $|\chi_j|\le1$ by the scalar triple-product inequality. In the bulk this is violated for $p>\sqrt{2/3}$. Even mixtures separable across variable one-versus-two splits satisfy $|\chi_j|\le2$. For any such product choose the isolated spin's mean along $Z$ by a common rotation, then use $\|X\otimes Y-Y\otimes X\|=2$. At the first triple $p>2-\sqrt2$ therefore witnesses genuine three-party entanglement. Scalar chirality as a witness is established in [the measurement literature](https://arxiv.org/abs/2306.14804). Here the predicted values use Pauli matrices rather than angular momentum operators. These inequalities do not exclude arbitrary classical computational simulations of the spin dynamics.

**Sample cost of a bulk test.** Use triples $j=2,5,8,\ldots$ through $M-1$. In the target their pulled-back operators touch disjoint sets of dimers $(j-1,j,j+1)$, giving $B=\lfloor M/3\rfloor$ independent samples per preparation when $M\ge3$. Choose a permutation of $X,Y,Z$ independently and uniformly on each triple and score six times its sign times the product of outcomes. This bounded score has expectation $\chi_j$. Under any fully separable spin null, conditional on a product component and with independent setting choices the outcomes on disjoint triples are independent and each conditional mean is at most one. Thus the one-sided Hoeffding upper bound for a mean exceeding $1+\delta$ under that null is $\exp[-n B\delta^2/72]$ for $n$ independent preparations, even for mixtures with correlated hidden Bloch vectors. For the ideal target with $\chi_j=1+2\delta$ the same expression bounds a miss. At $N=42,p=0.9$, threshold 1.1075 and 2667 preparations suffice for each bound to be at most 0.05 with ideal measurements. Independent per-site visibility $v$ multiplying each Pauli mean reduces the bulk prediction to $1.215v^3$. It must have $v>0.93715$ to exceed one, and the preceding shot count then needs updating for the reduced margin.

**A complementary Bell test.** To test a local hidden-variable model without a Bloch-vector length condition, group the first $N-1$ sites together. Use observables $A_0=\prod_{i<N}X_i$, $A_1=\prod_{i<N}Y_i$ and $B_{0,1}=(X_N\pm Y_N)/\sqrt2$. The magnitude of the CHSH expression $\langle A_0(B_0+B_1)+A_1(B_0-B_1)\rangle$ is $2\sqrt2\,p^M$. Indeed both full Pauli products commute with $U$ and have expectation $(-p)^M$. This beats the bound two for $p^M>1/\sqrt2$, for example 2.290 at $N=42,p=0.99$. Validating Bell locality would require independent choices and control of communication and detection loopholes. This test also works on unpermuted dimers and cannot by itself certify entanglement depth or the effect of the chiral permutation.

## 4. A genuine whole-chain test with at most four-site observables

To avoid inferring entanglement depth from a cumulant, let $Q_j$ project the original sites $(2j-1,2j)$ onto $|D\rangle$, acting as identity elsewhere. Measure

$$
 \epsilon=\sum_{j=1}^M \big[1-\langle U Q_j U^\dagger\rangle\big].
$$

Each conjugated projector acts on at most four consecutive spins and can be estimated by Pauli measurements. For an arbitrary prepared mixed state a sufficient condition for genuine $N$-party entanglement is

$$
 \boxed{\quad \epsilon < \frac{1-\sqrt{1-p^2/4}}{2} .\quad}          \tag{7}
$$

The projectors commute and their product is the target projector, so the target fidelity is at least $1-\epsilon$. To prove the other half, take any bipartition, call the side containing site 1 the left party, and locate the first physical site in the other party. If this site is either member of gate $(2j,2j+1)$, undo the preceding gate if present. It lies entirely within the left party. In this argument the undoing is a mathematical choice of local measurement basis for the cut. Now measure $Y$ on site $2j-1$ and on that first opposite site. The former mean is zero and the target correlation is $-p/2$, by (2)–(3) and the absence of correlations of $A_y$ with $B_x,B_z$. If the first opposite site is the final endpoint instead, undo the preceding gate on the left party when present. The corresponding correlation with the partner is $-p$.

Thus for every cut a local measurement has joint probabilities $P_{uv}=(1+\beta v+tuv)/4$ for signs $u,v$, where $|t|\ge p/2$. A pure product across the cut gives independent distributions. Its squared overlap with the target is at most the squared classical fidelity amplitude after measurement, by Cauchy–Schwarz in each outcome subspace. Maximizing that amplitude over independent distributions gives at most the largest singular value of the matrix $B_{uv}=\sqrt{P_{uv}}$. Its squared Frobenius norm is one and

$$
 |\det B|=\frac14\left|\sqrt{(1+t)^2-\beta^2}
                   -\sqrt{(1-t)^2-\beta^2}\right|\ge |t|/2 .
$$

The inequality follows by rationalizing the difference. The largest squared singular value is at most $(1+\sqrt{1-p^2/4})/2$. This overlap bound persists under mixtures over cuts. Combining with the commuting projectors proves (7).

At $p=0.9$ the allowed **total** defect is less than 0.05349 (rounded). This is demanding for a long chain. Experimental upper confidence bounds on the sum, including measurement systematics, must pass (7). Failure to pass is inconclusive. No long-range two-site correlation is required. The state is related to independent dimers by one layer of gates, so it has short-range ordinary correlations despite its connected higher moments.

## 5. Context, scope and reproduction

The [chiral-optics perspective](https://arxiv.org/pdf/2411.06495) distinguishes many-excitation nonlinearity from Gaussian regimes. [Superradiant bursts](https://arxiv.org/abs/2211.08940) and [their second-order coherence](https://arxiv.org/abs/2407.12549) concern transient emission. [Yang et al., Fig. 3 and outlook](https://arxiv.org/html/2607.05760v1) already demonstrate four-qubit multipartite stabilization. Their Fig. 4 compares photon sorting with simulated third-order intensity correlations. Other relevant precedents include [few-dot waveguide dynamics](https://arxiv.org/abs/2605.18525), [chiral dot dimers](https://arxiv.org/abs/2511.07640), [collectively stabilized spin states](https://arxiv.org/pdf/2510.07616) and [few-excitation array states](https://arxiv.org/abs/2504.17014).

The present result is a finite-drive correlation and certification protocol for an existing family of cascaded dark states. It identifies an extensive, locally nonclassical steady regime, without establishing a thermodynamic phase transition or volume-law entanglement. The sign change in (5) is analytic. The ideal limit assumes phase control and strong unidirectional coupling throughout. Loss between emitters, drive inhomogeneity, readout cross-talk and finite preparation times need checking in hardware.

Run [check.py](check.py) with Python 3. It applies the full dark-state equations to 30 small-chain vectors, checks the excitation distribution, evaluates the three-spin contractions and tests (4) using a direct moment-to-cumulant recursion through ten spins. It also checks the two correlations used after undoing one gate. See [saved output](check_output.txt). The finite-size checks use no experimental data.
