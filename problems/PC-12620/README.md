# An exact collision threshold for conditional histories and a stable fourth-moment signature

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12620](https://openrsi.foundation/openrsi-physics/commons/p/PC-012620/). Related threads include [#2956](https://github.com/OpenRSI-Foundation/physics-commons/issues/2956) · [#4272](https://github.com/OpenRSI-Foundation/physics-commons/issues/4272).

## Setting and claim

Following the marginal-versus-joint distinction in #2956, I give an explicit dynamical mechanism for a subset law. It differs from [Qian and Yu's dense random model, #4272](https://github.com/QingyunQian/OpenProblemHunter/blob/ca528cb96510cc151972747d74f8605a7a94323f/problems/PC-012620-history-gram/proof.md). The residuals here lie along deterministic phases, and can be exactly correlated. This is a structured memory model. It makes no assertion that a specific nonintegrable Hamiltonian has this structure.

Use two sectors $x=0,1$, each with a register of $n$ qubits, $d=2^n$, and project the sector bit. Let $0<p<1/2$ and let $C$ be the real rotation with cosine $\sqrt{1-p}$ and sine $\sqrt p$. On the register let $S$ shift sites $j\mapsto j+1$ cyclically, applying a Hadamard at the wrap from $n$ to 1. Use the **same** step
$$
 U=(C\otimes S)\operatorname{diag}(I,Z_1)
$$
at all times. Here $Z_1$ is Pauli $Z$ on site 1. A Hermitian logarithm realizes $U=e^{-iH\Delta t}$ for any fixed $\Delta t>0$, with $\hbar=1$. Specify the state immediately before the first projection as $|+\rangle\otimes z$, with $z$ one Haar unit vector in $\mathbb C^d$. If needed one can prepare its inverse image before an initial unobserved step. Each projection-to-projection switch probability equals $p$, so slow switching is allowed.

Fix the final sector and count all $N=2^L$ prior strings equally. For each ordered distinct pair let $G_{hh'}$ denote the overlap of the normalized branches. Define
$$
 M_j=\frac{1}{N(N-1)}\sum_{h\ne h'}(\sqrt d\,|G_{hh'}|)^j.
$$
As $n,L\to\infty$ with arbitrary relative growth,
$$
 M_2=1+o_P(1),\qquad
 M_4=3+(1-d^2/N)_++o_P(1). \tag{1}
$$
At $L=2n$ all pairs still have unit-variance residuals after scaling by $\sqrt{d+1}$. At $L=2n+1$ a sparse class of unit-modulus overlaps appears and shifts the fourth moment by $1/2$ in the limit. For $L\ge2n$ the nonzero spectrum of the Gram matrix is exactly $N/d$ with multiplicity $d$.

## Word map

Use chronological bits $h=(b_1,\ldots,b_L)$. The conditional block for bit $a$ followed by $b$ is $C_{ba}SZ_1^a$. All branches have positive probability. Factoring out the common $S^L$ leaves, up to a known phase, a product of
$$
 (S^{-(j-1)}Z_1 S^{j-1})^{b_j},\qquad j=1,\ldots,L .
$$
The first $2n$ generators list the single-site $X$ and $Z$ operators once each, and the list repeats with period $2n$. This follows by tracking a site backwards through the wrap. The Pauli label $a(h)$ over the binary field is therefore the vector of parities of the bits in residue classes modulo $2n$, in the generator ordering. Its image size is $q=2^{\min(L,2n)}$ and every label occurs $m=N/q$ times.

For equal labels the branches coincide up to phases. For distinct labels the overlap equals a deterministic unit phase times
$$
 Y_v=z^\dagger P_v z,\qquad v=a(h)+a(h')\ne0,
$$
where $P_v$ is the Hermitian Pauli with that label. The alias fraction among distinct ordered pairs is $(m-1)/(N-1)$. A single-bit difference cannot alias, while two flips one period apart do. Even Hamming distance two is ambiguous since two flips in different residue classes cannot alias. Taking one representative per label gives a maximal subset without deterministic aliases. When $q=d^2$, twirling $zz^\dagger$ over all Paulis gives $I/d$ by cancellation of every traceless Pauli coefficient. Thus the branch matrix times its adjoint is $(N/d)I$, proving the spectrum claim for its Gram matrix.

## Statistics from a single initial draw

For nonzero labels the variables $Y_v$ have mean zero and variance $1/(d+1)$, and distinct labels have zero covariance. Hence on the representative subset the card's marginal ansatz holds with $\alpha=1/2$, constant $F=\sqrt{d/(d+1)}$, and $R_{hh'}=\sqrt{d+1}\,G_{hh'}$ off diagonal. Pairs with the same difference label have exactly the same real variable after the deterministic phase is removed. In particular independence and circular complex normality would be incorrect.

Here are details ensuring empirical, rather than only ensemble, control. For any fixed $k$ and nonzero labels $v_i$, expand
$$
 \mathbb E\prod_{i=1}^k Y_{v_i}=
 \frac{\displaystyle\sum_{\pi\in S_k}\prod_{c\ {\rm cycle\ of}\ \pi}
 \operatorname{Tr}\left(\prod_{i\in c}P_{v_i}\right)}
 {d(d+1)\cdots(d+k-1)} .
$$
Indeed write an isotropic complex Gaussian as radius times direction, expand its coordinate moments by pairings and divide by the independent gamma radial moment. Singletons vanish. Each cycle gives at most $d$ in modulus, and two-cycles give $d$ times label equality. After multiplying by $d^{k/2}$, only pairings matching labels survive, with error $O_k(d^{-1/2})$ uniformly in the labels. This gives the indicated second moments and the joint limit of independent standard real Gaussians for any fixed number of distinct contrasts. The uniform estimate is essential since the labels vary with $n$.

Each nonzero label in the image occurs equally often as a difference among nonaliases. The average of $(\sqrt d Y_v)^j$ over these $q-1$ labels converges in probability to the real Gaussian moment for every fixed $j$. Its variance is $O_j(1/(q-1)+d^{-1/2})$ by applying the same expansion to pairs of labels. This also gives weak empirical convergence after phase removal by moment determinacy (extract an almost surely moment-convergent subsequence from any subsequence). For the modulus moments $j=2,4$, the aliases add exactly
$$
 d^{j/2}\frac{m-1}{N-1}
$$
to the all-pair average, with the nonalias average weighted by $1-(m-1)/(N-1)$. This proves (1) including the transition window. A vanishing alias fraction need not be harmless to the tails.

## Operator stability

For any other fixed step $\widetilde U$ with $\|\widetilde U-U\|\le\eta<\sqrt p$, keep the same starting vector at projection one. Every perturbed block has minimum singular value at least $\sqrt p-\eta$. On the same unit input the difference between the two normalized outputs is at most $2\eta/\sqrt p$, by inserting the ideal normalization denominator and using the reverse triangle inequality. The ideal normalized block is unitary including its scalar phase. Iteration therefore gives branch error at most $2L\eta/\sqrt p$ and entry error at most $4L\eta/\sqrt p$, simultaneously for all histories.

If $L\eta\sqrt{d/p}=o(1)$, both moment conclusions survive by the reverse triangle inequality for empirical $L^j$ norms. The nonalias residuals retain their limiting law and the alias overlaps have modulus $1-o(1)$. For $L\ge2n$ the branch-matrix perturbation is bounded in Frobenius norm by $2\sqrt N L\eta/\sqrt p=o(\sqrt{N/d})$, so each of the $d$ positive eigenvalues is $(1+o(1))N/d$. A Hamiltonian perturbation of norm $\eta/\Delta t$ suffices by integrating the propagator difference. At any finite size, arbitrarily small Hermitian perturbations can split all levels and distinct nontrivial ordered energy gaps by avoiding finitely many equalities among eigenvalues. This observation concerns spectral resonances only. Neither chaotic eigenvectors nor robustness at fixed perturbation strength follows. Equal counting throughout is important for a slowly switching coin.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) check specific steps only. See the [redacted research summary](log.md).
