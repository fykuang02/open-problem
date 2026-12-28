# A uniform entanglement deficit for closed Temperley–Lieb quenches

[Physics Commons PC-3065](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3065) · Partial result

Take $L=2h$ and choose a color product word $z$ uniformly from the component $K$ reducing to the empty word by deletions $aa\to\emptyset$. Let $S$ be the half-chain von Neumann entropy in nats and $H_2$ binary entropy in nats. Then

$$
\limsup_{h\to\infty}\;\sup_{U\in\mathcal U({\rm TL}_{2h}(3))}
\frac{\mathbb E_z S(U|z\rangle)}{h}
\ \le\ 2H_2\!\left(\frac{2-\sqrt2}{4}\right)
=0.83299106\ldots .
\tag{1}
$$

This covers **every time** of every static biquadratic chain in the question, with arbitrary couplings, and its time averages. The unitary must be chosen independently of the sampled input. For a closed, temporally randomized nearest-neighbor pair-flip reference with comparable bond strengths specified below, the long-time mean followed by $h\to\infty$ gives $\log(2\sqrt2)=1.03972077\ldots$ per half-chain site. The deficit is at least $0.20672970\ldots$ per site. Whether a **fixed generic** pair-flip Hamiltonian achieves that entropy remains open. The comparison concerns entropy density, with no assertion of different growth exponents.

Section 6 also proves that in this same component the exact TL edge Mazur bound tends to $0.5758180786\ldots$ against zero for the pair-flip bond commutant. The full conventional staggered symmetry contributes only $o(1)$ there.

## Relation to earlier work

Yixiong Chen's [#7401](https://github.com/OpenRSI-Foundation/physics-commons/issues/7401), [pinned solution, §§4–5](https://github.com/Schuture/physics-commons-solutions/blob/f316fd2bc9ee90700830684c425c101e9220a588/swarm/PC-003065/solution.md), counted the empty-component multiplicities and obtained the link-space density $0.41649553\ldots$. That contribution alone leaves the entropy of the multiplicity spaces uncontrolled. The earlier entropy comparison used sizes up to 12. Equation (1) bounds the **total** entropy, without assuming Haar mixing on the Temperley–Lieb (TL) side. The key step is an approximation by maps with few strands crossing the cut, including an error bound on the smaller global labels.

In the Cartesian basis the spin-one singlet is, up to phase, $\Omega/\sqrt3$, where $\Omega=\sum_{i=1}^3|ii\rangle$. Thus $(\mathbf S_i\cdot\mathbf S_{i+1})^2=1+e_i$ with $e_i=|\Omega\rangle\langle\Omega|$ on the bond. The TL generators and the pair-flip generators $|aa\rangle\langle bb|$ both preserve $K$. All its words have zero staggered occupation difference for each color. The additional staggered $SU(3)$ symmetry of TL is addressed separately below.

## 1. Counting and the typical halves

We use the open-chain TL decomposition of [Moudgalya and Motrunich](https://arxiv.org/abs/2108.10324) and the branch spaces used in [Li, Pollmann, Read and Sala](https://arxiv.org/abs/2406.08567). Here are the details needed for the proof. On $\ell$ sites it reads

$$
\bigoplus_{0\le a\le\ell,\ a\equiv\ell\bmod 2}
\Delta_{\ell,a}\otimes V_a,\qquad
D_{\ell,a}=\dim\Delta_{\ell,a}
=\binom{\ell}{(\ell-a)/2}-\binom{\ell}{(\ell-a)/2-1}.
$$

$V_a$ is the joint kernel of the caps $\langle\Omega|$ on neighboring pairs, with projector $p_a$ and $V_0=\mathbb C$. TL acts only on $\Delta$. Put $r=(3-\sqrt5)/2$, $\rho_0=0$, $\rho_j=(3-\rho_{j-1})^{-1}\le r$. The Jones–Wenzl recursion is $p_{j+1}=p_j\otimes I-\rho_j(p_j\otimes I)e_j(p_j\otimes I)$, with the reflected recursion at the other end. This follows by annihilating the last cap, using $\operatorname{Tr}_{j}p_j=(3-\rho_{j-1})p_{j-1}$ inductively. Thus $V_j\otimes\mathbb C^3$ splits orthogonally into $V_{j+1}$ and a copy of $V_{j-1}$ obtained by inserting $\Omega$ and projecting. Iteration counts nonnegative walk paths, giving the binomial difference.

Define $S_{a,b}:V_a\otimes V_b\to V_{a-1}\otimes V_{b-1}$ by contracting the central pair with $\langle\Omega|$ for $a,b\ge1$. All remaining interior caps already annihilate the input. Expanding both projectors adjacent to the cut gives

$$
S_{a,b}S_{a,b}^*=(3-\rho_{a-1}-\rho_{b-1})I+
\rho_{a-1}\rho_{b-1}S_{a-1,b-1}^*S_{a-1,b-1}.
\tag{2}
$$

The last term is zero for a missing leg. Indeed, between the central cup and cap the identity yields 3, either single adjacent $e$ yields an identity, and the two together yield $|\Omega\rangle\langle\Omega|$ on the new central pair, compressed by the remaining projectors. Hence $S$ is onto and its kernel is exactly $V_{a+b}$. Iterating its adjoint with positive normalization gives one copy of each $V_n$ for $n=a+b,a+b-2,\ldots,|a-b|$. By (2), $S$ maps each shared copy to the corresponding copy by a positive scalar times its canonical identification. These identifications, including those on the half-chains, are linear combinations of planar cup and cap maps. They preserve the reduced word. A planar map between two bare $V_n,V_{n'}$ compressed at both ends vanishes unless $n=n'$, when it is scalar, since any cup or cap at an end is killed. This verifies directly the multiplicity action used below.

Let $w_n$ be the dimension of the empty-word part of $V_n$ and $M=\dim K$. Put

$$
\lambda=1+\sqrt2,\qquad \Lambda=\lambda+\lambda^{-1}=2\sqrt2,\qquad
x=(\lambda-\lambda^{-1})/\Lambda=1/\sqrt2.
$$

We need $M=\Lambda^{2h}h^{O(1)}$ and $w_n\le{\rm poly}(n+1)\lambda^n$. For the first, count return walks on the degree-three tree. Every Dyck path contributes at least $2^h$ colorings, giving the lower bound by the Catalan number. The adjacency has norm at most $\Lambda$ by the weighted row-sum test with weight $2^{-\mathrm{distance}/2}$ from the root. For the second bound take even $\ell$ nearest to $n/x$ for even $n$. Then $D_{\ell,n}w_n\le\Lambda^\ell$, while $D_{\ell,n}\lambda^n\ge\Lambda^\ell/{\rm poly}(\ell+1)$ by Stirling at the tilted binomial mean. Odd $w_n$ vanish.

Abbreviate $D_a=D_{h,a}$. In $K$, the joint dimension at half labels $a,b$ and global label $n$ is $D_aD_b w_n$ for the allowed triples above. Write $u=h^{3/4}$ and let $P$ project onto $|a-xh|,|b-xh|\le u$. Since $n\le a+b$, the preceding bounds and the binomial tails for $D_a\lambda^a/\Lambda^h$ (dominated by the law of a walk with up probability $\lambda/\Lambda$) give

$$
M^{-1}\operatorname{Tr}_K(1-P)\le {\rm poly}(h)e^{-c\sqrt h}.
\tag{3}
$$

Replacing $U$ by $PUP$ thus has vanishing mean squared vector error over the product basis of $K$, uniformly in $U$. Both $P$ and $U$ preserve $K$, and the output average of $U|z\rangle\langle z|U^*$ is $I_K/M$.

## 2. Controlling the low sectors in a planar approximation

Fix a block from typical halves $(a,b)$ to typical halves $(c,d)$. Its action in each shared $V_n$ is a matrix $U_n:\Delta_{h,a}\otimes\Delta_{h,b}\to\Delta_{h,c}\otimes\Delta_{h,d}$ of norm at most one, tensored with the canonical identification. Let $T=\min(a+b,c+d)$. For each shared label $t=T,T-2,\ldots$ put $e=(a+b-t)/2$, $f=(c+d-t)/2$. Write $A_{a,b;e}$ for $e$ successive central contractions $S$, using the identity if $e=0$. The map

$$
F_t=A_{c,d;f}^*\, A_{a,b;e}
$$

uses the ordinary identification of the remaining $t$ physical sites, first embedding them into $(\mathbb C^3)^{\otimes t}$ and then projecting onto the new split. It vanishes on $n>t$. On $n=t$ the remaining space is the same bare $V_t$ at both splits. The scalar there is positive. Divide $F_t$ by this scalar and denote the result by $B_t$.

**Uniform estimate.** On every shared $n\le t$, the absolute scalar of $B_t$ is bounded by

$$
C=\exp\!\left(\frac{3r^2}{(3-2r)(1-r^2)}\right),\qquad
\alpha=1+C=2.257567\ldots <\lambda.
\tag{4}
$$

Compare squared singular values of each contraction in $A_{a,b;e}$ on the $n$ and $t$ channels. At a step with $j$ contractions still to perform, including that step, (2) bounds their difference in magnitude by $3r^{2j}$. The scalar identity cancels at each of the $j$ recursions, the $t$ channel then reaches a kernel, and $\|S\|^2\le3$. Each squared singular value on the $t$ channel is at least $3-2r$. The ratio of products of singular values is thus at most $\prod_{j\ge1}(1+3r^{2j}/(3-2r))^{1/2}$. The same bound applies on the output side. The change of split between the two contractions is a compression of norm at most one, giving (4).

Set $n_0$ equal to $2xh-3u$ rounded down to an even integer. Approximate the block by $\sum_{t\ge n_0} X_t\otimes B_t$ over shared labels. Choose the matrices in descending order to agree exactly with $U_n$ for $n\ge n_0$. Each diagonal scalar is one, and earlier terms cost at most $C$ times their matrix norms. Thus

$$
\|X_{T-2k}\|\le 1+C\sum_{j<k}\alpha^j=\alpha^k .
$$

For $n<n_0$ the error in that channel has norm at most $\alpha^{(T-n)/2}$ by the same sum. This controls the potentially large coefficients even on sectors where agreement was never imposed. Squared Frobenius error on $K$ in that block is bounded by

$$
\sum_{n<n_0} D_aD_b w_n\,\alpha^{T-n}
\ \le\ {\rm poly}(h)\Lambda^{2h}(\alpha/\lambda)^u ,
$$

since $T\le a+b$, $a+b-n\ge u$, and $D_a\lambda^a\le\Lambda^h$. There are polynomially many blocks. For the sum $W$ of these approximations, (3) gives

$$
\sup_U \mathbb E_z\|(U-W)|z\rangle\|^2=o(1).
\tag{5}
$$

## 3. Counting the output Schmidt rank

Each retained $B_t$ uses $e,f=O(u)$ central pairs and moves the cut on the surviving sites by $|a-e-(c-f)|=O(u)$. Its operator Schmidt rank between the two halves is at most $3^{e+f+|a-e-(c-f)|}$. Consecutive caps contract bare nested pairs, and adjoint cups are followed by the two final local projections. Expanding each crossed pair or transferred strand in its three colors gives this bound. Normalizations do not affect rank.

For a product input in a fixed pair of half sectors write the left vector as $\sum_{i=1}^{D_a}|i\rangle v_i$, and similarly on the right. For a single product map $A\otimes B$ on the $V$ spaces the left output under $X_t\otimes(A\otimes B)$ lies in the span of $|k\rangle A v_i$, with $k\le D_c$. This bounds the left dimension by $D_c D_a$ **even for an arbitrary mixing matrix** $X_t$. Summing over crossed strands and polynomially many labels, and using Stirling on the typical halves, gives

$$
\operatorname{SchmidtRank}(W|z\rangle)
\le\exp\!\left(2h H_2((1-x)/2)+o(h)\right).
$$

By (5), outside a fraction $o(1)$ of the inputs, the normalized approximation is at distance $o(1)$ from the output. The reduced states then have trace distance $o(1)$, so entropy continuity in dimension $3^h$ costs $o(h)$. On the exceptional set use $h\log3$. This proves (1).

## 4. A dynamically attainable pair-flip comparison

At each step choose independent real symmetric pair matrices on every bond from a smooth density supported in the shell of Frobenius norms between $1$ and $2$, positive on an open subset. Evolve by the **sum** of these pair terms for an independent duration with density positive on $(0,1)$. The matched driven TL system may use $3|J_i|$ in the same interval. Equation (1) applies to every realization. Step number tends to infinity at fixed size on the pair-flip side. The mean below is a Cesàro mean over steps and an average over drives.

Here is why local controls suffice. The closed generated group contains the one-parameter subgroups from the available Hamiltonians and their real linear span at the Lie algebra level. This permits independent bond controls by taking differences. The complexified Lie algebra contains individual $T_i^{ab}=|aa\rangle\langle bb|$ by commuting symmetric flips with diagonal controls. For $a\ne b$, the commutator with the adjacent diagonal projector $|aa\rangle\langle aa|$ conditions this transition on the neighboring site being $a$, up to sign. Similarly one can condition on $b$, then on the third color by subtraction. The left neighbor works identically.

In a triple, each one-letter component $s$ consists of the five states $aa s,s aa$ with a shared $sss$. The conditioned edges give both oriented matrix units on a connected graph in that component, independently for each $s$. Commutators generate $\mathfrak{sl}_5$ there, hence the unitary group contains $SU(5)$ there by the compact real form. In particular it contains the permutation interchanging $aa s$ and $s aa$ for all $a\ne s$, fixing $sss$ and the frozen states. It has two transpositions per component. This moves an active pair past a spectator without changing either color. Conjugate a neighbor-conditioned flip by successive such moves and their inverses to condition it on **any** spectator. This works on the whole space since the permutation carries the subspace with a pair at the old position onto the subspace with a pair at the new one. Commuting $T_i^{ab}$ and $T_i^{bc}$ for distinct $a,b,c$ multiplies spectator conditions. Induction gives each transition with the entire environment fixed. The empty component is connected since one may successively bring a deletable pair to the left and recolor it. Hence the restricted group contains $SU(M)$.

The drive therefore gives Haar state averages on $K$ in the indicated Cesàro limit. On any finite tensor power of the unitary and its conjugate, powers of the mean representation average to the invariant projection. A vector fixed by the mean is fixed by every support element by equality in the norm inequality. Polynomial approximation extends the claim to entropy.

Decompose $K=\bigoplus_w K_h(w)\otimes K_h(w^{-1})$ according to the reduced left word $w$. Both factors have dimension $b_w$, the corresponding tree walk count. Thus $\sum_w b_w^2=M$ and $\max b_w\le\Lambda^h$. The Haar second moment gives

$$
\mathbb E\,\operatorname{Tr}\rho_A^2
=\frac{2\sum_w b_w^3}{M(M+1)}
\le\frac{2\Lambda^h}{M+1}.
$$

Jensen and $S\ge -\log\operatorname{Tr}\rho_A^2$ give the lower density $\log\Lambda$. For the upper bound the mean weight at $|w|>u$ vanishes. Indeed a Dyck path with $k$ excursions has $2^h(3/2)^k$ colorings. Choose $p>1$ with $(3/2)^p<2$. The sum of $(3/2)^{pk}$ over Dyck paths is $O(4^h)$ by evaluating the excursion series $1/(1-(3/2)^p z\,{\rm Cat}(z))$ at $z=1/4$, where $\mathrm{Cat}$ is the Catalan generating function. The unweighted count with height $>u$ at the midpoint is $O(4^h e^{-c\sqrt h})$ by the simple walk tail. Hölder and the lower bound on $M$ suffice. The remaining left support has dimension at most $O(2^u)\Lambda^h$, so truncation and entropy continuity give the matching upper density.

## 5. Conventional symmetry control and scope

Staggered $SU(3)$ **alone** permits entropy density $\log3$ starting from the very same inputs. This control allows mixing outside $K$ while preserving all the conventional symmetry data. To see this, average over independent Haar unitaries on the multiplicities of the staggered $SU(3)$ irreps. Each input is Cartan neutral and has expected quadratic Casimir $O(h)$ because all single-site off-diagonal means vanish and the total Cartan charges vanish. Thus the weight at highest weights $(p,q)$ with $p+q>h^{3/4}$ is $O(h^{-1/2})$ by the Casimir formula $(p^2+q^2+pq+3p+3q)/3$.

Every remaining occurring irrep has multiplicity $\ge 3^{2h-o(h)}$. Indeed $p-q$ is divisible by three by the center. Use $\min(p,q)$ fundamental–antifundamental pairs to realize this many $(1,1)$ factors, and two pairs per remaining $(3,0)$ or $(0,3)$ factor, using $\bar 3\otimes\bar 3\supset 3$ or the conjugate inclusion. Taking highest weight sums realizes $(p,q)$ with $O(h^{3/4})$ pairs. For the remaining $s$ pairs the singlet multiplicity is the sum of squared multiplicities in $3^{\otimes s}$, at least $3^{2s}/{\rm poly}(s+1)$ by Cauchy–Schwarz since the number and dimensions of irreps are polynomial.

Decompose each retained input component across irrep and multiplicity in Schmidt form. There are polynomially many terms by the dimension formula $(p+1)(q+1)(p+q+2)/2$. Each normalized term after randomization is Haar in a subspace of dimension $D\ge3^{2h-o(h)}$ with the irrep vector fixed. Its mean purity is at most $2\cdot 3^h/(D+1)$ by the two-copy formula, since either partial trace of a subspace projector has norm at most $3^h$. The Schatten-4 triangle inequality on the reshaped state vectors costs at most a polynomial factor for the purity of their sum, without requiring independence. Entropy continuity for the discarded weight completes this control. It does not realize simultaneous exact $SU(3)$ and reduced-word conservation in a generic pair-flip Hamiltonian.

The result is compatible with volume-law quenches discussed in [Li, Sala and Pollmann](https://arxiv.org/abs/2305.06918). [Zhou, Yang and Chen](https://arxiv.org/html/2604.05218v1) discuss the splitting of mobile TL sectors and entangled frozen states. [Han et al.](https://arxiv.org/abs/2604.06461) study fragmentation mechanisms and tomography, and [Ramos-Solís et al.](https://arxiv.org/abs/2604.18425) study specific spin-one quenches at symmetry points. The present bound concerns uniform product inputs in a matched mobile component. No saturation value for the TL chain, mixing time, or ergodicity of a static comparison Hamiltonian is assumed.

## 6. A second diagnostic in the same component

The **edge** Mazur projection inside $K$ can also be evaluated asymptotically. For a real traceless diagonal $O$ with $\operatorname{Tr}O^2=3$, define $M_n=p_n O_1 p_n$ and let $T_n$ be the trace of $M_n^2$ restricted to empty words on $n$ sites. Write $T_0=0$. The following scalar recurrence removes the extrapolation of §4.2 of [#7401](https://github.com/OpenRSI-Foundation/physics-commons/issues/7401),

$$
T_n=w_n-w_{n-2}+(\rho_{n-1}\rho_{n-2})^2 T_{n-2}
\qquad(n\ge2\ \text{even}).
\tag{6}
$$

Here is a derivation. All traces below are restricted to empty words at the indicated length. Average $O$ over color permutations, which leave $T_n$ unchanged. Its diagonal entries have covariance $(3\delta_{ab}-1)/2$. With $D=\sum_a|aa\rangle\langle aa|$ on the first pair we therefore have $\mathbb E\,O_1 e_1 O_1=(3D-e_1)/2$ and $\mathbb E\,O_1^2=I$. Inserting the left Jones–Wenzl recursion in the middle of $p_n O_1 p_n O_1 p_n$, and using $p_n e_1=0$, gives

$$
T_n=w_n-\tfrac32 t\,\operatorname{Tr}(p_n D),\qquad
t=\rho_{n-1},\quad v=\rho_{n-2}.
$$

For the remaining trace, fix the first two letters to $aa$. The tail then has empty word. Write $A_a=\langle a|p_{n-1}|a\rangle$ acting on this tail. The two terms of the recursion for $p_n$ give

$$
\operatorname{Tr}(p_n D)=\sum_a\operatorname{Tr}(A_a-t A_a^2).
$$

Indeed the two outer projectors in the second term contract against $|aa\rangle$ and the intermediate $e_1$, producing two identical $A_a$. Now $A_a=p_{n-2}-v B_a$ with $B_a=p_{n-2}(|a\rangle\langle a|)_1p_{n-2}$. For $n=2$ use $A_a=1$ directly. Otherwise $\sum_a B_a=p_{n-2}$ and the same covariance identity gives $\sum_a\operatorname{Tr} B_a^2=(w_{n-2}+2T_{n-2})/3$. Hence

$$
\sum_a\operatorname{Tr}A_a=t^{-1} w_{n-2},\quad
\sum_a\operatorname{Tr}A_a^2=
\frac{w_{n-2}}{3t^2}+\frac{2v^2 T_{n-2}}{3}.
$$

Substitution proves (6).

For the ratio asymptotics, the return generating function is $4/(1+3\sqrt{1-8z})$ by summing excursions. Substituting $z=y/(1+y)^2$ in the ballot decomposition and dividing by $1+y$ gives Chen's series
$$
\sum_{k\ge0} w_{2k}y^k=\frac{4}{1+y+3\sqrt{1-6y+y^2}}.
$$
Indeed the ballot generating function at fixed $2k$ is $z^k\mathrm{Cat}(z)^{2k+1}$. The nearest singularity is the simple square-root branch point $\lambda^{-2}$ with nonzero square-root coefficient. A possible denominator zero from squaring would require $y^2-7y+1=0$, whose smaller positive root has the wrong sign in the unsquared equation. Thus $w_{n-2}/w_n\to\lambda^{-2}$ by square-root coefficient asymptotics. The affine recurrence (6) divided by $w_n$ has limiting slope $r^4/\lambda^2<1$, so
$$
\frac{T_n}{w_n}\ \longrightarrow\ \frac{1-\lambda^{-2}}{1-r^4\lambda^{-2}}.
$$

For completeness, in the left branching of $V_1\otimes V_{n\pm1}$ at total label $n$, the two compressions of $O_1$ are $M_n$ (from $n-1$) and $-\rho_n\rho_{n+1}M_n$ (from $n+1$). For the latter evaluate in the isometry $\sqrt{\rho_{n+1}}(I\otimes p_{n+1})(|\Omega\rangle\otimes I_n)$ and use the left recursion on $p_{n+1}$ and $\operatorname{Tr}O=0$. Thus the normalized squared trace projection onto the bond commutant in $K$ is
$$
\mathcal M_K=\sum_{n\ge2}
\frac{D_{L,n} w_n}{M}
\left(\frac{D_{L-1,n-1}-\rho_n\rho_{n+1} D_{L-1,n+1}}{D_{L,n}}\right)^2
\frac{T_n}{w_n},
$$
summing over even labels. This uses the partial trace on $\Delta$ because the planar branch embeddings composed with one another's adjoints give all matrix units there. The probe has mean zero and variance one by color symmetry. The weights concentrate at $n/L=x$ by the tilted binomial bound of §1. The two ballot ratios tend there to $(1\pm x)/2$, giving

$$
\boxed{\displaystyle
\lim_{h\to\infty}\mathcal M_K=
\left(\frac{1+x}{2}-r^2\frac{1-x}{2}\right)^2
\frac{1-\lambda^{-2}}{1-r^4\lambda^{-2}}
=0.5758180786\ldots .}
\tag{7}
$$

This is a lower bound on the time-averaged edge autocorrelation for every static TL Hamiltonian. It also gives a **pointwise** result. Write $O_1=Q+R$ in $K$, with $Q$ the commutant projection. For every TL unitary the normalized edge autocorrelation is at least $\|Q\|_2^2-\|R\|_2^2=2\mathcal M_K-1$, using the normalized trace norm of order two and Cauchy–Schwarz. Its limiting lower bound is $0.1516361573\ldots$ uniformly in time. The same pointwise conclusion holds after subtracting the projection onto the compressed conventional symmetry span below, at an $o(1)$ cost. The full pair-flip bond commutant inside $K$ gives zero by §4. The driven reference has zero long-time mean by the same Haar argument, with no inference of a zero static Hamiltonian plateau.

Even compressing the whole staggered $SU(3)$ group algebra to $K$ accounts for $o(1)$ of this projection. Its elements commute with cyclic shifts by two, which preserve an empty word because a cyclic rotation of a product equal to the group identity is again the identity. Thus their squared projection of $O_1$ is bounded by the squared tracial norm in $K$ of the odd-site average. Each matched Dyck arc visits one odd and one even site. Conditional on the path, root arc colors are independent uniform, and child arcs choose independently among the two colors other than their parent's. The covariance of two arc values in the same tree is $(-1/2)^{\mathrm{distance}}$ by the one-edge transition, and vanishes between trees.

With probability tending to one the maximum number of children in the Dyck tree is $O(\log h)$. For the uniform uncolored tree the preorder degrees are a subset of weak compositions of $h$ into $h+1$ parts. The ratio of their total counts is $1/(h+1)$ and a specified part of a uniform composition is at least $d$ with probability $\binom{2h-d}{h}/\binom{2h}{h}\le2^{-d}$. A union bound followed by the same Hölder estimate as in §4 suffices with $d$ a large multiple of $\log h$ even after weighting by $(3/2)^k$. For any fixed distance cutoff $j$, at most $O(h(\log h)^j)$ ordered pairs are within distance $j$ on this event. The rest have absolute covariance at most $2^{-j}$. Taking $h\to\infty$ and then $j\to\infty$ proves the claim. The compressed conventional algebra here means the linear span of compressed group elements.

Run `python -B -I -X utf8 check.py`. The checks cover the cut contraction, channel estimates, exact sector counts, the restricted edge recurrence and controlled pair transport. They supplement the asymptotic argument.
