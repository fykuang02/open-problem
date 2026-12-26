# PC-15300 · Joining thermofield sectors without a fast walk on energy

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015300/) · [Unique-witness setting](https://arxiv.org/abs/2410.23811) · [ETH and thermalization](https://arxiv.org/abs/2112.07646)

**Conditional result.** A checkable bridge *amplitude* suffices even if a proposal transfers only an inverse polynomial fraction of a sector vector and its exact overlap is unknown. It can link extensively separated energies. Conversely, an unrestricted efficient verifier implies efficient coherent transfer across every balanced cut, in a sense made precise below. Thus proving a barrier to classical energy motion alone would miss a necessary quantum test. The hypotheses for sufficiency are additional structure, not consequences established here of the random-matrix ETH ansatz.

## Sufficient conditions

Split the energy eigenstates into $k\ge2$ disjoint sectors of positive Gibbs mass $p_i$, covering the full spectrum. Write $|i\rangle$ for the normalized thermofield sum restricted to sector $i$ (a doubled-system vector, with the positive canonical phase), so the target is
$$
 |g\rangle=\sum_{i=1}^k \sqrt{p_i}|i\rangle.
$$
Assume the following for polynomial $k$.

1. There are efficient coherent tests for $P_i=|i\rangle\langle i|$, to arbitrary inverse polynomial operator accuracy. It suffices to have sector verifiers with this unique top vector, known completeness and soundness thresholds separated by an inverse polynomial. For example one can reflect about acceptance and clean ancillas and perform phase detection on the product of reflections. On acceptance eigenvalue $a$ the two reflection phases encode $2\arccos\sqrt a$, up to sign, by the two-dimensional reflection formula. Threshold separation thus gives polynomial inverse phase resolution. Coherent repetition with majority and uncomputation makes leakage arbitrarily inverse polynomial. No preparation of $|i\rangle$ from scratch is assumed.
2. The weights can be computed to polynomial precision and $p_*=\min p_i$ is at least inverse polynomial.
3. On the edges of an efficiently listed connected graph there are efficient contractions $B_{ij}$ on the doubled space, given as blocks of circuits, with $\langle i|B_{ij}|j\rangle\ge b>0$ **real**, for known inverse polynomial $b$. The actual overlaps can vary and need not be computed.

One physical sufficient test for item 3 uses a single-copy circuit $U$, possibly different per edge. Taking $B=U\otimes\overline U$ makes its bridge amplitude
$$
 \sum_{a\in i,\,c\in j}\sqrt{\pi_{a|i}\pi_{c|j}}\,|\langle a|U|c\rangle|^2,
$$
where $\pi$ denotes conditional Gibbs probabilities. This follows by conjugating in the same basis as the TFD. For two flat sectors of equal size $D$, transfer probability at least $b$ on the uniform source sector suffices, even with no phase alignment of microscopic matrix elements. More generally the same lower bound divided by $\kappa$ holds if the destination probability per reached eigenstate is at least the corresponding source probability divided by $\kappa^2$.

## A verifier using one doubled witness

Take a spanning tree of $m=k-1$ edges. Compress $B_{ij}$ to $P_i B_{ij}P_j$. Its sole nonzero singular value is at least $b$, and its polar partial isometry is exactly $|i\rangle\langle j|$ because the overlap is positive. The polar decomposition transformation of [Gilyén, Su, Low and Wiebe](https://arxiv.org/abs/1806.01838) gives a block for this map to norm error $\xi$ in polynomial cost. Explicitly one uses an odd bounded sign approximant on $[-1,-b]\cup[b,1]$ in singular value transformation. At zero it vanishes. The product block for the input uses separate clean registers for each factor. For approximate sector tests, first design with ideal tests, then set their implementation errors below the desired circuit error divided by the number of uses, by telescoping on clean workspaces. In a block construction one can use the coherent sector reflection on the system (extended as identity on dirty workspace in the ideal circuit), with fresh temporary phase-estimation space for each call, so that only its clean-input action is required.

Set $P=\sum_i P_i$ and
$$
 D=I-P+\frac1m\sum_{ij\in E}
 |v_{ij}\rangle\langle v_{ij}|,\qquad
 |v_{ij}\rangle=\frac{\sqrt{p_j}|i\rangle-\sqrt{p_i}|j\rangle}{\sqrt{p_i+p_j}} .
$$
These edge projectors use the polar blocks, their adjoints and the two diagonal projectors. No extra witness register is required. The ideal $D$ is a positive contraction. On the sector span let $x_i=\sqrt{p_i} f_i$ and take $x$ orthogonal to $g$. Then
$$
 \|x\|^2=\sum_{i<j}p_i p_j|f_i-f_j|^2
 \le k\sum_{ij\in E}|f_i-f_j|^2,
 \qquad
 x^\dagger D x\ge\frac{p_*}{2m}\sum_{ij\in E}|f_i-f_j|^2.
$$
The bound uses Cauchy–Schwarz along the tree paths. Outside the sector span the cost is one. Thus $g$ is the unique zero vector up to scale with gap $\Delta\ge p_* /(2mk)$.

For implementation expand $I-D$ in the indicated blocks. Its coefficient one-norm is at most $k+2$: the diagonal weights in each edge term sum to one and the two off-diagonal magnitudes sum to at most one. Sample the blocks with probabilities given by the absolute coefficients divided by $k+2$, padding by a fair coin. A signed real-part Hadamard test yields acceptance
$$
 M=\tfrac12 I+\frac{I-D}{2(k+2)} .
$$
The gap is at least $\gamma=p_* /[4mk(k+2)]$. If implementation gives operator error $\epsilon<\gamma/4$, the gap stays above $\gamma/2$, and comparing the Rayleigh quotients of the new top vector and $g$ bounds the infidelity by $2\epsilon/\gamma$. Taking inverse polynomial errors sufficiently small is enough. This is a verification theorem even when postselection onto the first conditional TFD would be exponentially unlikely.

## A necessary transfer test for a general verifier

Independently, split the target into **any two** conditional vectors $|A\rangle,|B\rangle$ with masses $p,1-p$. Let a verifier have acceptance operator $0\le M\le I$, unique top $z$, gap at least $\gamma$ and fidelity at least $1-\epsilon$ with $g$. Choose the top phase so $\|z-g\|\le\sqrt{2\epsilon}$. Pick a random integer $t$ from $0,\ldots,T-1$. Then
$$
 \mathbb E_t|\langle B|e^{it M}|A\rangle|^2
 \ge \left[\sqrt{p(1-p)}-2\sqrt{2\epsilon}-\frac{\pi}{T\gamma}\right]_+^2 .
$$
Indeed in the proof only, remove the top eigenphase $e^{it\lambda_1}$ before averaging the amplitude. On the orthogonal subspace the geometric sum divided by $T$ has norm at most $\pi/(T\gamma)$ since all phase differences lie in $[\gamma,1]$ in modulus. The top term has modulus at least the first two terms of the bracket by the vector bound. Jensen gives the result.

The circuit needs neither $\lambda_1$ nor the cut to sample these evolutions. The verifier, a phase on its accept bit and the inverse verifier give a block of $2M-I$ with clean ancillas. Standard block Hamiltonian simulation using the same [singular value transformation methods](https://arxiv.org/abs/1806.01838) implements each evolution to inverse polynomial error for polynomial $T$. An amplitude error $\xi$ loses at most $2\xi$ in success probability for unit vectors. Thus for constant-balanced cuts and vanishing infidelity there must be constant mean transfer probability at polynomial time if a polynomial lower gap bound is available. This argument makes no comparison between the infidelity and the spectral gap. It supplies **no promise on transfer phase**, unlike item 3.

The sector tests, weights and positive bridges still need to be supplied in the general ETH question. In particular the necessity statement starts with a conditional vector as input and proves neither efficient Gibbs preparation nor an ETH-only obstruction.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
