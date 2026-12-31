# Preparing periodic spin systems with classical dilution

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-6968](https://openrsi.foundation/openrsi-physics/commons/p/PC-006968/). Related threads include [#8355](https://github.com/OpenRSI-Foundation/physics-commons/issues/8355) · [#2599](https://github.com/OpenRSI-Foundation/physics-commons/issues/2599) · [#2602](https://github.com/OpenRSI-Foundation/physics-commons/issues/2602).

Use the current periodic and dimensionless pressure formulation after #8355. The [surface obstruction in #2599](https://github.com/DTitovAI/physics-commons-research/blob/a6e6c650c62ad50d14157124754808a352f1eb0e/pc-6968-surface-preparation/proof.md), its authors' [literature comparison](https://github.com/DTitovAI/physics-commons-research/blob/a6e6c650c62ad50d14157124754808a352f1eb0e/pc-6968-surface-preparation/review.md) and its [review in #2602](https://github.com/OpenRSI-Foundation/physics-commons/issues/2602) concern free boundaries. The sufficient condition below works directly on a torus. For the circuit convention see also [Hastings](https://arxiv.org/abs/1106.6026).

## A geometric sufficient condition

On each site take a finite classical flag and a quantum spin. Given the flag configuration $f$, write the diagonal block of the Hamiltonian as
$$
 H(f)=E(f)+\sum_C H_C(f).
$$
Here $E$ is a sum of finite-range classical terms. The active flags define nearest-neighbor connected components $C$, with each inactive site also treated as a separate singleton. Each $H_C$ acts only on the spins of $C$ and is determined by the flags on $C$ and a fixed-width halo. This includes arbitrary bounded, noncommuting interactions inside the components.

Let $\pi$ be the flag marginal of the *thermal* state at $\beta_f$. Suppose the largest component diameter in the ambient torus metric exceeds $r=r_L\ge1$ with probability $\delta_L\to0$, with $r=o(L)$. Then the requested range is $O_D(r+1)$ with error at most $\delta_L+o(1)$. No sampling time bound or mixing hypothesis on the classical flags is needed.

**Classical marginal.** A root can detect whether its component reaches a site farther than $r$ by looking within radius $r+1$. Indeed stop at the first exit of a nearest-neighbor path. The union of these root events is precisely the bad event. On a nonexiting root the whole component is known. Test its diameter, and if small, assign
$$
 -\log\operatorname{Tr}\exp(-\beta_f H_C(f))
$$
to its least site in a fixed ordering, using a further constant halo. Otherwise assign zero. Together with $\beta_f E(f)$ this gives exactly the correct unnormalized flag weights on the good event. Add a positive penalty per exiting root. At each finite size the configurations are finite, so a finite penalty can force total bad probability below $1/L$ whenever the good event is nonempty. The conditional distribution on the good event is unchanged. Enforce blank spin and ancilla product inputs to total error at most $1/L$ by finite on-site diagonal penalties as well. This is allowed by the diameter-only restriction on the classical energy. In particular no effective long-range log partition function has been assumed available.

**Coherent preparation.** Tile the torus by boxes of side between $r$ and $2r$ in each coordinate, merging remainders. A box owns each small component whose least site it contains. On its padding of width $r+1$ plus the fixed halo, apply one flag-controlled gate preparing a purification of the Gibbs state of each owned component from blank spins and one same-dimension ancilla per spin. Each controlled branch is a tensor product of unitaries on disjoint components, obtained by extending the specified images of the blank vectors. The padded flags suffice to determine ownership and all required matrices. Flags are unchanged. Padded boxes have a bounded-degree intersection graph, so a constant number of disjoint layers suffices, including at the periodic seams. Discard the ancillas. On good configurations with blank inputs this is exactly the conditional target. Contractivity and conditioning bound the total trace distance by $\delta_L+2/L$. This handles sublinear $r$ even when coloring individual roots would use too many layers.

## An analytic periodic family

Here is an example in every fixed dimension and at any prescribed finite $\beta_f>0$. Use one active flag and $g$ inactive colors per site, all with a spin of dimension $q$. Let the Hamiltonian consist only of translation-invariant nearest-neighbor terms of norm at most $J$ between active endpoints. For example, on qubits use $X_i X_j+Z_i Z_j$ on every active edge. Adjacent bond terms need not commute. The degeneracy $g$ is chosen once and is independent of system size.

Put $z_0=2D$, $B=z_0^2$, $K=2^{z_0+1}$ and take an integer
$$
 g\ge4 B K\exp((\beta_f+1)DJ).
$$
After dividing the partition function by $(gq)^N$ it is the sum over collections of connected nonadjacent active sets with multiplicative weights
$$
 w(C)=\frac{\operatorname{Tr}\exp(-\beta H_C)}{(gq)^{|C|}}.
$$
Throughout $-1<\Re\beta<\beta_f+1$ these weights have modulus at most $a^{|C|}$ with $a=1/(4BK)$ by the norm bound on at most $D|C|$ edges. There are at most $B^{s-1}$ connected sets of size $s$ through a fixed vertex by walking a spanning tree in both directions.

For the normalized gas partition function $Z_A$ on any induced subgraph, let $N[C]$ denote the closed neighborhood. Splitting according to the component of $v$ gives
$$
 \frac{Z_A}{Z_{A-v}}
 =1+\sum_{C\ni v,\ C\subseteq A} w(C)\frac{Z_{A\setminus N[C]}}{Z_{A-v}},
$$
with connected $C$. Inductively every smaller deletion ratio is within $1/2$ of one. Thus the quotient inside the sum costs at most $K^{|C|}$ by deleting sites successively, and the deviation of the displayed ratio is at most $aK/(1-BaK)\le1/3$. Starting with the empty set, this proves nonvanishing and a uniform bound on the analytic logarithm per site by telescoping the principal logs of the ratios. For real $\beta$ the pressure limit exists by tiling into open boxes of side $k$ and deleting the inter-box and remainder bonds. This changes log trace per site by $O_{\beta,D,J}(1/k+k/L)$ by ordered eigenvalue comparison, with remainder fraction $O_D(k/L)$. First send $L$ and then $k$ to infinity. Local boundedness of the analytic per-site logs gives subsequential compactness on the strip by Montel's theorem. All limits agree by real convergence and the identity theorem. Adding back the constant $\log(gq)$ proves the required analyticity.

For real $\beta_f$ the probability of an exact active component $C$ is at most $w(C)$ by positivity and deleting that component. The probability of any component of size at least $s$ is therefore at most $L^D a(Ba)^{s-1}/(1-Ba)$. Taking $s$ a sufficiently large multiple of $\log L$ proves the sufficient condition and logarithmic range. The path weights used in the check come from a rotation of $XX+ZZ$ to $XX+YY$. On the open path the latter moves an occupied site one step into an empty neighbor with amplitude two. In each particle sector this is the exterior-power generator of the one-particle hopping matrix because adjacent moves preserve ordering. Sine eigenvectors give energies $4\cos(\pi j/(s+1))$, whence the product over independent mode occupations used in the check.

The construction permits arbitrarily large fixed $\beta_f J$ by increasing the finite flag space. It does not settle systems without such a decomposition.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 using the standard library. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The test covers limited steps only.
