# PC-8864 · A finite-time seed criterion and a gap-resolved exterior test

[Physics Commons PC-8864](https://openrsi.foundation/openrsi-physics/commons/p/PC-008864/) · Partial result

Consider the open chain $H=\sum_i\boldsymbol\sigma_i\cdot\boldsymbol\sigma_{i+1}+\sum_i h_i Z_i$ with Pauli matrices, length $L$ even and centered weak segment $P=2n<L$. Write $p=P/L$. The following separates two questions about an intermediate regime.

* Can evolution of the **isolated weak segment**, over a time proportional to its length, rule out subextensive half-chain entropy of full-system eigenstates?
* Does spectral weight on the strong sites survive a correction for nearly degenerate neighbors and equilibrium polarization?

I give sufficient inequalities for each and combine them into an interval test. The first inequality uses the full Hamiltonian only to specify a shell error. For a fixed fraction of the zero-magnetization sector even this error has a bound in terms of seed data alone.

Use any shell $I$ of $M$ eigenstates in that sector, with uniform average denoted by a bar at fixed disorder. Define $S_\alpha$ as the entropy in nats of the left half of eigenstate $\phi_\alpha$ and $s=\overline S/((L/2)\log 2)$. All inequalities below precede disorder averaging.

## 1. Insulate the central bond for a controlled time

Let $V$ be the central exchange, $H_0=H-V$, and $U(t)=e^{itH_0}e^{-itH}$. On an eigenstate $U(t)$ acts as a scalar phase followed by a product of two half-chain unitaries. Make the corresponding $U_P(t)$ from the **open isolated seed** with exactly the same inner fields and extend it by identities on the exterior. For $t\ge0$,

$$
\|U(t)-U_P(t)\|\le d(t,n)=18t^2\exp(18 e t-n+1).
$$

Here and below an operator norm is used unless specified. For a proof delete the two seed-edge bonds from $H_0$, obtaining $H_d$. Then the two generators in the interaction picture are the evolutions of $V$ under $H_0$ and $H_d$. Duhamel bounds their difference at time $s$ by the integral from 0 to $s$ of the sum over the two deleted bonds $B$ of $\|[e^{irH_d}V e^{-irH_d},B]\|$.

Remove all fields by sitewise rotations, leaving time-dependent bonds of norm at most 3. For each fixed final $r$ the starting operator can be taken as a rotated $V$ on the same support. In the commutator iteration for an operator $A$ on a bond, the derivative of the evolved $A$ uses just bonds meeting that support. Jacobi gives a unitary rotation of the commutator plus a source bounded by $2\|A\|$ times the sum of evolved-bond commutator norms with $B$. Integrate after removing the rotation and iterate. There are at most three choices per step, the initial bound is $2\|V\|\|B\|\le18$, and at least $n-1$ steps are needed to reach $B$. The remainder vanishes by the factorial time simplex bound. Thus the commutator is at most

$$
18\sum_{k\ge n-1}\frac{(18r)^k}{k!}\le 18\exp(18 e r-n+1).
$$

Integrating twice including both edges proves the claim. The estimate is intentionally conservative. At $t=c n$ with $0<c<1/(18e)$ the error decays exponentially for arbitrary outer fields.

## 2. From the seed to a lower bound on entropy

Choose any contraction $G$ on the seed, with

$$
m(G)=\sup_{a,b,c,d}|\langle a\otimes b,G(c\otimes d)\rangle|,\qquad
\eta_I^2=\overline{\|(U_P-G)\phi_\alpha\|^2}.
$$

In the supremum the four vectors are unit vectors on the corresponding seed halves. In the error, $G$ also acts trivially on the exterior. This extension preserves $m(G)$ across the full cut. Expand each half vector in an exterior basis. The identity pairs the input and output exterior indices, so Cauchy-Schwarz on each side bounds the resulting sum by $m(G)$. Fixed exterior states attain the seed supremum.

**For every integer $1\le K\le2^{L/2}$,**

$$
\overline S\ \ge\ \big(1/2-Km(G)-d(t,n)-\eta_I\big)\log K. \tag{1}
$$

To see this let $a$ be the normalized truncation of one eigenstate to its top $K$ Schmidt terms of total squared weight $z$. Let $b$ be the corresponding truncation after applying $U$, obtained by rotating $a$ by the half-chain unitaries and phase. Then $\langle b,U\phi_\alpha\rangle=\sqrt z$. Replace $U$ by $G$, at cost at most $e_\alpha=d(t,n)+\|(U_P-G)\phi_\alpha\|$. The discarded tail contributes at most $\sqrt{1-z}$ by contraction. The normalized truncations have sums of Schmidt coefficients at most $\sqrt K$, so

$$
\sqrt z\le\sqrt z K m(G)+\sqrt{1-z}+e_\alpha .
$$

Hence $z\le1/2+K m(G)+e_\alpha$, since $\sqrt z-\sqrt{1-z}\ge z-1/2$ for $z\ge1/2$. Each tail probability is at most $1/K$. Average the resulting entropy bound and use Cauchy-Schwarz to get (1).

**Shell cost.** If $\eta^2=2^{-P}\operatorname{Tr}_{P}|U_P-G|^2$ uses only seed degrees of freedom, then

$$
\eta_I^2\le \frac{2^P}{M}\binom{L-P}{(L-P)/2}\eta^2.
$$

Indeed enlarge the trace of this positive error from the shell to the sector. For each seed word there are at most the displayed binomial number of compatible exterior words. When $M\ge f\binom{L}{L/2}$ for fixed $f>0$, the factor is $O(1/(f\sqrt{1-p}))$ by Stirling. For 50 states this estimate can be useless. In that case retain $\eta_I$, for example the square root of the shell weight of a discarded seed subspace if $G=U_P(I_{\rm seed}-Q)$ with $Q$ its projector.

**A necessary speed restriction (following the review of [#8681](https://github.com/OpenRSI-Foundation/physics-commons/issues/8681)).** The interaction-picture generator is a sum of three products of half-chain unitaries. Indeed the central exchange is a sum of three Pauli products and its conjugations here use decoupled halves. The Dyson expansion for $U_P$ thus has total absolute weight at most $\sum_j (3t)^j/j!=e^{3t}$ on product unitaries. It follows that $m(U_P^\dagger G)\le e^{3t}m(G)$, even with the exterior attached. Every normalized product input $x$ therefore obeys
$$
 \|(U_P-G)x\|^2\ge 1-2 e^{3t}m(G).
$$
Averaging on a product basis gives the same bound for $\eta^2$, and for $\eta_I^2$ on the entire zero-magnetization sector. Thus at $t=cn$ and $m(G)\le e^{-\kappa n}$, vanishing error in either of these tests requires $\kappa\le3c$. Exact smoothing with $G=U_P$ cannot succeed either, since the all-up state remains product.

On a smaller shell this same argument quantifies the entanglement that a stronger hypothesis would require in advance. For the normalized Schmidt truncation $a$ above, put $Y=U_P^\dagger G$. Since $\|(I-Y)\phi_\alpha\|=\|(U_P-G)\phi_\alpha\|$, expanding $\langle a,Y\phi_\alpha\rangle$ into the truncation and its tail yields
$$
 \sqrt z\le\sqrt z K e^{3t}m(G)+\sqrt{1-z}+\|(U_P-G)\phi_\alpha\|.
$$
If $\kappa>3c$ and $\eta_I=o(1)$, take $K=\lfloor e^{(\kappa-3c)n-\sqrt n}\rfloor$. The truncation argument already forces mean entropy at least $((\kappa-3c)/2-o(1))n$ even without invoking the insulation estimate or eigenstate dynamics. This also holds for all but a vanishing fraction of states by Markov's inequality. Comparisons with unrestricted random unitaries cannot justify the required local dynamics.

## 3. Exterior spectral weight, gaps and entropy deficit

Let $A$ denote the $L-P$ strong sites. For $i\in A$ put $m_{i\alpha}=\langle\phi_\alpha,Z_i\phi_\alpha\rangle$ and $b=|A|^{-1}\sum_i\bar m_i^2$. Define

$$
Q(T)=\frac{1}{M|A|}\sum_{\alpha\in I,\ i\in A}\sum_{\beta}
|\langle\phi_\beta,Z_i\phi_\alpha\rangle|^2
\operatorname{sinc}^2((E_\beta-E_\alpha)T/2).
$$

Use $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. This is the spin autocorrelation integrated with the normalized triangle $(1-|t|/T)_+/T$. Include the entire sector in $\beta$. Let $a_\epsilon$ be the fraction of shell levels with either adjacent spacing below $\epsilon>0$, counting degeneracies as bad and using the full sector. For good levels every off-diagonal term is damped by at most $4/(T\epsilon)^2$. Each row has squared mass one. Thus with $q=[Q(T)-a_\epsilon-4/(T\epsilon)^2]_+$,

$$
\frac{1}{|A|}\sum_{i\in A}\overline{m_{i\alpha}^2}\ge q,\qquad
\frac{1}{|A|}\sum_{i\in A}\operatorname{Var}_{I}m_{i\alpha}\ge [q-b]_+,\qquad
s\le 1-\frac{(1-p)q}{2\log 2}. \tag{2}
$$

The entropy bound follows by summing subadditivity on the two halves, whose entropies agree, and using the single-spin bound $S_i\le\log 2-m_i^2/2$ from the binary entropy. If a shell includes a spectral endpoint, check its only gap directly. For a pair of gaps with maximum $g$ and ratio $r$, a bad level requires $r<u$ or $g<\epsilon/u$ for any $0<u<1$ (take $r=0$ if both vanish). Thus one needs a spacing scale along with gap ratios. The correction may require exponentially long observations. A time window short compared with the inverse spacing cannot by itself distinguish a diagonal plateau from near resonances.

## 4. Width criterion and limitations

Take a closed interval $0<p_1<p_2<1$ and consider all sequences with limiting fraction in it. At $t=cn$ as above suppose there are seed contractions with $m(G)\le e^{-\kappa n}$, $0<\kappa<\log2$, and $\eta_I=o(1)$. Also suppose $q-b\ge q_0>0$ for a choice of $T,\epsilon$ possibly depending on size and fields. It suffices that these events hold with probability tending to one. Using $K=\lfloor\exp(\kappa n-\sqrt n)\rfloor$ in (1), the disorder-averaged normalized entropy satisfies

$$
\liminf \mathbb E s\ge \frac{\kappa p_1}{2\log2},\qquad
\limsup \mathbb E s\le 1-\frac{(1-p_2)q_0}{2\log2}.
$$

**Scope of this floor.** For seed-only data with $\eta=o(1)$, or for the full sector with $\eta_I=o(1)$, the preceding restriction gives $\kappa\le3c<1/(6e)<0.062$. Hence the *certified floor* is below $0.045p_1$. This does not impose that upper bound on the actual entropy. A larger $\kappa$ on a different shell presupposes extensive entanglement there as quantified in Section 2.

In addition the mean exterior polarization variance stays at least $q_0$ in the limit inferior. The subtraction of $b$ matters. Spectral midpoint can differ from infinite temperature and even thermal states can have an entropy density below $\log2$. If the shell has vanishing energy-density spread, persistent variance rules out convergence in mean square to a common smooth local thermal prediction at that density (assuming uniform continuity in energy density). With $\eta_I=o(1)$ the entropy lower estimate also holds for all but a vanishing fraction of the shell by Markov's inequality. This prevents attributing the variance solely to rare low-entanglement states, since spins are bounded.

These are conditional tests of a volume law coexisting with persistent within-shell variance of exterior polarizations. Neither hypothesis has been established at $w=0.5,W=9$. The limit of the gap-ratio distribution, the transition locations and Néel dynamics remain undetermined.

## 5. Finite checks and sources

Run `python -B -I -X utf8 check.py` with Python 3.10+, NumPy and SciPy. The [output](check_output.txt) checks the interaction-picture norm and Schmidt spectrum, then uses exact diagonalization in the zero sector on $L=8,10,12$ with $P=2,4,6$, independent uniform fields at the stated strengths and eight paired field draws per size. It selects the 50 levels nearest the spectral midpoint, sets $\epsilon$ to 5 percent of their mean spacing and uses $T=32/\epsilon$. At $L=12,P=4$ the sample-averaged ceiling was 0.71763 versus measured $s=0.22339$, and the variance floor was 0.57765. These are checks of inequalities on small samples. The 50-level window covers most of the smallest sector, and no extrapolation or seed scrambling estimate is inferred.

* [Sajid, Yousefjani and Bayat, Sec. III and Fig. 3](https://arxiv.org/pdf/2506.04834) give the geometry, level selection and finite-size evidence. [Journal version](https://doi.org/10.1103/fvgj-byp7)
* [Sierant et al.](https://arxiv.org/abs/2403.07111) discuss finite-size ambiguities in localization. [Nachtergaele, Sims and Young](https://arxiv.org/abs/1810.02428) give general locality bounds. The constants and the two entropy tests above follow from the displayed arguments.

[Research log](log.md)
