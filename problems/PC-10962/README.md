# Dimer islands, a three-interaction resonance and a quantum lower bound on period doubling

For [PC-10962](https://openrsi.foundation/openrsi-physics/commons/p/PC-010962/) I obtain regular period-two regions for a specified restricted MPS, separate tangent motion from quantum leakage, and give a size-independent lifetime bound for the **unprojected** chain. For $g=|V|+|\epsilon|$ small and fixed nonresonant $\lambda$ the perfect initial density wave retains a fixed fraction of its imbalance for at least $c g^{-3}$ periods. The result is a lower bound. The variational construction alone would miss a resonance at $3\lambda=2\pi$.

I use the Hamiltonian of [Yarloo, Emami Kopaei and Langari](https://arxiv.org/pdf/2007.14982). The orbit question is related to [work on genuine Floquet scars](https://arxiv.org/abs/2604.13164). For the quantum estimate, [domain-wall confinement in kicked spin chains](https://arxiv.org/pdf/2110.14705) motivates tracking defects. Here a two-period count includes both the original and dimer-permuted bonds, and the two defect channels carry different phases.

## Convention and projection

Write $L=2M$, use periodic boundaries for the bulk, $X_j=c_{2j}^\dagger c_{2j-1}+{\rm h.c.}$ and denote by $K$ the sum of hoppings on all bonds. Let $B=\sum_i n_i n_{i+1}$, $Z_j=n_{2j}-n_{2j-1}$ and $Z=M^{-1}\sum_j Z_j$. Define
$$
 P=e^{-\mathrm i(\pi/2-\epsilon)\sum X_j},\qquad
 D=e^{-\mathrm i(VK+\lambda B+\Delta M Z)} .
$$
I give formulas for the source's time origin $F=PD$ (interaction first) and for $DP$ (pump first). They are conjugate by $P$.

Use the translation-invariant product of dimer spinors with one fermion per dimer, an MPS of alternating ranks at most two and one. The Bloch vector $\mathbf n=(x,y,z)$ is in the even, odd basis, so $\psi_\gamma$ has $\mathbf n=(\sin2\gamma,0,\cos2\gamma)$. The inter-dimer hopping leaves this subspace. The energy per dimer in $D$ is
$Vx+\Delta z+\lambda(1-z^2)/4$.
Projecting onto the spinor tangent space gives the unit-time flow
$$
 \dot{\mathbf n}=2(V,0,\Delta-\lambda z/2)\times\mathbf n
$$
and the pump gives $R_x(\pi-2\epsilon)$. This also follows by separately projecting at every dimer and restricting to equal spinors.

At $g=0$ the $PD$ map is $R_x(\pi)R_z(2\Delta-\lambda z)$ and its square is a twist by $-2\lambda z$ at fixed $z$. The poles form a two-cycle. If $|\cos(2\lambda)|<1$, its return is elliptic and the implicit function theorem continues it as an elliptic pair for small $g$. More generally for $\lambda\ne0$ the integrable twist has nonzero derivative on any closed subannulus away from the poles. The perturbed return is analytic and area preserving with the intersection property, since a simple curve around a cap and its image enclose equal areas on the same side. The invariant curve theorem for analytic twist maps therefore preserves curves with interior Diophantine rotation numbers at sufficiently small $g$. Choosing a curve in a fixed narrow northern annulus traps all spinors in a smaller cap, including the perfect pole, and their one-step images lie in the southern hemisphere. This proves regular confinement for this projection. It does not establish a chaotic sea. For the pump-first map use the conjugate cap construction.

For $\lambda=\Delta=0.7$, $V=0.1$, $\epsilon=0$, a numerical solution near the northern pole for $PD$ gives
$\mathbf n\simeq(-0.1966790,0.1755948,0.9646159)$ with tangent return trace about $0.43938$. This is a local numerical diagnostic. The small-$g$ theorem does not assume a numerical threshold extending to 0.1.

## Which errors actually accumulate?

At a uniform spinor the squared instantaneous tangent residual per dimer in $D$, after removing the overall phase, is
$$
 \mathcal R^2 = V^2(1+z^2)/2+\lambda^2(1-z^2)^2/16.
$$
A hop across dimers is allowed on even-even or odd-odd occupations and creates an empty/full pair. Different bonds and directions yield orthogonal sectors. Subtracting the scalar and tangent parts of an interaction bond leaves $-\lambda(Z_j-z)(Z_{j+1}-z)/4$, a product of two centered spinor excitations. These residual vectors are mutually orthogonal for different bonds in the bulk. The pump is exactly tangent. In particular the polar hopping residual has no information about either $\Delta$ or $\lambda$.

The following expansion shows how that missing information enters. Start on the even CDW and define
$$
 f(d)=\int_0^1 e^{-\mathrm i d u}du=e^{-\mathrm i d/2}\operatorname{sinc}(d/2),
 \qquad G_m(x)=\sum_{j=0}^{m-1}e^{-\mathrm i jx}.
$$
Use $(a,b)=(\lambda-2\Delta,\lambda+2\Delta)$ for $PD$, interchanged for $DP$, and set
$$
 h(d)=
 \begin{cases}
 \mathrm i\epsilon-\mathrm iV f(d)&PD,\\
 \mathrm i\epsilon e^{-\mathrm i d}-\mathrm iV f(d)&DP.
 \end{cases}
$$
For fixed $m$ the bulk result is
$$
 1-\langle Z(2m)\rangle=
 2\left|(h(b)+e^{-\mathrm i b}h(a))G_m(2\lambda)\right|^2+
 2V^2\left(|f(a)|^2+|f(b)|^2\right)|G_m(3\lambda)|^2
 +O_m(g^3). \tag{1}
$$
Indeed each single hop off the CDW has one occupied bond and changes staggered charge by two. Its interaction-step source amplitude is $-\mathrm iV f(d)$ relative to the ideal state. An imperfect swap contributes $\mathrm i\epsilon$ before or after the diagonal evolution. A reversed dimer remains a reversed dimer relative to the flipped background, giving the first term by two-step iteration. An inter-dimer hop gives $00,11$ or $11,00$. After the ideal pump these two cells remain empty and full while the background reverses. The occupied bond count goes from one to two, and the staggered cost reverses. The extra phase from the two missing single-dimer swaps squares to one. The two inter-dimer sources in a pair of steps have opposite orientations and cannot interfere. Each of their returns therefore carries phase $3\lambda$. Every single-defect state reduces the total signed imbalance by two, and different final occupation words are orthogonal. Normalization removes the unknown second-order vacuum amplitude. This proves (1) by first-order amplitudes. The local expansion below justifies the size-uniform remainder at fixed $m$.

Only the first term is visible in the projected motion to this order. At $3\lambda=2\pi$ the second grows as $m^2$ in the coefficient of $V^2$ even though the variational pole is elliptic. Away from those resonances the geometric factor is bounded. Instantaneous leakage alone therefore cannot determine the dependence of the signal on detuning.

## Quantum persistence without the projection

Assume $\lambda/(2\pi)$ irrational, which includes 0.7 as the value of $\lambda$, with $\Delta$ fixed. In fact only finitely many denominators must stay nonzero below. For either step ordering, uniformly in sufficiently large $L$ and for $0\le n\le g^{-3}$,
$$
 \left|(-1)^n\langle Z(n)\rangle_\gamma-\cos(2\gamma)\right|
 \le C\left[g+n g(\sin^2\gamma+g^2)\right]. \tag{2}
$$
By translation by one cell this controls the local one-point imbalance as well. In the autocorrelation with $Z_j(0)$ the right hand side can be enlarged by $2|\sin\gamma|$, using $\|(Z_j-1)\psi_\gamma\|=2|\sin\gamma|$. In particular the perfect CDW gives the same autocorrelation and mean. For small fixed $\gamma$ a protected window scales at least as $1/[g(\sin^2\gamma+g^2)]$ up to a constant.

### The local normal form

Let $p$ denote the permutation swapping dimer occupations. If $d_i$ indicates equal occupations at $i,i+1$, define the nonnegative integer count
$$
 A=\tfrac12\sum_i(d_i+p d_i p^{-1}).
$$
The total equals $L-2N+B+pBp^{-1}$ at particle number $N$. At half filling the unperturbed two-period drive $U_0$ is $e^{-\mathrm i\lambda A}$ up to a scalar, since the two staggered phases cancel and the square of the perfect pump is $(-1)^N$. Away from half filling the omitted factor depends only on particle number. All operations below conserve that number.

Here are details ensuring the perturbative step is uniform in volume. Hold $V/g,\epsilon/g$ fixed in their compact range. There is a unitary $W$ given by a fixed number of exponentials of order-$g$ or smaller sums of bounded finite-range terms, and a Hermitian $K_*$ with bounded-range terms of norm $O(g)$ and bounded multiplicity per site, each term commuting with $A$, such that for $U=F^2$ (or $(DP)^2$)
$$
 W U W^\dagger= U_0 e^{-\mathrm i K_*}
$$
**through fourth order**, meaning an $O(g^5)$ difference in the one-step Heisenberg evolutions of any fixed-support norm-one operator, also of bounded normalized sums of these. No bound on the global operator norm of the difference is used.

To construct it, factor off $U_0$. The perturbation is a finite product of time-ordered exponentials of $g$ times local Hamiltonians with bounded range and strength. This follows by the interaction picture in $D$ since all ideal density phases commute and the perfect swap is disjoint. The formal logarithm through degree four is a sum of finite-range connected terms by the commutator expansion of a product or time-ordered exponential. At degree $j$ let the remaining Hermitian generator coefficient in that logarithm be $T_j$, with the lower coefficients already commuting with $A$. Split each local term into components $T_{j,k}$ with $[A,T_{j,k}]=k T_{j,k}$ by Fourier projection under $e^{\mathrm i\theta A}$. Only finitely many integer $k$ occur per support, and the support grows by a bounded amount since $A$ is a sum of commuting diagonal local terms. Conjugating by $e^{-\mathrm i g^j S_j}$ adds $U_0^\dagger S_j U_0-S_j$ to the degree-$j$ generator. Choose
$$
 S_{j,k}=-T_{j,k}/(e^{\mathrm i\lambda k}-1)\quad(k\ne0),\qquad S_{j,0}=0.
$$
The conjugate components ensure Hermiticity. Iterate for $j=1,\ldots,4$ and keep the zero components as $K_*$. All support and coefficient bounds at fixed order are independent of volume. One may work in the local even fermion algebra, so disjoint terms commute also at the seam.

To verify the stated error meaning, expand the action of each exponential on a local observable by nested commutators. For initial interval length $l$ the norm bound at order $s$ is at most
$(C|g|)^s\prod_{i=0}^{s-1}(l+C i)/s!$
times the observable norm, since every new commutator must touch the preceding support and ordered integrals supply the factorial. The same estimate with enlarged constants applies to the fixed number of factors by concatenating their evolution intervals, moving the ideal step to one end. The series has a positive radius independent of $L$ and the formal cancellations give the claimed remainder. This argument also controls (1) for fixed $m$.

### From slow defects to slow order loss

Write $a_j$ for the mean of $A/M$ after $j$ **squared** steps in this dressed frame, starting with $W\psi_\gamma$. On any fixed patch $\psi_\gamma$ differs locally from the perfect product by norm $O(|\sin\gamma|)$, and dressing changes a local projector by $O(g)$ in operator norm. For every defect projector $d$, use $\|dW\psi_\gamma\|\le\|d\psi_\gamma\|+\|W^\dagger d W-d\|$. Squaring and summing gives $a_0=O(\sin^2\gamma+g^2)$. Conservation by the effective step and the local error give
$a_j\le a_0+Cjg^5$.

For a single local term $k$ in $K_*$ take a fixed enlarged patch containing its interval, one unchanged site at each end, and all original and swapped bonds that meet the interval. On a word with perfect alternating occupations throughout that patch, every affected defect projector is zero. The term cannot change the word. Indeed $[A,k]=0$ forces every affected nonnegative defect to stay zero and the unchanged end fixes the alternating pattern uniquely. Since $k$ is Hermitian and $Z$ diagonal, $[k,Z]$ is supported on the imperfect subspace on **both** sides. Its expectation is bounded by $C g/M$ times the probability of imperfection on the patch. This probability is bounded by the sum of ordinary defect probabilities there. Each bond enters only a bounded number of patches. Thus
$$
 |\langle[K_*,Z]\rangle|\le Cg\langle A/M\rangle.
$$
The bound integrates over the whole effective step because $A$ is exactly preserved there. The dressed order loss per squared step is at most $Cg a_j+Cg^5$. For $j\le g^{-3}$ this gives (2) on summing. Undoing the dressing costs $O(g)$ at the endpoints. An extra odd step changes the sign up to $O(g)$ by the local expansion. This completes the estimate.

The lower bound does not give the true asymptotic lifetime, a proof of chaos outside the projected islands or an accuracy guarantee at $V=0.1$. It shows explicitly why a regular projected response and an unprojected decay channel can coexist.

Run **python -I -B -X utf8 check.py** with SciPy and NumPy. It verifies (1) numerically at eight sites for both time origins on and off the inter-dimer resonance, and computes the projected return and variational matrix at the stated parameters.
