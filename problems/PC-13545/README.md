# All-temperature single-qubit learning for a plane of interacting controls and conditional quantum chains

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-13545](https://openrsi.foundation/openrsi-physics/commons/p/PC-013545/).

## A two-dimensional model

Use a square array with one control and one quantum qubit per cell, equivalently a bounded decoration of a square lattice. The controls have commuting $Z$ labels $z_i=\pm1$. On each **open** quantum row introduce Majoranas $\gamma_{2x-1}=Z_{<x}X_x$, $\gamma_{2x}=Z_{<x}Y_x$, with the string along that row. Only products $i\gamma_a\gamma_b$ in the same row occur, with $a<b$ and bounded separation. These are signed bounded-range Pauli strings. Consider the dictionary

$$
 H(z)=\sum_A g_A z_A+\sum_{e=(a,b)}\sum_F h_{eF} z_F i\gamma_a\gamma_b,\qquad
 z_F=\prod_{i\in F}z_i.
$$

Here $A$ is nonempty, $F$ can be empty, and all displayed terms have bounded geometric diameter and bounded incidence. Patterns are distinct. Their supports are known and all coefficients are unknown in $[-1,1]$. A control may affect multiple rows. The controls can have Ising interactions in both directions, and the quantum strings within each row need not commute. The class includes ordinary unequal $XX$ and $YY$ couplings, fields and locally modulated versions. A decoupled ordered control plane already prevents any uniform full-state clustering hypothesis on the box of coefficients.

At any fixed known $\beta>0$, for $0<\epsilon,\delta<1/2$, all coefficients can be recovered with maximum error $\epsilon$ and probability at least $1-\delta$ from $N=O_\beta(\epsilon^{-2}\log(n/\delta))$ identical independent Gibbs preparations using only single-qubit Pauli measurements. The processing cost is $O_\beta(nN\,\operatorname{polylog}(n/\epsilon))$ real arithmetic. Constants below also depend on the fixed geometry. No prior knowledge of a correlation length is needed.

## Conditional partition and empirical conditioning

Use a block-diagonal one-particle matrix $K=K(h,z)$ over rows, $K_{ab}=i\sum_F h_{eF}z_F$ for $a<b$, $K_{ba}=\overline{K_{ab}}$ and zero diagonal. It has uniformly bounded norm $B$ by bounded row sums. The quantum part is $\frac12\gamma^TK\gamma$ row by row. Its conditional log partition is

$$
 F(h,z)=\tfrac12\operatorname{Tr} f(K),\qquad
 f(x)=\log(2\cosh(\beta x)).
$$

Indeed real orthogonal Majorana changes put the real skew matrix $K/i$ in two-dimensional blocks. Each block of strength $v$ contributes energies $\pm v$ and the matrix eigenvalues $\pm v$. The commuting block signs occur with equal multiplicity, by tracing their nonempty products of distinct Majoranas.

Every specified pattern on any fixed-size set of controls has probability bounded below by $c_\beta>0$, uniformly in the other labels. Flipping one control changes the Hamiltonian by bounded operator norm. The log Gibbs weights therefore differ by at most a constant times $\beta$, by eigenvalue monotonicity. Compare finitely many flips. This gives simultaneous good empirical frequencies for all the following $O(n)$ fixed-size patches with probability $1-O(\delta)$ by Hoeffding and a union bound: at each $e$ use the union of the $F$'s there, and at each control $i$ use the union of $A\setminus\{i\}$ over $A\ni i$. On this event each pattern has frequency at least half the lower bound. In particular the empirical Gram matrices of the corresponding distinct Walsh monomials have a uniform strictly positive minimum eigenvalue, by orthogonality under uniform weights. There is no averaging over space in this claim.

## First fit the quantum coefficients

In each copy read every control and measure the other qubits independently in uniformly random Pauli bases. For each $e$ multiply the measured outcomes on the support of $i\gamma_a\gamma_b$, including its sign, and multiply by $3^{w_e}$ if the bases match the string of weight $w_e$. Set the result to zero otherwise. Write $Y_e$ for this bounded variable. Its conditional expectation equals the quantum expectation at the observed $z$.

Use the empirical average, denoted by an overbar, to form a loss on candidate parameters $h'$,

$$
 \mathcal L(h')=\overline{F(h',z)/\beta+\sum_{e,F} h'_{eF}z_FY_e}.
$$

At the true $h$ each gradient entry is a mean of bounded centered variables, by the partition derivative identity. With high probability its maximum norm is at most $C_\beta\sqrt{\log(n/\delta)/N}$. For variation $v$ write $D=K(v,z)$. In an eigenbasis of $K$, the quadratic Hessian form of $F/\beta$ is

$$
 \frac{1}{2\beta}\sum_{ij} (f')^{[1]}(\lambda_i,\lambda_j)|D_{ij}|^2 ,
$$

where the divided difference is the derivative on equal arguments. This follows by differentiating $\operatorname{Tr}(f'(K)D)$ using polynomial approximation or the resolvent formula. It is between $\beta\operatorname{sech}^2(\beta B)$ and $\beta$ times $\sum_e(\sum_F v_{eF}z_F)^2$. The empirical Gram bounds imply $m I\le\nabla^2\mathcal L\le M I$ throughout the box with $0<m\le M$ independent of system size.

We need a maximum-norm bound, not only strong convexity. Uniformly in the box, Hessian entries are bounded by $C e^{-c d(i,j)}$, where $d$ is lattice distance between chosen supports' anchor cells. To verify it, enclose $[-B,B]$ in a fixed contour within the analytic strip of $\tanh(\beta x)$, a positive distance from the interval. The derivative of $f'(K)$ is a contour integral of two resolvents separated by a perturbation. Each resolvent has exponentially decaying entries: conjugation by diagonal weights $\exp(\alpha\,d(x,x_0))$ changes the band matrix by norm $O(\alpha)$ by row and column sums. A small positive $\alpha$ preserves the resolvent bound and removing the weights gives the estimate with the source column at $x_0$. Inserting two local matrix directions and taking a trace proves the assertion. Control signs only multiply by numbers of modulus one. Empirical averaging cannot worsen the bound.

For an anchor coefficient $j$ put $W_{ii}=\exp(-\eta d(i,j))$. The conjugated Hessian differs in norm from the original by at most $C'\eta$, by the same row and column sum estimate with the exponential envelope and polynomial lattice growth. Take $\eta$ small so $C'\eta\le m/2$. A gradient step of size $1/M$ is therefore contractive with factor at most $1-m/(2M)$ in $\|W\cdot\|_2$, also after coordinate clipping to the box. This uses the segment-averaged Hessian. Starting from zero, compare each iterate with the **true** coefficients: their one-step displacement is at most $M^{-1}\|W\nabla\mathcal L(h)\|_2$ by clipping. Both the initial weighted error and $\|W{\bf1}\|_2$ are bounded independently of $j,n$. After $O_\beta(\log(1/\epsilon))$ steps the maximum error is bounded by a geometric transient plus a constant times the maximum score error. A per-step additive gradient error $\tau$ in maximum norm costs only $O_\beta(\tau)$ by the same argument.

The gradient needs only band entries of $\tanh(\beta K)$. Approximating this analytic function on $[-B,B]$ by Chebyshev polynomials of degree $O_\beta(\log(1/\tau))$ gives operator-norm error $O(\tau)$ by spectral calculus. For example truncate its cosine expansion, whose coefficients decay geometrically by shifting the angle into a complex strip. The banded recurrence costs $O(n\,\operatorname{polylog}(1/\tau))$ per control sample. The constants for clipping and contraction can be taken from the deterministic lower pattern bound and matrix norm bounds.

## Then fit the control plane

For the conditional probability of $z_i=+1$ given all other controls use the log odds

$$
 F(h,z^{i+})-F(h,z^{i-})-2\beta\sum_{A\ni i}g_A z_{A\setminus i}.
$$

Estimate the first difference using the fitted quantum coefficients. Do not subtract two extensive approximations. Integrate $\tfrac12\operatorname{Tr}(f'(K_t)(K_+-K_-))$ along the straight interpolation of the two matrices. Only boundedly many entries of $K_+-K_-$ are nonzero. The norm of any matrix change due to coefficient error $r$ is $O(r)$ by row sums, and $f'$ is operator Lipschitz on these bounded Hermitian matrices by the same resolvent contour. Thus the offset error is $O_\beta(r)$ independently of volume. Replace $f'$ by a polynomial of degree $O_\beta(\log(1/\tau))$ and integrate the polynomial in $t$ exactly by Gaussian quadrature. Only a neighborhood of radius proportional to the degree contributes by bandedness. This adds $O_\beta(\tau)$ error with polylogarithmic work per control and sample.

For each $i$ fit the finitely many incident $g_A$ by box-constrained logistic loss with the estimated offsets. The true-offset score at the true coefficients is a mean of bounded centered variables. The additional score error is at most $O_\beta(r+\tau)$ by the Lipschitz sigmoid, even when the same samples are reused. All candidate logits are bounded by a geometry- and temperature-dependent constant. Hence the logistic Hessian has a uniform positive lower bound by the patch Gram estimate and a constant upper bound. Ordinary projected gradient for $O_\beta(\log(1/\epsilon))$ steps now gives the same maximum accuracy up to constants. Keep one estimate per term. Choose $\tau$ and the first-stage tolerances sufficiently small multiples of $\epsilon$, and enlarge the constant in $N$ for the pattern and score events. This proves both asserted costs without conditioning on an exponentially rare global control assignment.

## Prior work and scope

[#7827](https://github.com/OpenRSI-Foundation/physics-commons/issues/7827) treats a weakly coupled XXZ family and gives sufficient clustering conditions with an expectation oracle. Here there is no global clustering assumption. I condition on the measured control plane and optimize the empirical conditional log partition, then estimate the control couplings by local logistic regressions with free-energy offsets.

[Learning quantum Gibbs states locally and efficiently](https://arxiv.org/abs/2504.02706) and [the stationarity test](https://arxiv.org/abs/2611.01520) give context for the measurement radius. [Optimal learning of quantum spin chains at any temperature](https://arxiv.org/abs/2612.29316) addresses ordinary one-dimensional systems. The controls here may couple in both lattice directions and can have long-range correlations.

The Pauli dictionary must have the specified conditional free-fermion structure, with a known control basis and open quantum chains. I do not cover general interacting quantum planes. The bounds count arithmetic and permit temperature-dependent constants.

## Verification

The finite check compares the Majorana conditional partition and response with direct qubit Gibbs calculations. It also checks the conditional control offsets and the lower Hessian estimate. Run `python -B -X utf8 check.py` with Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
