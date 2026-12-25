# What restoring the U(1) symmetry can contribute

The proposed mechanism in [Misguich, Pavloff and Pasquier, section 7.2](https://arxiv.org/pdf/1905.08756#page=19) starts with a spin product representing a classical profile, then averages its vectors over rotations about the z axis. The average projects onto total magnetization zero. The paper estimates the entropy from the dimension spanned by the orbit. Here we compute the Schmidt weights. In the regime of a regular profile the leading entropy is **one half** the logarithm of the active width. We also give a uniform bound on the fidelity with the true wall state if the profile has vanishing gradient energy. Neither statement assigns an additive component of a particular size to the interacting entropy.

## 1. Exact Schmidt weights and bounds

Use equal finite halves. In a product of normalized site spinors let $A$ count holes on the left and $D$ particles on the right, measured along z. Under the product law these are independent sums of independent Bernoulli variables. Write $a_k=\Pr(A=k)$ and $b_k=\Pr(D=k)$. Project the **vector** onto $A=D$ and normalize, assuming the event has positive probability. The Schmidt probabilities and entropy are
$$
 p_k=\frac{a_k b_k}{\sum_j a_j b_j},\qquad
 S_{\rm proj}=-\sum_k p_k\log p_k.                              \tag{P1}
$$
Indeed each term with a common count is a product of two projected half-vectors. Distinct terms are orthogonal on both sides. Arbitrary spinor phases are allowed.

Let $m=\sum k p_k$, the transfer mean **after** projection. Then
$$
 \operatorname{Var}_p(k)\le m,\qquad
 S_{\rm proj}\le\tfrac12\log[2\pi e(m+1/12)].                   \tag{P2}
$$
Here are details. The probability string of a Bernoulli sum is log concave without internal zeros. Convolving with $(u,v)$, $u,v\ge0$, preserves the property, as expanding the new log-concavity inequality gives the original ones with factors $u^2,v^2$ and the nonnegative term $uv(a_ka_{k-1}-a_{k-2}a_{k+1})$. In fact $(k+1)a_{k+1}/a_k$ is nonincreasing. To see this, write $a^{(i)}$ for the law omitting bit $i$ with success probability $q_i$. Then
$$
 (k+1)a_{k+1}/a_k=\sum_i q_i a^{(i)}_k/a_k .
$$
Each ratio on the right is nonincreasing by $a_k=(1-q_i)a^{(i)}_k+q_i a^{(i)}_{k-1}$ and log concavity. Use first $0<q_i<1$ and take limits. Multiplying by the nonincreasing ratio $b_{k+1}/b_k$ gives the same property for $p$. With strictly positive bit probabilities strictly below one, let $g(k)=(k+1)p_{k+1}/p_k$ on the support, zero at its upper end. Then $\mathbb E g=m$, $\mathbb E[k g]=\mathbb E[k(k-1)]$ and $\operatorname{Cov}(k,g(k))\le0$ by taking independent copies. This proves the variance bound, including deterministic bits by continuity. Adding independent uniform noise on $[-1/2,1/2]$ gives a continuous variable of differential entropy $S_{\rm proj}$ and variance $\operatorname{Var}_p(k)+1/12$. Compare with the Gaussian of equal variance by nonnegative relative entropy.

In particular, if only $O(R)$ spins depart from the original wall, the projected entropy is at most $\tfrac12\log R+O(1)$. This is uniform even for very unlikely projection events. More generally, any such projected product matching the actual mean up to a bounded factor has $S_{\rm proj}\le\tfrac13\log(2+\tau)+O(1)$ by the transport bound in [the main proof](solution.md).

## 2. The asymptotic including the constant

Suppose the pre-projection means of $A,D$ coincide at $\mu$, and let their variances be $V_A,V_D$ with both tending to infinity. No smoothness, fixed shape or uniform lower bound on the individual variances is needed. Then
$$
 v=(V_A^{-1}+V_D^{-1})^{-1},\qquad
 S_{\rm proj}=\tfrac12\log(2\pi e v)+o(1).                      \tag{P3}
$$
In particular for reflection-related profiles with $V_A=V_D=V$ this gives $\tfrac12\log(\pi e V)+o(1)$. If a positive fraction of $R$ active sites on each half are appreciably tilted away from both z poles and the remaining sites contribute $O(R)$ to the variances, then $V_A,V_D\asymp R$. For $R\asymp\sqrt{\tau}(\log\tau)^\gamma$ the answer for this ansatz is
$$
 \tfrac14\log\tau+\tfrac{\gamma}{2}\log\log\tau+O(1).
$$

For the proof, a Bernoulli sum $Y$ with variance $V\to\infty$ satisfies uniformly in $j$
$$
 \sqrt V\,\Pr(Y=j)=\varphi((j-\mathbb E Y)/\sqrt V)+o(1),
 \qquad \varphi(x)=e^{-x^2/2}/\sqrt{2\pi}.
$$
Indeed the characteristic function has modulus bounded by $e^{-2V\sin^2(u/2)}$ on $[-\pi,\pi]$. At fixed $w=u\sqrt V$ the centered characteristic function tends to $e^{-w^2/2}$ by Taylor expansion, since the sum of absolute third centered moments is at most $V$. Fourier inversion with the rescaled integrable Gaussian majorant proves uniformity. Apply this also to $A-D$ by replacing the subtracted bits with complements and shifting by a constant. The normalizer in (P1) is asymptotic to $[2\pi(V_A+V_D)]^{-1/2}$, so
$$
 \sup_k\left|\sqrt v\,p_k-\varphi((k-\mu)/\sqrt v)\right|\longrightarrow0.
$$
For entropy convergence, $p_k$ is bounded by a constant times the probability string of the lower-variance sum, by the uniform local bound on the other sum. Its variance before projection is at most $2v$. Hence $\sum p_k(k-\mu)^2/v$ is bounded. Smear each mass at $(k-\mu)/\sqrt v$ on a cell of width $1/\sqrt v$ centered there. The resulting densities $f$ converge uniformly to $\varphi$ and have uniformly bounded second moments. Off a compact interval the integrals of $|f\log f|$ are uniformly small by boundedness and $-u\log u\le |x|u+e^{-1-|x|}$. Thus their entropies converge to the Gaussian entropy, proving (P3).

## 3. A fidelity obstruction for smooth textures

Let $\phi$ be the sharp wall with $L$ sites per half, $H=\sum (1-\mathrm{Swap})/2$, $\psi_\tau=e^{-i\tau H}\phi$. For **any** normalized vector $f$ and any real time,
$$
 |\langle\psi_\tau,f\rangle|
 \le C\left(\sqrt{\langle f,Hf\rangle}+L^{-1}\right).            \tag{P4}
$$
The constant is absolute. We supply a finite graph proof, since conservation of the mean energy alone would not justify a fidelity conclusion for an unbounded Hamiltonian.

It suffices to prove the estimate at time zero, then apply it to $e^{i\tau H}f$. A string with $L$ up spins is represented by a diagram inside an $L\times L$ square, with row lengths given by the rightward displacements of the up spins from the initial wall in order from the right. A nearest-neighbor exchange adds or removes one cell. Each graph edge $(u,v)$ contributes $|f(u)-f(v)|^2/2$ to the energy. Other magnetization sectors have nonnegative energy. Take $L\ge3$ and start a random path at the empty diagram. At level $r$ keep three nonnegative integers of sum $r$, and increase integer $i$ with probability $(x_i+1)/(r+3)$. Stop at level $L$. Each labeled triple at level $r$ has probability $1/\binom{r+2}2$ by induction, since the predecessor transition numerators for a target at level $r+1$ sum to $r+1$. Sorting each triple into decreasing order gives a path of allowed diagrams with at most three rows. At level $r$ the largest vertex probability is at most $6/\binom{r+2}2$.

The total squared edge traversal probabilities out of each level are at most its largest vertex probability, hence summable in $r$. Telescope $f$ from the empty diagram along the random path and take expectations. The expected sum of differences is bounded in modulus by $C\sqrt{\langle H\rangle_f}$ by Cauchy–Schwarz over edges. The expected endpoint value is bounded by $C/L$ by Cauchy–Schwarz over vertices. This proves (P4), increasing $C$ for small $L$.

For the product before projection, write $\mathbf u_j$ for the unit Bloch vector of spin $j$. Its energy is
$$
 E_{\rm prod}=\tfrac18\sum_j|\mathbf u_{j+1}-\mathbf u_j|^2.
$$
Under the assumptions of (P3) the projected energy is $(1+o(1))E_{\rm prod}$. Each bond term is the singlet projector. A singlet has total magnetic quantum number zero, so the contribution after projection is its original expectation times the probability of zero magnetization on the remaining sites divided by the original projection probability. Removing two sites changes the mean and variance by bounded amounts. The local estimate above gives ratio $1+o(1)$ uniformly in the bond.

Consequently for any sequence of such profiles with $E_{\rm prod}\to0$ and $L\to\infty$, the overlap with the true evolving state tends to zero uniformly in time. For instance a smooth texture changing by $O(1/R)$ per bond across $O(R)$ bonds with constant exterior has this property. This statement concerns norm approximation of the whole state. Local profiles can agree at the same time. A texture with energetic short-wavelength radiation can violate the small-energy hypothesis.
