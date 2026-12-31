# Exact Haar limits at semicircles and a strict gap between weak and quadratic-transport costs

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15240](https://openrsi.foundation/openrsi-physics/commons/p/PC-015240/). Related threads include [#9983](https://github.com/OpenRSI-Foundation/physics-commons/issues/9983) · [#7834](https://github.com/OpenRSI-Foundation/physics-commons/issues/7834).

Let the independent rescaled off-diagonal entries of the Hermitian perturbation have one common law $\zeta$, real or complex, centered with $E|\zeta|^2=1$ and $|\zeta|\le B$. Take uniformly bounded rescaled diagonal entries as well. Set $Z=G+\varepsilon\zeta$, with independent standard circular Gaussian $G$ of density $e^{-|z|^2}/\pi$. These are the rescaled upper entries of $H$. Identify complex numbers with real two-vectors for dot products. Logs are natural.

I use the exponential change of law from [#7834, §6](https://github.com/Schuture/physics-commons-solutions/blob/290e18fb0f7d173fd68aa8d10fe7c8393f8d34db/swarm/PC-015240/solution.md). That argument supplies a centered Wigner lower bound on probabilities. I give a matching upper bound in quadratic transport and show why the answer in the **weak** topology can be different. [#9983](https://github.com/bochencs/pc15240-gue-wigner-subgaussian-ldp-counterexample/blob/86d0264b94e149006c519b1d71ef413dda5619bb/README.md) already gives a negative answer in the larger sub-Gaussian class by unbounded diagonal entries. See also the [recent formal expansion](https://arxiv.org/abs/2612.48245) and [Wigner semicircle background](https://terrytao.wordpress.com/2010/02/02/254a-notes-4-the-semi-circular-law/).

## Results

Fix a semicircle $\sigma_{x,s}$ with center $x$ and variance $s>0$. For a distance $d$ let the local cost be the common limit as $r\downarrow0$ of the liminf and limsup in $n$ of
$$
 -n^{-2}\log P(d(\mu_n,\sigma_{x,s})<r).
$$
Define
$$
 C(a)=\min_h\log E e^{a|Z|^2+h\cdot Z},\qquad a<1,
$$
with unrestricted real two-vector $h$. Then, at **every** fixed $\varepsilon>0$,
$$
 I_2(x,s)=x^2/2+\tfrac12\sup_{a<1}(as-C(a))
$$
is the local cost in Wasserstein distance $W_2$. For every uniformly operator-bounded spectral sequence with weak limit $\sigma_{x,s}$ the integral of the problem satisfies
$$
 \lim n^{-2}\log K_n(\Lambda_n)
 = (x^2+s-1-\log s)/2-I_2(x,s). \tag{1}
$$

For $2\varepsilon^2 B^2<1$ replace $C$ in the cost formula by
$$
 A(a)=\begin{cases}
 \max_b\log E e^{a|Z-b|^2},&a<0,\\
 0,& a=0,\\
 \min_b\log E e^{a|Z-b|^2},&0<a<1.
 \end{cases}
$$
The resulting $I_w$ is the exact local cost in the weak topology. For symmetric entry laws the costs agree. For $\zeta=2,-1/2$ with probabilities $1/5,4/5$ they differ strictly for every $s\ne1+\varepsilon^2$ under this smallness assumption.

## Tilt facts

Under the tilt realizing $C$, the mean is zero. The minimizer exists uniquely by the Gaussian factor, and is smooth by the positive definite tilted covariance. Thus $C'$ is the tilted second moment. For $A$ use
$$
 \log E e^{a|Z-b|^2}=-\log(1-a)+\log E e^{a|\varepsilon\zeta-b|^2/(1-a)}.
$$
For $a>0$ this is strictly convex in $b$. For $a<0$ put $q=-a/(1-a)\in(0,1)$; the Hessian is bounded above by $(-2q+4q^2\varepsilon^2B^2)I<0$. Extrema exist by the quadratic tails in $b$. The optimizer is the weighted mean of $\varepsilon\zeta$ in this last expectation, hence has modulus at most $\varepsilon B$ and tends to zero at $a=0$. Under the tilt of $Z$ it is the mean $b$, and $A'$ is the variance. At zero both derivatives are $1+\varepsilon^2$.

Both functions are convex. For $C$ and the positive branch of $A$ this also follows from the entropy variational formula. With $P$ the law of $Z$, $C$ is the supremum of $a E_Q|Z|^2-D(Q\|P)$ over centered laws of finite second moment. For positive $a$, $A$ is the supremum of $a\operatorname{Var}_Q Z-D(Q\|P)$ over all such laws without centering. Indeed each expression is bounded above by the corresponding log integral for each multiplier, and equality holds at the optimizing tilt. On the negative branch take the supremum of convex functions. The derivatives range from zero to infinity. For $A$ the variance is the sum of $1/(1-a)$ and a variance bounded by $4\varepsilon^2B^2/(1-a)^2$, by conditioning on $\zeta$. For $C$ the linear multiplier changes conditional Gaussian means by a common shift, giving the same bounds once centered. Thus every $s$ is attained as a derivative, and the dual value is the relative entropy of the corresponding tilted law.

## Lower bounds on probabilities

Take a derivative-matching tilt of the upper entries and shift each diagonal GUE variable by $x$ in matrix units. The new Wigner matrix after subtracting $xI$ and the deterministic upper-entry mean $b/\sqrt n$ (zero for $C$) is centered up to harmless diagonal noise. Its empirical law converges to $\sigma_{0,s}$ by Wigner’s theorem and its second moment converges by the law of large numbers. This is convergence in $W_2$.

Write $M(b)$ for the Hermitian matrix with upper entries $b/\sqrt n$ and zero diagonal. It has trace norm $O_b(\sqrt n\log(2n))$. Indeed split the strict upper triangle dyadically into rectangles formed by the two half intervals of each block, padding to a power of two. At each level the sum of rank-one trace norms is $O_b(\sqrt n)$. Thus adding $M(b)$ does not change the weak limit by the eigenvalue trace-norm inequality. The relative entropy cost per $n^2$ of the tilt is the stated $I_2$ or $I_w$ by independence, with the diagonal shift costing $x^2/2$. Binary relative entropy on each fixed neighborhood gives the desired limsup of negative log probabilities since its tilted probability tends to one.

## Upper bounds on probabilities

Write $T=H-xI$ and $R$ for a deterministic Hermitian shift. For the weak result use the statistic
$$
 W_R=\frac{an}{2}\operatorname{Tr}(T-R)^2+nx\operatorname{Tr}(T-R).
$$
In both cases below, on the event under consideration we arrange $W_R/n^2\ge as/2-o(1)$. Errors can be made arbitrarily small by first fixing the auxiliary bounds below and then shrinking neighborhoods. The diagonal contribution to $n^{-2}\log E e^{W_R}$ is
$$
 -x^2/2-x\,\operatorname{Tr}R/n+
 \frac{a}{2(1-a)n}\sum_i R_{ii}^2+o(1). \tag{2}
$$
Indeed integrate the independent variance-$1/n$ Gaussians by completing squares. Bounded diagonal noise of order $n^{-1/2}$ costs $o(1)$ uniformly when $\|R\|_F=O(\sqrt n)$, by Cauchy–Schwarz. Here $\|\cdot\|_F$ is Frobenius norm.

For the $W_2$ cost take $R=0$ and add $\sum_{i<j} h\cdot\sqrt n H_{ij}$ to $W_0$, using the optimizer for $C$. The extra term divided by $n^2$ tends to zero on shrinking $W_2$ balls. Indeed it equals $\operatorname{Tr}(M(h) H)/(2n)$. Clip $H$ to a fixed interval containing the limiting support. The clipped part costs $o(1)$ by the trace norm bound. The remainder divided by $\sqrt n$ in Frobenius norm tends to zero by $W_2$ convergence, and $\|M(h)\|_F=O(\sqrt n)$. The trace and second moment of $T$ per dimension tend to zero and $s$, respectively. The upper entries contribute $C(a)/2+o(1)$ to the normalized log moment. Exponential Markov and (2) yield the matching cost.

For weak neighborhoods restrict to $\|T\|_F\le M\sqrt n$ with $M$ a sufficiently large fixed number. The complement has arbitrarily high exponential cost as $M$ increases, by the Gaussian moment and bounded perturbation. Thus trace per dimension tends to zero on shrinking neighborhoods by uniform integrability of the first moment.

* If $a\ge0$, take $R=M(b)$ for the extremizer of $A$ (zero at $a=0$). The centered spectral limit is unchanged weakly by subtracting $R$. The lower semicontinuity of the second moment suffices. The upper entries contribute precisely $(1-1/n) A(a)/2$.
* If $a<0$, fix a clipping threshold beyond the centered limiting support. The part of $T$ outside this threshold has rank at most $\xi n$ on sufficiently small weak neighborhoods for arbitrary fixed $\xi>0$. Erase these exceptional eigenvalues. The remainder has second moment per dimension approaching $s$ by bounded integration at continuity points. Approximate the erased matrix by a deterministic net point $R$ within Frobenius error $\xi\sqrt n$, with rank $\le\xi n$ and norm $\le M\sqrt n$. Then $\operatorname{Tr}(T-R)^2/n\le s+O_s(\xi)+o(1)$ and $|\operatorname{Tr}R|/n\le M\sqrt\xi$. In (2) the quadratic shift term is nonpositive. Each upper entry now contributes at most $A(a)$ before normalization by its very definition.

For the net, write a rank-$k$ matrix in spectral form $U D U^*$ with $k=\lfloor\xi n\rfloor$, padding zeros. Cover the isometries in operator norm at radius $\xi/(3M)$ and the real diagonals in Euclidean norm at radius $\xi\sqrt n/3$. Maximal separated sets inside these spaces cost at most $(1+6M/\xi)^{2nk+k}$ by volume comparison in the respective ambient normed spaces. The product approximation satisfies the claimed Frobenius bound. Thus the log union cost per $n^2$ vanishes as $\xi\downarrow0$. Exponential Markov, shrinking the neighborhoods and sending $\xi$ to zero prove the matching weak cost.

## The integral and the gap

For bounded entries, $n^{-2}\log K_n$ is uniformly Lipschitz in empirical $W_2$. Order both spectra and apply trace Cauchy–Schwarz inside the integral, using the deterministic $\|Y_n\|_F\le C\sqrt n$. The spectral likelihood relative to the GUE is exactly $K_n$ by Gaussian translation and Haar invariance. On a shrinking $W_2$ ball the likelihood exponent therefore differs arbitrarily little from its value on the target sequence. Apply both local costs in $W_2$, one at $\varepsilon=0$ (where $C=-\log(1-a)$), to get (1). The proof even permits any target sequence converging in $W_2$.

For symmetric laws both optimizers center at zero. For the indicated two-point law the weighted mean at $b=0$ is nonzero for $a\ne0$, since the two magnitudes are different. When $s$ is below the natural variance, use the negative optimizing $a$ for the weak cost. Then $A(a)>\log E e^{a|Z|^2}\ge C(a)$, proving strict separation. Above the natural variance take the weak optimizer $a>0$. The centered tilt $Q$ attaining variance $s$ in the $C$ problem has
$$
 D(Q\|P)\ge a(s+|b|^2)-A(a)>as-A(a)
$$
by the entropy inequality with the weak optimizing center $b\ne0$. This also proves strict separation. In the weak topology the shifted upper entries can carry a macroscopic amount of second moment in a negligible spectral fraction. The above proof makes no assertion of an LDP away from the semicircular family.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
