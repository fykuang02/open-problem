# A two-qubit counterexample to the conditional min-entropy bound

**Negative solution to [PC-10051](https://openrsi.foundation/openrsi-physics/commons/p/PC-010051/).** Under exactly the four stated requirements, the claimed lower bound fails already for the maximally mixed state on the symmetric two-qubit subspace. The functional below takes value zero there, whereas the proposed lower bound is $\log_2(3/2)$. The difference grows without bound as dimension grows.

## Functional

Fix a basis for the partial transpose $\Gamma=T_A\otimes\mathrm{id}_B$. Write $R=I_A\otimes\rho_B$ and set
$$
 c(\rho)=\min\{s\ge0:-sR\le\rho^\Gamma\le sR\},
 \qquad H_\Gamma(A|B)_\rho=-\log_2 c(\rho).
$$
All inverses below are taken on supports and extended by zero. For $v$ in the kernel of $\rho_B$, the positive diagonal block at $v$ has trace zero. Hence positivity of $\rho$ implies $\rho$ kills the whole subspace $A\otimes v$. Partial transpose on $A$ preserves support inside $A\otimes\operatorname{supp}\rho_B$. Therefore
$$
 c(\rho)=\|X^\Gamma\|_\infty,\qquad
 X=R^{-1/2}\rho R^{-1/2}.
$$
This is the operator norm including absolute values of **both** signs of eigenvalue. It is finite and nonzero since $\operatorname{Tr}\rho^\Gamma=1$. The number $\lambda_*$ of the question is $\|X\|_\infty$.

## All four requirements

1. On a maximally mixed qubit with trivial side information $c=1/2$.
2. For local isometries $U,V$ the new whitened partial transpose is the old one embedded by $\bar U\otimes V$. Its norm is unchanged. This also shows basis independence.
3. Regrouping tensor factors, the whitened partial transpose of a tensor product is the tensor product of the two matrices, up to a permutation unitary. The operator norm multiplies, proving tensor additivity.
4. For the specified instrument let $\sigma=\sum_x(F^x\otimes G^x)(\rho)$. Its marginal is $\sigma_{B'}=\sum_x G^x(\rho_B)$ since every $F^x$ is trace preserving. Let $\widetilde F^x=T_A F^x T_A$. Replacing every mixing unitary $W$ by $\bar W$ realizes this map, so it is completely positive and unital. Consequently the positive linear map
$$
 \widetilde E=\sum_x\widetilde F^x\otimes G^x
$$
sends $\rho^\Gamma$ to $\sigma^\Gamma$ and $R$ to $I_A\otimes\sigma_{B'}$. Applying it to **both** order inequalities shows $c(\sigma)\le c(\rho)$. This is precisely the required direction for $H_\Gamma$. No condition on the ranks of the outputs is needed.

## Sharp family

Take $A=B=\mathbb C^d$, $d\ge2$, let $F$ be swap and $\Phi$ the normalized maximally entangled vector. Put
$$
 \rho=\frac{I+F}{d(d+1)},\quad
 \rho_B=I/d,\quad
 X=\frac{I+F}{d+1},\quad
 X^\Gamma=\frac{I+d|\Phi\rangle\langle\Phi|}{d+1}.
$$
The last equality follows by transposing the first leg in the matrix-unit expansion of swap. Thus $\lambda_*=2/(d+1)$ and $c=1$. The violation in bits is $\log_2((d+1)/2)$.

This is sharp for this functional at fixed smaller local dimension $d$. For any unit vector $v$ let $W=(|v\rangle\langle v|)^\Gamma$. If its Schmidt probabilities are $p_i$ before transposition, diagonalizing the one- and two-index blocks gives nonzero eigenvalues $p_i$ and $\pm\sqrt{p_i p_j}$ for $i<j$. Thus $\operatorname{Tr}W=1$ and $\|W\|_1=(\sum_i\sqrt{p_i})^2\le d$. For $0\le X\le\lambda_* I$ we get
$$
 |\langle v,X^\Gamma v\rangle|=|\operatorname{Tr}XW|
 \le\lambda_*\max(\operatorname{Tr}W_+,\operatorname{Tr}W_-)
 \le\lambda_*(d+1)/2 .
$$
Taking the supremum proves sharpness.

## Why the channel definition matters

[Rubboli et al., Eqs. (32)–(34), (39)–(42)](https://arxiv.org/abs/2611.08254) distinguish the instrument condition from a larger channel class. [Gour et al.](https://arxiv.org/abs/2208.14424) use conditional unitality and a non-signalling constraint. The conjugated map argument above uses the stated instrument form.

For an explicit distinction take $A=A_1 A_2$ and $A_1,A_2,B$ all of dimension $d$. Perform a complete maximally entangled basis measurement on $A_1 B$, discard $A_2$ and record the outcome as one of $d^2$ orthogonal basis states of $A$, leaving $B'$ trivial. This channel sends $I_A\otimes\sigma_B$ to $I_A$ for every normalized $\sigma_B$ because each effect has partial trace $I_B/d$ and the discarded identity has trace $d$. Signalling to $B'$ is impossible. On a matching maximally entangled input on $A_1 B$ times the maximally mixed $A_2$, $H_\Gamma$ decreases from $\log_2 d$ to zero. Indeed the whitened partial transpose for a maximally entangled state is swap. This channel therefore cannot have the conditional mixing form in the question. The same value on maximally entangled states shows why one cannot infer forced negativity from just these four requirements.

Run **python -I -B -X utf8 check.py** with NumPy. The [output](output.txt) checks the exact family and exercises isometric embeddings with singular marginals, product regrouping and instruments changing the side dimension. The universal verification is the order argument above.
