# Balanced noise screens the bulk of the interacting boundary-loss chain

[PC-6857](https://openrsi.foundation/openrsi-physics/commons/p/PC-006857/). I address the noise side of the question of [Kashyap et al.](https://arxiv.org/pdf/2404.11081), Fig. 7 and the accompanying discussion. For **every** fixed $\delta>0$ and fixed finite $h,\gamma,U$, any stationary state has exponentially small occupation covariance for pairs receding into the bulk in proportion to their separation. This holds for arbitrary end-loss rates. I also give finite-chain certificates at two positive noise rates and at zero noise. The ideal interacting phase diagram remains open.

Use $\mathcal D_a(\rho)=a\rho a^\dagger-\{a^\dagger a,\rho\}/2$ and add $\delta(\mathcal D_{a_j}+\mathcal D_{a_j^\dagger})$ at each site. The nearest-neighbor Hamiltonian is as in the question, with the Hermitian conjugate of the entire parenthesis included, so real $U$ gives coefficient $2U$ on $n_jn_{j+1}$.

## 1. Explicit bulk bound

For $x\ne y$ choose any integer $R\ge1$ strictly smaller than the distance of both sites to the nearer end. Set
$$
b=\max(4|h|+4\delta,\ 4(1+|\gamma|+|U|)),\qquad
t=R/(10 e b),\qquad
B_R=4bt\,e^{-R/2}+\sqrt{2(4R+2)\log 2}\,e^{-\delta t/2}.
$$
Then
$$
|\operatorname{Cov}(n_x,n_y)|\le \tfrac12\min(1,B_R).
$$
Thus an algebraic lower bound $cR^{-\nu}$ at such points along a sequence of longer chains, with bounded parameters and bounded $\delta$ possibly varying, requires $\delta=O((\log R)/R)$. This follows by absorbing the first exponential term and taking logs. This is a necessary condition for retaining a signal of that size. It gives no guarantee at smaller noise. It does not bound correlations between the two ends.

**Local entropy estimate.** Delete bonds crossing the boundary of the union $\Lambda$ of the radius-$R$ neighborhoods of the two sites. This set has $m\le4R+2$ modes and contains neither end. On its even observables the cut dynamics is exactly the isolated evolution. In the finite CAR algebra of $\Lambda$ take Majoranas $c_{j1}=a_j+a_j^\dagger$, $c_{j2}=i(a_j^\dagger-a_j)$, and define $E_i(\rho)=(\rho+c_i\rho c_i)/2$ for each Majorana. The noise is $\delta\sum_{i=1}^{2m}(E_i-I)$. Conjugations by different Majoranas commute as maps since the signs cancel. Their product of pinchings is the projection onto the joint commutant, hence sends states to $\tau=I/2^m$ because the Majoranas generate the full matrix algebra.

Write $D$ for quantum relative entropy in nats. The pinching identity gives $D(\rho\|E_i\rho)=S(E_i\rho)-S(\rho)$, where $S$ is von Neumann entropy. Apply the pinchings successively. By data processing under preceding pinchings and commutation, the entropy gain at step $i$ is bounded above by $D(\rho\|E_i\rho)$ for the initial state. Their sum thus dominates $D(\rho\|\tau)$. The Hamiltonian contributes zero entropy derivative. Each pinching term contributes at least its entropy gain times $\delta$ by concavity along the segment. Hence
$$
D(\rho_t\|\tau)\le e^{-\delta t}m\log 2 .
$$
One may start with a small admixture of $\tau$ and pass to the limit for singular states. Quantum Pinsker gives an expectation bound $\sqrt{2m\log2}\, e^{-\delta t/2}$ for any traceless observable of norm at most one. No assumption on the state before restriction is needed.

**Cost of cutting.** This follows the local propagation method of [Barthel and Kliesch](https://arxiv.org/abs/1111.4210). Here are details to cover the odd jump operators. Denote Heisenberg terms for the cut interior by $L_Y$, grouping each on-site field with its two jumps and each bond as one term. Their induced operator norms are at most $b$, by the commutator and dissipator triangle bounds. A term on disjoint support annihilates an even local observable, and two disjoint terms commute as superoperators. For two odd jumps the signs from the two sides of the observable cancel, and the anticommutator factors are even. Thus even observables in $\Lambda$ evolve there on their own in the cut system, regardless of the exterior.

Let $T_s$ denote that interior Heisenberg evolution, extended using those terms on the whole chain. For even $A$ of norm one supported on the probe sites define $f_Z(s)=\|L_Z T_s A\|/\|L_Z\|$ for nonzero terms, also allowing a deleted bond as the initial $Z$. Separate the terms disjoint from $Z$ in the differential equation for $L_Z T_s A$. They generate a unital completely positive contraction and commute with $L_Z$. Variation of constants gives
$$
f_Z(s)\le f_Z(0)+\sum_{Y:Y\cap Z\ne\emptyset}\|L_Y\|\int_0^s f_Y(u)\,du.
$$
Here $f_Z(0)\le1$ and vanishes away from the probes. Each term meets at most five terms, and a deleted bond takes at least $R$ steps of overlap to meet a probe. Iteration, using $f_Y\le1$ for the remainder, yields $\sum_{j\ge R}(5bs)^j/j!\le e^{5ebs-R}$ as a bound at a deleted bond. Duhamel comparison with the full dynamics costs at most $4bt e^{5ebt-R}$ because there are at most four deleted bonds and the full dynamics is contractive. This explains why no end-rate constant occurs.

Use stationarity of the full state to combine the two estimates for $A=2n_x-1$, $2n_y-1$ and their product, each traceless and norm one. Each expectation has absolute value at most $\min(1,B_R)$. Subtracting the product of the means and dividing by four proves the bound.

## 2. Direct certificates on an interacting finite chain

An observable-specific estimate can be much tighter on a small chain. At reference noise $\delta_0$ let $F=F^\dagger$ and $c$ approximate the dual equation
$$
L_{\delta_0}^* F + c I = O ,
\qquad L_\delta=L_0+\delta\mathcal N .
$$
If the residual has operator norm at most $r$ and $\|\mathcal N^*F\|\le s$, every stationary state at noise $\delta$ satisfies
$$
|\langle O\rangle_\delta-c|\le r+s|\delta-\delta_0|.
$$
This is just evaluation in the state, even if the dynamics has multiple fixed points. Sum the three error bounds for $n_x,n_y,n_xn_y$ to bound covariance error about $c_{xy}-c_xc_y$, since the single-site means and the computed single-site centers lie in $[0,1]$.

For $n=5$, $x=2,y=4$, $h=1/4$, $U=\gamma=1/2$ and $\Gamma_L=\Gamma_R=1$, the following are outward intervals for $10^8\operatorname{Cov}(n_x,n_y)$.

| Noise at each site per jump | Lower | Upper |
|---|---:|---:|
| $0$ | 107572 | 107578 |
| $1/200$ | 59010 | 59017 |
| $1/100$ | 7949 | 7956 |

Even on this short chain one-percent noise suppresses the signal by more than 92 percent. This effect at a particular parameter point does not diagnose a phase. The ideal-center error bound alone would lose the sign at these noise values. Solving the dual equations at each of the three centers avoids this weakness.

Run `python -I -B -X utf8 check.py` with NumPy and SciPy to reproduce [output.txt](output.txt). Sparse complex solves supply candidates only. The code rounds each Hermitian witness and center to denominator $2^{32}$, then computes the doubled residual in integer arithmetic, clearing the noise denominator. The operator bound is the maximum row sum with $|\Re z|+|\Im z|$ in place of $|z|$ for the Hermitian residual. The jump matrices are signed partial permutations, $|2H_{ij}|\le16$, and each scaled witness component is checked below $2^{40}$. With dimension 32, two boundary jumps, ten noise jumps and noise denominator at most 200, each row of $2H$ has absolute sum at most $16+4\cdot2=24$ by nearest-neighbor structure, so the valid row-sum bound is $2\cdot32\cdot[200(2\cdot24+8+4)+40]2^{40}<2^{63}$. The sparse floating-point fit is never used as the verdict. Small changes in its last bits may change intermediate rationals. The intervals can be checked from the resulting residuals.
