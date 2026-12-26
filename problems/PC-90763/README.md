# PC-90763 · A minimum-gap estimate outside approximate one-site erasure codes

**Partial result.** In the actual continuous-disorder chain, a doublet with an extremely small splitting must, up to an explicit exceptional probability, hide *every single-site Pauli* and every random Ising bond in its two-dimensional span. This statement controls off-diagonal matrix elements as well as differences of diagonal expectations. It is uniform as the transverse-field scale goes to zero. It gives an unconditional power law through three sites and a conditional reduction for all lengths.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090763/) · [Imbrie, §1.2 and §5](https://arxiv.org/abs/1403.7837) · [De Roeck, Hannani and Huveneers, assumption 1](https://arxiv.org/abs/2612.37679). The proof below does not invoke localization. The second paper uses a different perturbation model.

## Statement

Use Pauli normalization, frozen plus ends and the independent uniform variables of the question. Write $D=2^n$ and $0<\gamma\le1$. For a pair of distinct energy levels let $P$ be their rank-two spectral projection. Put
$$
 d(P)=\max_{V\in\mathcal V}\ \inf_{b\in\mathbb R}\|PVP-bP\|,\qquad
 \mathcal V=\{X_i,Y_i,Z_i,Z_iZ_{i+1}\},
$$
including all sites and interior bonds. This depends only on the subspace. There is a numerical $C$ such that for $0<\delta<1$
$$
 \mathbb P\{\exists\ \text{pair with gap}<\delta,\ d(P)>\delta^{1/4}\}
 \le C n 4^n\delta^{1/4}.                                      \tag{1}
$$
The same bound with adjusted constants holds for independent variables supported on $[-1,1]$ with density at most $\rho_0$. On the complementary event each close pair has single-site reduced states differing by at most $2\sqrt3\,\delta^{1/4}$ in trace norm for *any two unit vectors in its span*, by the Bloch representation. This includes coherent superpositions. No condition is placed on pairs with larger gaps.

## Two one-parameter estimates

Fix all variables except a variable $x$ of density at most $\rho_0$, and write $H=H_0+x a V$, $\|V\|\le1$, $a>0$. The full discriminant is nonzero as a polynomial: set the transverse terms and bonds to zero and take distinct binary-weight fields. Thus for almost every slice only finitely many points fail simplicity. On simple intervals use the ordered eigenvectors $u_i$ and $V_{ij}=\langle u_i,V u_j\rangle$.

* Longitudinal test. The slope of the difference $E_j-E_i$ is $a(V_{jj}-V_{ii})$. At almost every $s>0$ the equation for all differences simultaneously is
$$
 \det(H\otimes I-I\otimes H^{\mathsf T}-sI)=0 .
$$
As a polynomial in $x$ its degree is at most $D^2$. It cannot vanish identically except at the finitely many differences at $x=0$. Roots count multiplicity at least equal to the dimension of the kernel, by expanding the determinant in kernel columns at a root. The one-dimensional change-of-variables formula with multiplicity, summed over the positive differences, therefore yields
$$
 \mathbb P_x\{\exists i<j:\ 0<E_j-E_i<\delta,\ |V_{jj}-V_{ii}|>\eta\}
 \le \rho_0 D^2\delta/(a\eta).                                 \tag{2}
$$
Zero-slope intervals contribute nothing. The counting already includes all pairs.

* Transverse test. The sum $F_k$ of the lowest $k$ levels is concave, since it is the minimum of the trace over rank-$k$ projections. Its slopes lie between $\pm ak$. Differentiating the eigenvector equation twice in the energy calculation gives
$$
 -F_k''=2a^2\sum_{i\le k<j}|V_{ij}|^2/(E_j-E_i).
$$
Terms with both indices below the cut cancel. The integral of the displayed nonnegative function is at most $2ak$, since any singular part of the negative second derivative adds positive mass. Sum over $k=1,\ldots,D-1$. Every pair occurs at least once. Thus
$$
 \mathbb P_x\{\exists i<j:\ 0<E_j-E_i<\delta,\ |V_{ij}|>\eta\}
 \le \rho_0 D(D-1)\delta/(2a\eta^2).                            \tag{3}
$$
An avoided crossing with small diagonal slope is expensive in this second estimate.

## Uniformity and the missing Pauli

Set $u=\delta^{1/4}$. If $\gamma<u$, the perturbation of the diagonal Hamiltonian has norm at most $n u$. A gap below $\delta$ forces some distinct classical configurations within $\delta+2nu$. Conditional on all fields except a differing site, their energy difference has slope two in that field. A union bound proves (1) in this range, even without the restriction on $d$.

Otherwise $a\ge u$ for every random direction $Z_i,X_i,Z_iZ_{i+1}$. Use (2)–(3) with $\eta=u/2$ and sum over at most $3n$ directions. On a doublet the squared distance to scalars is $(V_{ii}-V_{jj})^2/4+|V_{ij}|^2$. The probability cost is at most a constant times $\rho_0 nD^2 u$. The remaining $Y_i$ has no random coefficient. Instead,
$$
 [H,Z_i]=-2i\gamma\Gamma_i Y_i .
$$
Discard the event $\min_i|\Gamma_i|<u$, of probability at most $2n\rho_0u$. In the energy basis the diagonal of $Y_i$ vanishes and its off-diagonal entry in a close pair has magnitude at most $\delta/(2u^2)\le u/2$. This proves (1).

## An unconditional consequence and a limitation

For $n\le3$ there is a universal $d_*>0$ with $d(P)\ge d_*$ on every two-plane. Here is a short proof. If an exact plane existed, pad to three sites with fixed pure qubits. Entangle an orthonormal basis of the plane maximally with a reference qubit $R$. Scalar compression of every one-site operator is equivalent by testing matrix entries to $\rho_{Ri}=\rho_R\otimes\rho_i$. For the other two sites $j,k$, purity and subadditivity give, in bits,
$$
 1+S(i)=S(jk)\le S(j)+S(k).
$$
Summing over the three sites forces all three single-site entropies to be one. Every pair of the four qubits is maximally mixed, including complementary pairs by purity. This is impossible: for the pure density matrix $\rho$, the spin flip gives
$$
 0\le\operatorname{Tr}(\rho\,Y^{\otimes4}\rho^{\mathsf T}Y^{\otimes4})
 =\sum_{S\subseteq[4]}(-1)^{|S|}\operatorname{Tr}\rho_S^2
 =1-2+6/4-2+1=-1/2.
$$
The identity follows by expanding the tensor product of the one-qubit map $M\mapsto I\operatorname{Tr}M-M$. Compactness of the three Grassmannians now gives the positive constant. For $\delta^{1/4}<d_*$, (1) bounds every small gap. The remaining range follows by increasing the constant.

For longer chains, arbitrary subspaces can defeat the criterion. For instance take the two normalized cats on complementary computational words from the pairs $0000,1111$ and $0101,1010$, then rotate every spin by a Hadamard. Before rotation each single Pauli compresses to zero. An adjacent $XX$ cannot connect words of the code, so after rotation all required $ZZ$ also compress to zero. This example need not be a spectral doublet of the random Hamiltonian.

For general $n$, the requested limited level attraction would follow if the probability of a close pair satisfying all scalar-compression tests were at most $C_1^n\delta^\nu$ for some fixed $\nu>0$. Conversely the full estimate implies this restricted one. This identifies a residual event, without estimating its probability. In particular, a bound on the magnetization of a typical state is insufficient to control the minimum over the spectrum. The result does not establish Imbrie's A2 or full localization.

## Verification

Run `python -B -I -X utf8 check.py` with NumPy. [Checks](check.py) compare concavity curvature against eigenvalue finite differences, test the commutator on a disordered chain, and verify the four-site obstruction and the spin-flip expansion. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
