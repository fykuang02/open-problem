# Coherent sums of two arbitrary Slater determinants

Every normalized superposition of **two** 224-particle Slater
determinants on the H2 torus, including its norm limits, satisfies
$$
                           E/V>-0.733008 .
$$
The orbitals can mix sites and spins. There is no bound on the number
of nontrivial principal angles. The proof allows arbitrary complex
relative coefficients, including destructive interference. It does
not cover superpositions of two arbitrary correlated wave functions.

## One electron per orbital pair

Use a singular value decomposition of the occupied-space overlap matrix
to choose orthonormal orbital systems $u_i,v_i$ with
$\langle u_i,v_j\rangle=c_i{\bf1}_{i=j}$, $0\le c_i\le1$.
Absorb determinant phases into the coefficients. The spans of
$(u_i,v_i)$ for distinct $i$ are orthogonal. Complete any parallel
pair to a two-dimensional space with a vacant orbital. This is
possible since $2\cdot224\le512$. The wedge in increasing order
identifies the space with one electron in each of these subspaces
with a tensor product of qubits. Write
$$
 \psi=(\alpha\bigotimes_i u_i+\gamma\bigotimes_i v_i)/\sqrt Z,
 \quad |\alpha|^2+|\gamma|^2=1,\quad a=2|\alpha\gamma|,
 \quad d=|\alpha|^2-|\gamma|^2,
$$
$$
 P=\prod_i c_i,\quad Z=1+2P\operatorname{Re}(\alpha\bar\gamma)>0,\quad
 s_i=\sqrt{1-c_i^2}.
$$
Use $P_i$ or $P_{ij}$ for the product **omitting** those indices,
including when some overlaps vanish. If $P=1$ the nonzero vector
is one determinant. Otherwise $Z\ge 1-P>0$.

Let $\rho_i,\rho_{ij}$ be the qubit marginals. The fermionic one-body
matrix consists of the $\rho_i$ and vacant modes. The compression of
$D$ to this tensor product is a sum of positive two-qubit operators
$V_{ij}$, $i<j$. Indeed the on-site pair annihilator removes electrons
from two distinct subspaces. Different sets of removed subspaces
produce orthogonal vectors. For a fixed pair of subspaces the ordering
sign is common to all internal choices. Each site contributes the
matrix $\overline m m^{\mathsf T}$ for the column $m$ of the
two-orbital annihilation minors. Consequently
$T_{ij}=\operatorname{Tr}V_{ij}$ is the sum of their squared moduli,
as in (4) of [AGP.md](AGP.md) before the factor $1/2$. Thus
$$
 T_{ij}=T_{ji}\ge0,\qquad \sum_{j\ne i}T_{ij}\le 2.                                    \tag{1}
$$
Vacant pairs can be added for the row-sum estimate. A product of
qubit states, even mixed, is a mixture of Slater determinants by
independent spectral decompositions. Its energy per site is at least
$B_0=B(1.90466341,b;7/8)$ with the first weights in [WICK.md](WICK.md).
The comparison below uses only this restricted interaction.

## A pair-dependent pure-state ensemble

Tracing out the other qubits gives the two branch projectors on
$u_i u_j,v_i v_j$ with weights $|\alpha|^2,|\gamma|^2$ and cross
coefficient $\alpha\bar\gamma P_{ij}$, all divided by $Z$.
Use two pure vectors in this span with coefficients $A,B$ satisfying
$$
 |A|^2+|B|^2=1,\quad A\bar B=\alpha\bar\gamma P_{ij},\quad
 |A|^2-|B|^2=\pm\sqrt{1-a^2P_{ij}^2}.
$$
The two squared norms before normalization are $Z$. Choose the sign
with probabilities giving mean imbalance $d$, possible because
$d^2=1-a^2$. This realizes $\rho_{ij}$. For either pure state the
product of its Schmidt coefficients is
$\kappa_{ij}=a P_{ij}s_i s_j/(2Z)$, by the determinant of its
coefficient matrix in orthonormal local bases. If $\omega$ is
this pure state and $\omega_i,\omega_j$ its marginals, then
$$
 \lambda_{\max}(\omega_i\otimes\omega_j-\omega)
       =\kappa_{ij}-\kappa_{ij}^2.
$$
Indeed in Schmidt coordinates the four eigenvalues are
$\kappa_{ij}^2,\kappa_{ij}^2,-\kappa_{ij}^2\pm\kappa_{ij}$.
Here $0\le\kappa_{ij}\le1/2$. In this ensemble only the imbalance varies. The change of a marginal
from its mean is the change of imbalance times $L_i/(2Z)$ with
$L_i=|u_i\rangle\langle u_i|-|v_i\rangle\langle v_i|$,
$\|L_i\|=s_i$. Hence
$$
 \mathbb E(\omega_i\otimes\omega_j)=\rho_i\otimes\rho_j+
     \frac{a^2(1-P_{ij}^2)}{4Z^2} L_i\otimes L_j .               \tag{2}
$$

## A single product ensemble matching every one-body expectation

The pair decompositions in (2) need not come from one common
ensemble. Instead choose a binary variable $b$ with values
$\pm\sqrt{1-a^2P^2}$ and mean $d$. Define
$$
 f_i=\frac{1-P_i^2}{1-P^2},\qquad b_i=d+f_i(b-d),\qquad
 \tau_i(b)=\rho_i+\frac{b_i-d}{2Z}L_i .
$$
Each $0\le f_i\le1$. By convexity,
$$
 b_i^2\le (1-f_i)d^2+f_i b^2=1-a^2 P_i^2 .
$$
Consequently each $\tau_i$ is a density matrix. Indeed in the
two-column representation by $u_i,v_i$ its coefficient matrix has
diagonal $(1+b_i,1-b_i)/(2Z)$ and off-diagonal
$\alpha\bar\gamma P_i/Z$. The displayed bound implies positivity,
and the trace is unchanged because $\operatorname{Tr}L_i=0$.
A parallel pair causes no problem. The mixture
$\tau=\mathbb E_b\bigotimes_i\tau_i(b)$ is a mixture of determinants
with exactly the original one-body matrix, hence the same kinetic
energy. All complementary modes stay vacant.

The common imbalance covariance is
$$
 \operatorname{Cov}(b_i,b_j)
   =a^2\frac{(1-P_i^2)(1-P_j^2)}{1-P^2}.
$$
Subtract the covariance $a^2(1-P_{ij}^2)$ of (2). With
$r=P_{ij}^2$, $x=c_i^2$, $y=c_j^2$, the identity
$$
 (1-rx)(1-ry)-(1-r)(1-rxy)=r(1-x)(1-y)
$$
shows that the difference is $a^2 P_{ij}^2 s_i^2 s_j^2/(1-P^2)$.
After multiplying by $L_i\otimes L_j/(4Z^2)$ its operator norm
is at most $\kappa_{ij}^2$, since
$1-P^2\ge\max(s_i^2,s_j^2)\ge s_i s_j$.
Combining with the pure-state eigenvalue above yields
$$
 \lambda_{\max}(\tau_{ij}-\rho_{ij})
 \le(\kappa_{ij}-\kappa_{ij}^2)+\kappa_{ij}^2=\kappa_{ij}.       \tag{3}
$$

## Summing over pairs

Take independent Bernoulli trials with success probabilities $c_i$
and let $A$ be the set of failures. Since $s_i s_j\le 1-c_i c_j$
by Cauchy-Schwarz,
$$
 s_i s_j P_{ij}\le\Pr(\varnothing\ne A\subseteq\{i,j\}).
$$
For any nonempty $A$, the unordered pairs containing it share any
chosen element of $A$. Their weights $T_{ij}$ sum to at most two
by (1). Averaging over $A$ gives
$$
 \sum_{i<j}T_{ij}s_i s_jP_{ij}\le 2(1-P).
$$
Positivity of $V_{ij}$ and (3) now give
$$
 \langle D\rangle_\tau-\langle D\rangle_\psi
 \le\sum_{i<j} T_{ij}\kappa_{ij}
 \le a(1-P)/Z\le1 .
$$
In particular the replacement costs at most one expected double
occupancy **in total**. This statement holds on any number of sites
when the principal pairs can be completed. In the H2 sector,
$$
 E/V\ge B_0-8/256>-0.733008 .
$$
The last strict comparison is checked in [check_two.py](check_two.py).
The uniform bound holds for limits even if $Z$ tends to zero along
the sequence.
