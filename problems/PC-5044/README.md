# PC-5044 · Higher moments already persist at the mixing reference and survive a non-dual deformation

**The reference gate itself gives $C_1,C_2,C_3,C_4=0,4,4,36$.** At $\theta=0$ it mixes all single-site two-point functions in the stated sense, which does not imply asymptotic freeness. This already accounts for the failure of (ii). A homogeneous dimension-nine circuit exhibits the same obstruction both at this point and throughout a smooth family of nearby non-dual gates. For one fixed pair of centered Hermitian probes, either initial sublattice, every separation and every positive integer time,
$$
 C_k(t)=\left(\frac{2^k+2(-1)^k}{3}\right)^2 .
$$
This is zero for $k=1$ and positive for **every** $k\ge2$, even for odd orders. The perturbed gate cannot be written as a tensor product containing an untouched dual-unitary qutrit gate up to arbitrary separate input and output changes of basis on the two sites. There is a preserved classical algebra. This construction does not decide the separate universal stability of (i) for arbitrary observables at non-dual gates.

## Gate and two-point mixing

Use two three-state registers per site, called flag and payload. Define the two-register permutation on one register from each site by arithmetic modulo three,
$$
 P|a,b\rangle=|a+b,a+2b\rangle.
$$
The qutrit map $P$ is the linear perfect tensor of [Borsi and Pozsgay, Eq. (34)](https://arxiv.org/pdf/2201.07768), since $2b=-b$ modulo three. They discuss the non-ergodicity associated with linear dynamics. Here I evaluate the alternating moments at every order and construct an explicit deformation keeping them unchanged while ruling out a dual-unitary tensor factor by a realignment rank test.

It is unitary. Given any two of the four indices one can determine the other two uniquely, since the four linear forms are pairwise independent. Consequently **all three** reshufflings into two legs versus two legs are permutation matrices. Take $U_0=P_{\rm flag}\otimes P_{\rm payload}$, with legs regrouped by site. This is a perfect tensor in the same sense, in particular dual-unitary.

Conjugating a traceless single-site operator through this gate gives a two-site operator with zero partial trace on either site. Indeed the two complementary reshufflings give the identity contraction for each choice of the site to be traced, multiplied by the original trace. Equivalently the resulting two-site operator belongs to the tensor product of the two traceless spaces. At the next staggered layer each outermost traceless factor meets an identity on a fresh site. The same property propagates to the two new endpoints by linearity, irrespective of intervening gates. Thus after $n\ge1$ layers both ends of the width-$2n$ interval are traceless in the operator tensor expansion. Projection onto any one site is zero. This is the single-site mixing property even uniformly in space, taking the thermodynamic limit before time. It does not require a random ensemble.

## A gate family with no dual-unitary tensor factor

Define $U_\theta=U_0 R_\theta$ where $R_\theta$ is a real plane rotation by angle $\theta$ of the two basis vectors with flags $(0,0)$ and payloads $(0,0)$ and $(1,0)$, and identity elsewhere. Then $\|U_\theta-U_0\|=2|\sin(\theta/2)|$ for small angles. Use exactly this gate at every position and layer.

Write the space reshuffling as $\mathcal R_{(L,l),(R,r)}=U_{LR,lr}$ with lower-case inputs. Before rotation this is a permutation. In the changed flag block the two old nonzero entries occur in rows $(0,0),(1,1)$ of the left payload indices and columns $(0,0),(1,0)$ of the right payload indices. They acquire a factor $\cos\theta$. Two new entries of opposite signs and magnitude $|\sin\theta|$ appear in rows $(1,0),(0,1)$ in the same two columns, one each. Those new rows already have unit entries in two other distinct, unchanged columns. After independent row and column permutations the affected part therefore consists of two blocks
$$
 \begin{pmatrix}\cos\theta&0\\ \pm\sin\theta&1\end{pmatrix}.
$$
The rest is a permutation. For $0<|\theta|<\pi/2$ the rank of $\mathcal R^\dagger\mathcal R-I$ is exactly four. This excludes dual unitarity. It also excludes any factorization with a dual-unitary dimension-three factor. Its space reshuffling would preserve singular-value multiplicities in multiples of nine, including the rank of that defect. Separate one-site unitaries on the four legs merely multiply the space reshuffling by unitaries on both sides, even if they mix the two registers on a site.

## Persistent moments

Every flag configuration maps bijectively to another configuration, with a unitary on payloads conditional on that configuration. Thus every diagonal function of the flags evolves by the same linear substitution as at $\theta=0$. There is no averaging over gates. For a single output flag its backward value is a linear form in the input flags. Its support has two nonzero outer coefficients after the first layer, and these expand by one site on each side in every subsequent layer. Indeed all four entries of the substitution matrix are nonzero and the new outermost coefficient has a single parent. On a long enough chain the form therefore has at least two nonzero coefficients and is independent of **each** one-site flag under the uniform trace. This argument also works using the inverse convention for time evolution.

Take $A=B=\operatorname{diag}(2,-1,-1)\otimes I_3$ on their respective sites, with the first matrix acting on the flag. They are centered. The two evolved and static variables commute and are classically independent in the trace, so their alternating moment factorizes as claimed. In fact any one-site probe has zero connected two-point function with the evolved $A$, by first taking its diagonal flag reduction. The alternating product of centered factors would have zero trace for freely independent algebras. Part (ii) fails at the reference and continues to fail outside the dual-unitary manifold. Hypotheses assuming actual higher-order freeness at the reference point would describe a different, stronger question.

## Context and reproducibility

[Bertini, Kos and Prosen](https://arxiv.org/pdf/1904.02140) give the light-cone channel framework. [Pahari](https://arxiv.org/pdf/2607.00210) studies finite-field masking. The perfect-tensor reference and the general obstruction from commuting observables motivate the construction. The rank-four deformation and every-order memory in that deformation are the concrete tests here. [Kos, Bertini and Prosen](https://arxiv.org/pdf/2006.07304) and [Riddell et al.](https://arxiv.org/pdf/2402.19096) concern perturbative stability. The solvable environments of [Fritzsch and Claeys](https://arxiv.org/pdf/2506.11197) and [Fritzsch et al.](https://arxiv.org/pdf/2509.08060) impose different conditions.

Run `python -B -I -X utf8 check.py` with NumPy. The script uses dense gates for the three reshufflings at the reference and the defect and observable tests under perturbation. It follows the two flag endpoints for 200 layers in each parity and checks the first six moments. See [output](check_output.txt).
