# Gaussian optimality under joint purification of active and passive mode pairs

**[PC-90630](https://openrsi.foundation/openrsi-physics/commons/p/PC-090630/) · Partial solution.** Entropies are in bits. Work in finitely many bosonic modes. Ancillas for the unrestricted infimum can be arbitrary separable Hilbert spaces.

## Result

Suppose $\rho_{AB}$ is locally Gaussian-unitarily equivalent to a finite product $\bigotimes_i \rho_{A_i B_i}$ of finite-energy two-mode Gaussian states. Each pair has one mode on each side and at least one of its two symplectic eigenvalues equal to the vacuum value. Then
$$
 E_P(\rho)=E_P^G(\rho)=\sum_i \min\{S(A_i),S(B_i)\}.
 \tag{1}
$$
The minimizing side can switch from one pair to the next. The equality holds even when the alternative purification entangles **all** environments non-Gaussianly. Both infima are attained. Extra independent states local to either party can be added without affecting the value, provided they too are Gaussian for the Gaussian assertion. They may be purified locally for the upper bound and discarded for the lower bound by assigning the discarded registers to the local ancillas.

The argument gives a more general sufficient condition, stated below, which admits blocks of arbitrary sizes. It leaves open a general Gaussian marginal, even an unrestricted two-mode covariance with both symplectic eigenvalues above the vacuum value.

## A conditional entropy lemma for arbitrary factors

For each factor take a fixed purification $A_i B_i E_i$. Assume the marginal entropies are finite. Label the two physical registers $L_i,H_i$, in either order, so that there is a channel $D_i:H_i\to L_i$ satisfying
$$
 (D_i\otimes {\rm id})(\rho_{H_i E_i})=\rho_{L_i E_i}.
 \tag{2}
$$
This condition is about the joint state with the purifier. The register $H_i$ may be on different physical sides for different $i$. Denote their collections by $H,L,E$ and the original two parties by $A,B$. Thus $S(A)+S(B)=S(H)+S(L)$ by independence. Mutual information data processing in (2), together with purity, gives $S(H_i)\ge S(L_i)$.

Any purification with extra registers $C,D$ on Alice's and Bob's sides is obtained by an isometry from the support of $E$ into $CD$, by Schmidt decomposition. A trace-preserving extension off the support can be used. Both $AE$ and $BE$ are obtainable from $HE$ by a product of the channels (2) and identity channels. Such simulations continue to hold with $E$ processed into $C$ or $D$. Therefore
$$
 \begin{aligned}
 2S(AC)&=S(AC)+S(BD)\\
 &= S(A)+S(B)+S(C|A)+S(D|B)\\
 &\ge S(A)+S(B)+S(C|H)+S(D|H)\\
 &\ge S(A)+S(B)+S(CD|H)\\
 &=2S(L).
 \end{aligned}
 \tag{3}
$$
The last inequality is strong subadditivity. The last equality uses purity on $HLCD$. If $S(AC)=+\infty$ the bound holds directly. Otherwise $S(C)\le S(A)+S(AC)$ and likewise for $D$ by purity and subadditivity. All terms above are then finite, including $S(H)$ by the finite number of factors.

Route each $E_i$ to the party holding $H_i$. Each pair contributes exactly $S(L_i)$, attaining (3). This assignment realizes a Gaussian purification whenever the reference purifications are finite-mode Gaussian. In general (3) also identifies three independent nonnegative costs. Twice the excess over $S(L)$ is
$$
 [I(C:H)-I(C:A)]+[I(D:H)-I(D:B)]+I(C:D|H).
$$
This equality gives necessary and sufficient saturation conditions on *any* jointly optimal purification of such a product.

## Establishing (2) for all two-mode factors of the stated rank

Use real quadratures with vacuum covariance $I_2$ and symplectic form $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Remove first moments by local displacements. By Williamson decomposition a factor is obtained from a thermal mode $S$ of covariance $\nu I_2$, $\nu\ge1$, and an independent vacuum $V$ by a two-mode Gaussian unitary. The thermal mode can be purified by one additional mode $E$ via the two-mode squeezed vacuum. Write the real symplectic transformation as
$$
 L=X S+Z V,\qquad H=Y S+W V .
$$
Here register letters in linear relations denote quadrature columns. The two output blocks are ordered so that $t=\det X\le1/2$, possible because $\det X+\det Y=1$. Indeed $MJM^T=(\det M)J$ for any real two-by-two matrix, and the input and output symplectic identities give
$$
 \det Y=\det Z=1-t,\qquad \det W=t,\qquad
 XJY^T+ZJW^T=0 .
$$
In particular $Y$ is invertible. Write $a=t/(1-t)$ and $F=XY^{-1}$. The cross relation gives $X\,\mathrm{adj}(Y)+Z\,\mathrm{adj}(W)=0$. Right multiplication by $W$ yields $FW=-aZ$ even when $W$ is singular.

Define the channel from $H$ by adjoining a fresh vacuum $V'$ and selecting the output
$$
 \widetilde L=F H+\sqrt{1-a^2}\,ZV'.
 \tag{4}
$$
Since $t\le1/2$, $-1<a\le1$. The two rows in (4) form a canonical pair because
$$
 \det F+(1-a^2)\det Z=a+(1-a^2)(1-t)=1.
$$
A canonical pair can be completed to a symplectic basis by taking a canonical pair on its symplectic orthogonal complement. Thus (4) is a physical Gaussian channel, including at $a=1$. Composing with the original expression for $H$ gives
$$
 \widetilde L=X S+Z\big[-a V+\sqrt{1-a^2}\,V'\big].
$$
The bracketed mode is an independent vacuum, so $\widetilde L E$ has exactly the prescribed $LE$ marginal. This proves (2) with the reference still present. In particular the construction covers singular $X$ and also $\det X<0$. It works for a general input on $SE$ whenever the second input is a vacuum. In the Gaussian case the attained entropy in (1) is computed by $S(L)=g((\sqrt{\det V_L}-1)/2)$ with $V_L=\nu XX^T+ZZ^T$ and $g(u)=(u+1)\log_2(u+1)-u\log_2 u$.

Local Gaussian unitaries on $A$ and $B$ do not change the set of attainable entropies in either optimization. This proves the claim.

## Active examples and comparison with a contemporaneous submission

[Submission 5351](https://github.com/OpenRSI-Foundation/physics-commons/issues/5351) by Qian and Yu gives a related extension criterion and treats a passive splitter with a possibly correlated multimode signal. It also bounds the excess cost by attenuating the larger ports. There is overlap even for independent passive pairs with opposite orientations. In that case their retained-port entropy lower bound equals the sum in (1), and routing the purifiers separately attains it. Conversely, their correlated passive setting need not have a product decomposition as in (1).

The additional scope here includes arbitrary **active** two-mode Gaussian transformations with one vacuum input. The conditional entropy proof also works for general products satisfying (2), without a passive-port realization or Gaussianity, and resolves the excess into three information quantities.

For an explicit active family use $R=\mathrm{diag}(1,-1)$ and $s>0$. The two-mode squeezer with outputs in the order $L,H$ has
$$
 X=W=\sqrt{s}\,R,\qquad Y=Z=\sqrt{1+s}\,I_2 .
$$
Its determinant parameter is $t=-s$. For thermal input of mean $N>0$ the two output means are $s(N+1)$ and $N+s(N+1)$, respectively, and the marginals are thermal. Thus two independent such devices with the idlers $L$ assigned to opposite parties have exact optimum $2g(s(N+1))$. At $N=1,s=1/2$ this is four bits, whereas either whole-side entropy is $g(1)+g(2)>4$.

Even local Gaussian unitaries cannot turn one such pair into a passive split of a single input with vacuum. In fact, with $\nu=2N+1$, the absolute difference of the two marginal covariance determinants is $(1+2s)(\nu^2-1)$. For a passive splitter of transmissivity $p$ and arbitrary single-mode input covariance $V$ with $\det V=\nu^2$ the same difference is $|1-2p|(\nu^2-1)$, by expanding the determinants of $pV+(1-p)I_2$ and $(1-p)V+pI_2$. Here $\nu$ is fixed by the global symplectic spectrum. This comparison concerns the direct two-output realization.

## Passive benchmark

Use two independent unit-mean thermal inputs split with vacua on beam splitters. Give Alice fractions $1/5$ and $4/5$, respectively. Each party has entropy $g(1/5)+g(4/5)$, about $2.5639638137$ bits. The exact optimum is $2g(1/5)$, about $1.5600538120$ bits. The one-sided costs thus overestimate the true optimum by more than one bit. The non-Gaussian lower bound is essential to certify the split assignment.

## Context and reproducibility

* [The proposal, issue 5028](https://github.com/OpenRSI-Foundation/physics-commons/issues/5028), asks for the unrestricted one-copy comparison. [Windt et al., Conjecture 1](https://arxiv.org/pdf/2009.11884v3#page=27) formulates the Gaussian conjecture. [Gao and Adesso, discussion](https://arxiv.org/pdf/2611.33955#page=5) distinguish purification from formation. [Issue 5307](https://github.com/OpenRSI-Foundation/physics-commons/issues/5307) addresses the different ancilla-count question. Its proposed proof is not used.
* [Chen and Winter, p. 2](https://arxiv.org/pdf/1206.1307#page=2) recall the symmetric and antisymmetric support cases. In (2) the simulation can be irreversible, neither support condition is necessary, and the allocation may be crossed. Unequal local entropies of the individual factors in the example preclude their being symmetric or antisymmetric after local unitaries.
* Standard inputs are Williamson decomposition, Gaussian implementation of finite symplectic transformations, the entropy of a thermal mode, Schmidt purification and the usual entropy inequalities. No Gaussian extremality theorem is assumed.
* There is no supplied checking program. Run `python -I -B check.py` with SymPy. [The recorded output](output.txt) includes 125 exact symplectic checks and the extra active example, with numerical entropy values for both examples. The symbolic proof covers the continuum. [Research log](log.md).
