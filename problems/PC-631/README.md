# PC-631 · A temperature reduction with a microscopic dissipation estimate

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

For [PC-631](https://openrsi.foundation/openrsi-physics/commons/p/PC-000631/) I obtain a finite-size reduction. At macroscopic distinct interior sites $i,j$,
$$
 N\,{\rm Cov}(e_i,e_j)=(T_L-T_R)^2 N D_{ij}+O_{K,\lambda,\gamma,T_L,T_R,x,y}(N^{-1/18}).
$$
Here $D$ is a single-temperature **matrix of random bath fractions** defined below. I give a fluctuation source bound independent of a continuum limit. The limiting shape and amplitude of $ND$ remain open. This addresses the microscopic part left by [#17](https://openrsi.foundation/openrsi-physics/commons/r/PCR-17/) in the setting of [Kundu et al.](https://arxiv.org/abs/1808.10870).

### Conditional covariance

Work on the space of momenta and stretches $r_i=\sqrt K(q_{i+1}-q_i)$, $0\le i\le N$, with zero total stretch. Let $P$ be its orthogonal projection. Between momentum swaps the drift is
$$
 A=\begin{pmatrix}-\lambda E&-B^*\\B&0\end{pmatrix},\qquad (Bp)_i=\sqrt K(p_{i+1}-p_i),
$$
with exterior momenta zero and $E=E_1+E_N$ the sum of the endpoint momentum projections. Write $S_l$ for adjacent swap matrices and $U(t,s)$ for the unforced propagator. It contracts norms. A no-swap unit interval gives strict contraction on the physical subspace by observability of endpoint momenta (zero dissipation forces every velocity to vanish successively, then every stretch). Independent no-swap intervals thus give exponential mean-square decay at fixed $N$. Define
$$
 C=2\lambda \int_{-\infty}^0 U(0,s) E_1 U(0,s)^* ds .
$$
The other bath yields $P-C$ by differentiating $U(0,s)P U(0,s)^*$ in initial time, so $0\le C\le P$. Conditional on swap history the stationary vector is centered Gaussian with covariance $T_RP+(T_L-T_R)C$ by integration of the two independent noises.

For $A_i$ projecting onto $(p_i,r_i)$ put
$$
 D_{ij}=\tfrac12\mathbb E\|A_i C A_j\|_F^2+
 \tfrac14 {\rm Cov}({\rm tr}(A_i C),{\rm tr}(A_j C)).
$$
Wick contraction for $i\ne j$ gives exactly
$$
 {\rm Cov}(e_i,e_j)=(T_L-T_R)^2D_{ij}
 +\frac{T_R^2}{2(N+1)^2}
 -\frac{T_R(T_L-T_R)}{N+1}\,\bar C_{r_i r_j},
 \qquad\bar C=\mathbb E C.
$$
The last term needs a pointwise estimate.

### Exchange dissipation

Let $j_*=1-\bar C_{p_1p_1}=\bar C_{p_Np_N}$ by energy balance. The mean satisfies
$$
 A\bar C+\bar C A^*+2\lambda E_1+\gamma\sum_l(S_l\bar C S_l-\bar C)=0.
$$
Pairing with $\bar C$ gives
$$
 \gamma\sum_l\|S_l\bar C S_l-\bar C\|_F^2
 =4\lambda\,{\rm tr}(E_1\bar C-E\bar C^2)\le4\lambda j_*.
$$
This is also the total squared jump source for centered covariance fluctuations. Indeed, writing $\Delta_l=S_l\bar C S_l-\bar C$, the covariance of the vectorized centered matrix is
$$
 \gamma\sum_l\int_0^\infty
 \mathbb E\left[\operatorname{vec}(U(t,0)\Delta_l U(t,0)^*)
 \operatorname{vec}(U(t,0)\Delta_l U(t,0)^*)^*\right] dt.
$$
This follows by differentiating its second moment between jumps and applying the swap rule at jumps. The mixed terms with one deterministic increment vanish by centering. The resulting linear equation is inverted by the homogeneous second-moment semigroup, convergent at each finite length by contraction.

Write $\bar C=\left(\begin{smallmatrix}P_p&R\\R^*&Q\end{smallmatrix}\right)$. The dissipation controls the sum of squared differences of consecutive rows of $R$ by $C_0j_*$ and $\|R\|_F^2\le 2N$. For each column the squared maximum is bounded by $N^{-1}\|r\|^2+2\|r\|\|\nabla r\|$ by telescoping squares. Thus the mean over columns of those maxima squared is $O(N^{-1}+\sqrt{j_*/N})$. The energy current across bond $i$ is
$$
 \lambda j_*=-\tfrac{\sqrt K}{2}(R_{i,i}+R_{i+1,i})
 +\tfrac{\gamma}{2}[(P_p)_{ii}-(P_p)_{i+1,i+1}],
$$
using the symmetric bond assignment. Averaging over interior bonds and telescoping gives $j_*\le C(N^{-1/2}+(j_*/N)^{1/4})$, hence $j_*=O(N^{-1/3})$.

The stretch-momentum block equation gives $Q B=B P_p-\lambda R^* E+\gamma R^*\sum_l(S_l-I)$, with the last sum taken on momentum coordinates. Away from endpoint columns and the diagonal, the first term on the right is a single off-diagonal row difference of $P_p$ and the last uses two row differences of $R$. All are $O(\sqrt{j_*})$ by the exchange estimate. Consequently, in any macroscopic interval of columns separated from $i$ and the boundaries, consecutive $Q_{ij}$ differ by $O(N^{-1/6})$. Their row has Euclidean norm at most one, so averaging on $\lfloor N^{1/9}\rfloor$ nearby columns gives $Q_{ij}=O(N^{-1/18})$. This gives the announced error $O(N^{-1/18})$. The remaining task is to evaluate the centered matrix propagator and the squared mean terms in $D_{ij}$ on the scale $1/N$.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
