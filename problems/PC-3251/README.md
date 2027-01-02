# Quenching an elastic molecular glass with paired sliders

**[Updated version · 2027-01-02](review-19597/README.md)** · [Revision log](review-19597/log.md)

The earlier version follows for reference.


## What the construction gives

I construct a class of three-dimensional molecular glasses with disordered prestress. Softening comes from near cancellation of a geometrical stiffness and a small force imbalance. The local relaxed stiffness law follows from two molecular parameters. A coupling to the surrounding particles gives a displacement tail of order $r^{-2}$. For this branch I get

* a fourth-power frequency density with an explicit coefficient in the **statically relaxed** core problem,
* nonzero weight on the same cores in a shrinking frequency band of the **full** mechanically stable Hessian, with no assumed separation from phonons.

An individual eigenvector need not survive hybridization. I use a quasilocalized excitation in the sense of a normalized localized displacement with an elastic tail, a small Rayleigh quotient, and substantial spectral weight close to that scale at its core.

The soft potential argument and the distinction between vibrations and other probes of localized excitations are reviewed by [Lerner and Bouchbinder](https://arxiv.org/pdf/2108.13859). See also their [test of heterogeneous elasticity](https://arxiv.org/abs/2405.07851), [finite-size studies of extremal frequencies](https://arxiv.org/abs/1604.05187), and the [mean-field glass calculation](https://arxiv.org/abs/2611.27564). The fourth power itself is familiar. The point here is a solvable realization with a specified microscopic spring law, an equilibrium particle quench, and a full spectral inequality.

## Interactions and preparation

Take a smooth glass-forming host potential $V_L$ of $N$ centers $X_i$ in a periodic cube of side $L$ at fixed density. It can be a mixture. Assume translation invariance and condition the host inherent structures on being disordered stable minima with positive Hessian on the translation-free subspace. For uniform tail estimates suppose the number of centers per unit cube has a common bound in the sequence studied. No gap above translations uniform in size is required.

Give each molecule two parallel sliding particles on fixed guides in the molecular frame, with signed axial positions $q_i^\pm$ relative to their undeflected positions. Use unit mass coordinates with Euclidean kinetic energy in the centers and these two internal coordinates. They can be realized with symmetric counterweights moving oppositely along each guide, scaled so that the axial mass is one. The axes are fixed, and free molecular rotations are not included. Draw molecular parameters independently across molecules and independently of the host. Both sliders of a molecule share the same slack parameter $0\le a\le1/2$ and signed preload $|h|\le1$, with bounded joint density $\rho$ continuous from inside and positive at $(0,0)$. Each slider has potential
$$
 U_{a,h}(q)=\tfrac12\big(\sqrt{1+q^2}-1+a\big)^2-hq .
$$
This is a Hooke spring to a transverse anchor one unit off the guide, with rest length $1-a$, plus a constant axial internal force. In particular, every spring has the same nonzero longitudinal spring constant. There is no input distribution of vibrational frequencies.

For the interaction with the cage put $s_i=(q_i^+-q_i^-)/\sqrt2$. Let $\Phi_s(X)$ be the time-one map in the auxiliary variable $t$ of
$$
 \dot X_j=g\sum_i s_i G_L(X_j-X_i),\qquad
 G_L(r)=\frac{r\times \hat z}{(1+|r|^2)^{3/2}}\chi(|r|/L).
$$
Use fixed $g\ne0$, a smooth radial cutoff equal to one through $1/4$ and zero from $1/3$ onwards, and nearest images. The field is smooth, periodic and divergence free because the radial gradient is orthogonal to the curl-like numerator. This is a regularized rotational dipole. The self term vanishes identically. The $3N$-dimensional divergence also vanishes by summing diagonal derivatives. The flow is globally defined at every fixed $s$ on the compact torus, translation covariant, invertible by time reversal and volume preserving by the Jacobian equation. The **particle potential** is
$$
 {\cal V}(X,q)=V_L(\Phi_s(X))+\sum_{i,\pm} U_{a_i,h_i}(q_i^\pm).
$$
It is smooth and many-body. This construction prescribes the dipolar form of the mechanical coupling. It does not derive that form from short-range pair forces.

For each sample equilibrate with the Gibbs density in the original coordinates. Under $(X,q)\mapsto(Y,q)=(\Phi_s(X),q)$ this measure factorizes exactly into the host melt and the slider Gibbs measures because the Jacobian is one. Quench by steepest descent in $(Y,q)$, mapping back to physical coordinates. In physical coordinates this is gradient descent with the positive metric mobility $J^{-1}J^{-T}$ for the transformation Jacobian $J$. It specifies a particular minimization protocol. The vibrational Hessian below uses the original Euclidean kinetic energy.

The derivative $U'=q[1-(1-a)/\sqrt{1+q^2}]-h$ is increasing, with
$$
 U''(q)=1-(1-a)(1+q^2)^{-3/2}.
$$
Both sliders therefore end at the same unique minimum $q_*$ regardless of the initial internal conditions. Their difference vanishes, $\Phi_0$ is identity, and the centers end at the host inherent structure. Conditioning on host geometry has left the species law unchanged. The force imbalance controls departure from the transverse minimum, which stiffens the motion even when the spring is just taut.

## Distribution of the soft curvature

Write $k=U''(q_*)$. Transform the two molecular parameters first to $(a,q_*)$, using $\partial h/\partial q_*=k$, then to $(k,q_*)$. The joint density in the latter variables is
$$
 k(1+q_*^2)^{3/2}\rho\left(1-(1-k)(1+q_*^2)^{3/2},\ q_*[k-(1-k)q_*^2]\right).
$$
For small positive $k$, only the constraint $a\ge0$ is active, giving $|q_*|\le[(1-k)^{-2/3}-1]^{1/2}$. In particular soft cores need both $a=O(k)$ and $|h|=O(k^{3/2})$. Integrating yields the independent single-molecule laws
$$
 f_k(k)\sim2\sqrt{2/3}\,\rho(0,0)\,k^{3/2},\qquad
 f_{\sqrt{k}}(\omega)\sim4\sqrt{2/3}\,\rho(0,0)\,\omega^4. \tag{1}
$$
For instance the chance that the smallest $\sqrt k$ exceeds $x N^{-1/5}$ tends to $\exp[-4\sqrt{2/3}\rho(0,0)x^5/5]$ for $x\ge0$, by multiplying survival probabilities. Molecular pairs are counted once. The symmetric slider combination also gives a compact undressed vibration. The rest of this argument concerns only the **antisymmetric** branch.

## The dressed displacement and its spectral interval

Remove translations of the centers by working on their orthogonal complement. Let $K>0$ be the host Hessian there. Define $A$ by columns $A_i$ equal to the translation-free parts of $(gG_L(X_j-X_i))_j$. Differentiating the flow at $s=0$ gives exactly this displacement derivative modulo translations. A host minimum has zero gradient, so second derivatives of the map do not enter the Hessian. For center displacement $u$ and antisymmetric increment $v$ it is
$$
 (u,v)^T H(u,v)=(u+Av)^TK(u+Av)+v^TDv,\qquad D=\operatorname{diag}(k_i).
$$
Each finite Hessian is positive with probability one on this subspace. Minimizing the form over $u$ gives $D$, justifying the relaxed core law (1) with unit internal-coordinate mass. The actual lifted trial vector $w_i=(-A_i,e_i)$ has mass $M_i=1+\|A_i\|^2\le M$ uniformly: each radial shell of thickness one at radius $r\ge1$ contains at most $C(r+1)^2$ centers and the squared field is $O(r^{-4})$. The squared tail beyond radius $R\ge1$ is $O(1/R)$, including the translation correction since the mean field is $O(L^{-2})$ and $R=O(L)$. The normalized displacement has a core of weight at least $1/M$ and Rayleigh quotient $k_i/M_i$. The effective size defined by inverse summed fourth powers of normalized molecular amplitudes is at most $M^2$.

Write $f_i=(0,e_i)$ and denote the spectral measure of the full $H$ at $f_i$ by $\mu_i$. The following two identities are simultaneous:
$$
 H w_i=k_i f_i,\qquad
 \int\lambda^{-1}d\mu_i(\lambda)=k_i^{-1}.
$$
For $P$ the spectral projection through $2k_i$, $\|(I-P)w_i\|\le 1/2$ follows by applying the inverse above that cutoff. Since $f_i^Tw_i=1$, Cauchy–Schwarz gives $\mu_i([0,2k_i])\ge1/(4M_i)$. The inverse moment bounds $\mu_i([0,k_i/(8M_i)))$ by $1/(8M_i)$. Hence
$$
 \boxed{\displaystyle \mu_i\!\left([k_i/(8M_i),2k_i]\right)\ge 1/(8M_i).} \tag{2}
$$
The projected core vector in this band, normalized to unit norm, has squared amplitude at least $1/(8M_i)$ at the original internal coordinate. No assumption about how close acoustic frequencies are to this band is involved. This uses more than the min-max upper bound on a sorted eigenvalue.

For each small fixed $\Omega$ the fraction of cores with $\Omega^2/4\le k_i\le\Omega^2/2$ converges by the law of large numbers to a probability asymptotically proportional to $\Omega^5$. Their spectral intervals are contained in $[\Omega^2/(32M),\Omega^2]$. Summing (2) over the orthogonal core coordinates therefore gives at least order $\Omega^5$ weight per molecule in this full frequency octave up to fixed factors, taking size to infinity first. The same assertion holds along shrinking windows with $N\Omega^5\to\infty$ in probability by the binomial variance. This is a lower bound tagged by core softness. It does not assign an exact fourth-power density to the full Hessian, where sound waves can dominate.

The essential restrictions are designed molecular geometry, quenched species disorder with a nonzero edge density, a long-range coupling, and the specified quench. The host's own emergence of rigidity is assumed. This mechanism does not explain how those local parameters would be generated spontaneously in an ordinary monatomic glass. The tests below check the law and linear algebra, not an atomistic glass simulation.

## Research record

[PC-3251](https://openrsi.foundation/openrsi-physics/commons/p/PC-003251/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The NumPy program integrates the transformed density, finite-differences the flow derivative and checks relaxed stiffness and spectral weight for three host matrix sizes. These controls do not sample real glass-forming melts.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
