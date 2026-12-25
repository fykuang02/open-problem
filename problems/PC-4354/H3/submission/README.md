# PC-4354 H3. A uniform ceiling on d-wave pair order

Research note and integer certificates, 24 December 2026. We use the [H3 analysis](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean) and [H13 energy upper bound](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-upper/Solution.lean) of OpenRSI-Physics. All three original sets of Gram factors are from that H3 proof. The extra trial at density $3/4$ uses [Jiewen Wang's strip data](https://github.com/wjw12/hubbard-2d-certificates/tree/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds) and follows the trial comparison strategy of [#5902](https://github.com/OpenRSI-Foundation/physics-commons/issues/5902). The external results and the new contributions are distinguished below.

## Theorem

On periodic square lattices at exactly $N=7L^2/8$, with nearest-neighbor hopping one and no diagonal hopping, take
$$
H=-\sum_{\langle i,j\rangle,\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})
+8\sum_i n_{i\uparrow}n_{i\downarrow},\qquad
\Delta_x=\frac1{4\sqrt2}\sum_{e=\pm e_1,\pm e_2}\eta_e
(c_{x\uparrow}c_{x+e,\downarrow}-c_{x\downarrow}c_{x+e,\uparrow}),
\quad\eta_{\pm e_1}=1,\quad\eta_{\pm e_2}=-1 .
$$
Put $P_L=L^{-4}\sum_{x,y}\langle\Delta_x^\dagger\Delta_y\rangle$. For the supremum over the entire ground space at that particle number, including degenerate states,
$$
\limsup_{L\to\infty}\sup P_L\ \le\ \frac{2656414282201}{200000000000000},
\qquad
A=2\sqrt{\limsup_{L\to\infty}\sup P_L}<0.230496.
$$
The sizes in this statement are all multiples of four. The strict inequality uses a rational square comparison. The result does not decide whether pair order exists. It makes no assertion about a sector minimum above the ground energy at fixed total particle number.

## Short proof of the first improvement

By [BRIDGE.md](BRIDGE.md), the energy theorem gives the H3 trial hypothesis at $e_*=-11271/15625$. This is a direct implication with positive slack $3/5000000$ per site. All balanced finite-volume hypotheses agree. The final section of the bridge proves the extension to all ground states using spin invariance of the compressed pair observable.

Take $t=12791/156250$ and $B=2t^2$. If the balanced ceiling fails, the H3 theorem HB.An.analysisE produces a functional with $p=\omega(\mathrm{pairWord})\ge0$, $2p^2>B$ and $e=-8h+8D_0\le e_*$. Here $h=\omega(\mathrm{hopWord})$ and $D_0=\omega(\mathrm{docWord})$. Also $-4\le\mu\le28/3$ by the H3 field inequalities. In particular $p>t$. The three source intervals cover this range.

For each interval write $\ell=16(\mu_+-\mu_-)$ and let $R$ be the original residual cap. In the notation of [the exact operator identity](algebra/ALGEBRA.md), the two rows of [endpoints.json](endpoints.json) contain the centered coefficients $(a,b,c,d,-d)$ of the identity, density, pair, hopping and double occupation. Each has $c>0,d\ge0$. [verify.py](verify.py) extracts them directly from the pinned source. It checks the exact integer inequalities below with $u=-e_*=u_n/u_d$ and $t=t_n/t_d$.
$$
128R\,t_d u_d
\le\ell\big[(16c\,t_n+(16a+7b)t_d)8u_d+16d\,u_n t_d\big].
$$
Dividing through gives $a+7b/16+ct+du/8\ge R/\ell$ for each digit. At $p>t$ the actual terminal expression $a+7b/16+cp+d(h-D_0)$ strictly exceeds $R/\ell$. Its convex combination at the actual $\mu$ must be at most $R/\ell$ by the H3 Gram and residual identity. This is a contradiction. Only the combination at the actual field uses ground-state positivity.

Equivalently the six inequalities are precisely the two finW hypotheses for each of the three applications of HB.Ct.iv_boundV. The original proof of the remaining hypotheses applies unchanged. [Endpoints.lean](Endpoints.lean) checks the changed scalar steps separately. Finally
$$
2t^2=\frac{163609681}{12207031250},\qquad
(231542/10^6)^2-8t^2=\frac{484337}{6250000000000}>0 .
$$
This proves $A<0.231542$ without any additional variational or numerical optimization.

## Strengthening to the stated theorem

Repeat the same contradiction with $t=1629851/20000000$, $B=2t^2$. The following steps explain the changes to the two endpoint inequalities.

1. [ALGEBRA.md](algebra/ALGEBRA.md) reconstructs the operator identities directly with the canonical anticommutation relations. Expanding each number projector in $1$ and $2n-1$ and grouping words sharing all but one odd factor gives smaller residual upper bounds $r_i$ at each endpoint. [rows.json](algebra/rows.json) stores $8192r_i$. This step alone proves $A<0.230736$ with the H13 cap and an elementary field bound.
2. [TRIAL.md](wang/TRIAL.md) gives a field-dependent energy ceiling $e\le-u(\mu)$ using a real trial at density $3/4$ and a half-filled Slater determinant. The argument uses the ground-state inequality on matrix units in an open square. Its boundary cost per site vanishes. It applies to the same $\mu$ in the H3 analysis. The result is
$$
u(\mu)=\max\{858591473/10^9-\mu/8,\ 11271/15625,\ 465/1000+\mu/8\}.
$$
The switches are $m_1=137247473/125000000$ and $m_2=32043/15625$. Together with the smaller residuals this yields $A<0.230714$ by [combine.py](combine.py).
3. [CORRECTION.md](ideas/CORRECTION.md) adds 24 local operator rows to each of the two ordinary Gram factors in the middle interval, using different coefficients at 11 nodes. The corrections supply lower bounds on a positive term previously discarded. [delta.py](ideas/delta.py) tests every integer coefficient by recomputing the cross terms and squares. Only positivity is used at an auxiliary node, so interpolation of these corrections does not move the field of the ground-state condition.
4. **Order of operations in the interpolation.** Write $s=8(h-D_0)=-e$ for the actual energy with sign reversed. Keep it as a variable until after adding the ordinary Gram corrections. Let $w_0=\theta=(\mu-\mu_-)/(\mu_+-\mu_-)$ and $w_1=1-\theta$. With $r_i$ the new residual bound, the weighted sum of (1) in [ALGEBRA.md](algebra/ALGEBRA.md), divided by $\ell$, yields
$$
\sum_{i=0}^1 w_i\left(a_i+\tfrac7{16} b_i+c_i p+d_i s/8-r_i/\ell\right)
+\sum_{i=0}^1 w_i P_i\le 0. \tag{4}
$$
The discarded term was $(16/\ell)\mathcal P(C,K_\mu)\ge0$ **at the actual field**. The same ground-state coefficients $C$ occur at both endpoints. The ground-state form is affine in the field, even if its two separate endpoint values have different signs.

For the outer cells drop the ordinary nonnegative sum. In the middle cell fix a single functional $\omega$ at its actual $\mu$. As a function of a dummy coordinate $v$, the quantity $J(v)=vP_0+(1-v)P_1$ is affine for this fixed functional. At node $v_j$, (2) in [CORRECTION.md](ideas/CORRECTION.md) gives $J(v_j)\ge B_j(p,s)$ where $B_j$ is the divided correction row. This uses ordinary positivity and does not impose a different field on $\omega$. For $v_j\le\theta\le v_{j+1}$ put $\lambda=(\theta-v_j)/(v_{j+1}-v_j)$. Then
$$
J(\theta)=(1-\lambda)J(v_j)+\lambda J(v_{j+1})
\ge (1-\lambda) B_j(p,s)+\lambda B_{j+1}(p,s).
$$
There is no additional division by $\ell$ on this correction. Combining it with (4) gives $\alpha(\mu)+\gamma(\mu)p+\delta(\mu)s/8\le0$, with all three coefficients affine between successive nodes. This expression still uses the actual $s$. The checks give $\gamma>0$ and $\delta\ge0$ at both ends of each piece, hence throughout. **Only now** use $p>t$ and $s\ge u(\mu)$ to infer
$$
g(\mu)=\alpha(\mu)+\gamma(\mu)t+\delta(\mu)u(\mu)/8<0 .
$$
The fixed energy substitution in (3) of ALGEBRA.md is only used for the intermediate $0.230736$ result. No interpolation of energy-substituted margins across a change of trial is needed.

5. Split at all nodes and both switches. The margin $g(\mu)$ is at most quadratic on each piece $[l,h]$. Its three Bernstein coefficients there are
$$
g(l),\quad 2g((l+h)/2)-(g(l)+g(h))/2,\quad g(h).
$$
They are all strictly positive by [sharpen.py](sharpen.py). For the two outer intervals it even uses the smaller value $8131727/10^8$. Nonnegativity of the Bernstein basis gives a strictly positive margin throughout, yielding the contradiction. The same script checks $8t^2<(230496/10^6)^2$.

As a separate check, [audit_nodes.py](ideas/audit_nodes.py) reconstructs the correction rows with Python integers and a second implementation of the word algebra. It finds all active field ranges by comparing the three energy lines. It checks the two outer pieces and twelve middle pieces by evaluating each quadratic at its endpoints and any interior minimum, using a uniform $t=1629851/20000000$. The least margin has integer part $8818143527$ in these unnormalized coefficient units, attained at $137247473/125000000$. This includes the short piece starting at $43919/40000$ and ending at that switch. The exact final slack is
$$
(230496/10^6)^2-8t^2=6018599/50000000000000.
$$

### What remains at 0.23

With $8131727/10^8$ the comparison for $A<0.23$ succeeds on the entire field domain except possibly
$$
(1.088,1.497)\ \cup\ (1.926,2.053).
$$
These are sufficient exclusions for the auxiliary functional. They are not claims about externally imposed physical chemical potentials or the existence of phases. At the two energy switches the current scalar comparison permits pair expectations above $0.23/(2\sqrt2)$. This demonstrates a limitation of these particular certificates. At the first switch the zero of the corrected margin lies in $[0.081492540371,0.081492540372)$, compared with a required threshold of about $0.08131728$. Additional information is needed to establish the next target.

## Reproduction

Read [REPRODUCE.md](REPRODUCE.md) for exact commands, the dependency boundary and the checks actually performed. The integer data certify finite steps. The mathematical implications also use the written arguments and the two specified upstream results.
