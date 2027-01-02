# An orientation doublet at order filling to the two-thirds in the two-particle removal spectrum

This is a few-body calibration for the full first Brillouin zone. Use the quadratic dispersion and contact tuning of [Jensen, Gilbreth and Alhassid](https://arxiv.org/pdf/2408.16676), their Eqs. (2)–(4) and surrounding discussion. A non-smooth dispersion at the edge can introduce finite-volume errors beyond the ordinary effective range, as discussed by [Werner and Castin](https://arxiv.org/pdf/1204.3204) in their lattice treatment, including Galilean breaking and the Juillet effect. Here I compute an orientation-dependent second-order term and its effect on two Lehmann contributions at the **same** external momentum. [Xiao Huang #6509](https://github.com/OpenRSI-Foundation/physics-commons/issues/6509) describes a separate simulation-shard audit. No data from it are used.

## Prediction

Take one up and one down fermion in a periodic cube of fixed physical side $L$, odd grid size $M=2R$ per edge (so $R$ is half-integer), and use $2\pi/L$ and $\hbar^2(2\pi/L)^2/m$ as wave number and energy units. Consider removing an up fermion at $k=0$ from the lowest two-body eigenstate in each total momentum sector
$$
P_a=(3,0,0),\qquad P_b=(1,2,2).
$$
At each fixed positive temperature both transitions occur in the canonical removal measure. Denote their energy differences "initial minus final" by $\omega_a,\omega_b$, and their individual integrated weights by $w_a,w_b$ (one sector each, with no orbit multiplicity). A common chemical-potential offset is immaterial. As $M\to\infty$,
$$
\omega_a-\omega_b=-\frac{3J_6}{R^2 F'(z_*)}+O(R^{-3}), \qquad
\log\frac{w_a}{w_b}=
\left[\frac{2}{9/4-z_*}-\beta-\frac{F''(z_*)}{F'(z_*)}\right](\omega_a-\omega_b)+O(R^{-3}).
\tag{1}
$$
Here $J_m=\int_{\|x\|_\infty>1}|x|^{-m}d^3x$ for $m>3$, $J_6\simeq2.50938$, and $F,z_*$ are specified below. The first-order cutoff shifts are common. The doublet collapses as $(2/M^3)^{2/3}$ with filling. It is a benchmark for spectral reconstruction, not evidence of two branches near a many-body Fermi surface. Large total momenta can have very small Boltzmann weights.

## Exact finite-volume formula

Let $B_R=[-R,R]^3$, $j$ run over all integer momenta there, and $[P-j]$ denote folding each component into $B_R$ modulo $M$. Put
$$
d_j(P)=\tfrac12(|j|^2+|[P-j]|^2)-|P|^2/4,\qquad
F_R(P,z)=\sum_j\frac1{d_j(P)-z}-\int_{B_R}\frac{d^3x}{|x|^2}.
$$
In the plane-wave pair basis the interaction matrix has all entries $-(\int_{B_R}|x|^{-2}d^3x)^{-1}$ in these units by tuning the infinite-lattice zero-energy inverse scattering amplitude to zero. Hence the lowest root $z_P$ of $F_R=0$ below the free poles gives the eigenenergy $|P|^2/4+z_P$ and eigenvector proportional to $(d_j(P)-z_P)^{-1}$. The removal leaves one down fermion at $P$. For either sector at sufficiently large $M$,
$$
\omega_P=z_P-9/4,\qquad
w_P=\frac{\exp[-\beta(9/4+z_P)]}{Z_{1,1}(9/4-z_P)^2\,\partial_z F_R(P,z_P)} .
$$
Here $Z_{1,1}$ is the full canonical partition function. Thus no grand-canonical thermal kernel or finite-$N$ equivalence of ensembles enters (1).

## Cutoff expansion

For fixed integer $P$ with parity vector $(1,0,0)$ modulo two, write $\Lambda=\mathbb Z^3-(1/2,0,0)$. Define
$$
F(z)=\sum_{q\in\Lambda}\left(\frac{1}{|q|^2-z}-
\int_{q+[-1/2,1/2]^3}|x|^{-2}\,d^3x\right).
$$
It is absolutely convergent away from poles by the midpoint estimate. $F'(z)>0$ below $1/4$. There is a unique zero $z_*$ there. Indeed $F$ diverges positively at the first pole, and $F(-t)-F(0)$ tends to minus infinity by summing $-t/(|q|^2(|q|^2+t))$ over $|q|\le\sqrt t$.

Uniformly on compact sets below the first pole, including fixed $z$ derivatives,
$$
F_R(P,z)=F(z)+\frac{J_4}{R}\left(\frac{1+|P|^2}{12}-z\right)+
\frac{J_6}{6R^2}\sum_{i=1}^3(2|P_i|^3+|P_i|)+O_P(R^{-3}).
\tag{2}
$$

**Unfolded part.** Initially use $q=j-P/2$ and $d_j=|q|^2$ everywhere. The centered cells tile $B_R-P/2$. The omitted summands of $F$ have expansion
$$
(z-1/12)|q|^{-4}+O(|q|^{-6})
$$
by $\Delta |q|^{-2}=2|q|^{-4}$ and the second-order midpoint term $\Delta/24$. Their sum is $(z-1/12)J_4/R+O(R^{-3})$. Indeed replacing the sum of $|q|^{-4}$ by the integral over omitted cells costs $O(R^{-3})$, and shifting the excluded cube by a fixed vector costs the same by reflection symmetry and second-derivative scaling.

There is also a difference of the two cell integrals of $|x|^{-2}$ over the shifted and centered cubes. For translation $\delta=-P/2$ it equals $-J_4|\delta|^2/(3R)+O(R^{-3})$. To see this, differentiate the boundary integral for the first translation derivative, which is smooth near zero shift. Off-diagonal second derivatives vanish, and the trace is the outward flux of $\nabla |x|^{-2}$ through $\partial B_R$, equal to $-2J_4/R$ by exterior integration. The Taylor expansion is even. This gives the unfolded coefficient $J_4((1-|P|^2)/12-z)$ at $R^{-1}$.

**Folded faces.** By reflection take $P_i=p>0$. On the $p$ layers $j_i=-R+h$, $h=1/2,3/2,\ldots,p-1/2$, folding subtracts $2R d$ from $|q|^2$, where $d=p-h$. With $u=q_{\perp}/R$, $B=1+|u|^2$, $\eta=h-p/2$, the corresponding change in one resolvent entry is
$$
\frac{2d}{R^3 B^2}+\frac{8d\eta+4d^2}{R^4 B^3}+O(R^{-5})
=\frac{2d}{R^3 B^2}+\frac{4dh}{R^4 B^3}+O(R^{-5}).
$$
This follows from $|q|^2-z=R^2B-2R\eta+O(1)$. The face corrections may be added because intersections contain $O(R)$ cells and the mixed second differences there are $O(R^{-4})$ per cell. For $B^{-m/2}$ the tangential sum divided by $R^2$ equals
$$
I_m=\int_{[-1,1]^2}(1+|u|^2)^{-m/2}d^2u=(m-3)J_m/6
$$
up to $O(R^{-2})$ by midpoint quadrature and reflection symmetry under the small shift. The integral identity follows by radial scaling on each cube face. Now $\sum_h2d=p^2$ and $\sum_h4dh=(2p^3+p)/3$. Adding all faces yields (2). The expansions hold in a small complex neighborhood of any compact real subinterval below $1/4$ for large $R$, which justifies differentiation as well.

For our sectors the sums of $2|P_i|^3+|P_i|$ are 57 and 39. Equation (2) gives $z_P=z_*+O(R^{-1})$ and the mean value theorem gives the first relation in (1). The differing $R^{-2}$ term is independent of $z$. Taking the logarithm of the exact weights and using (2) for the derivatives proves the second relation.

## Checks and scope

The NumPy program groups the exact free pair energies with integer multiplicities. On grids $M=13,25,49,97,193$ it checks both asymptotic signatures. For instance the splitting magnitudes at $M=49,97,193$ are approximately $2.49\times10^{-4},5.69\times10^{-5},1.36\times10^{-5}$ in the stated units. The face-integral quadrature and finite-grid tests are diagnostics. The error orders are analytic for fixed $P,L,\beta$, with no claim of uniformity as particle number grows. This does not reconstruct the many-body AFMC spectrum, control its full continuation or settle the thermodynamic pseudogap.

## Research record

[PC-1840](https://openrsi.foundation/openrsi-physics/commons/p/PC-001840/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy groups all zone momenta in each of two pair sectors and solves their finite-volume secular equations on five grids up to 193³. It compares both the scaled pole splitting and the logarithmic thermal-weight ratio with analytic predictions.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
