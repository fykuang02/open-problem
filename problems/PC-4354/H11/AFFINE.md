# H11 · Stronger lower bound using the grand-canonical step of H13

For the open 8 by 8 Hubbard square in the balanced sector of the [baseline proof](BASELINE.md) we obtain

$$
 E/64>-0.811800 .
$$

This version replaces the two H3 trial inputs and convex slope argument by an intermediate inequality in the official H13 lower proof. Its applicability to a different density needs to be justified separately. The finite rational checks are in [verify.py](verify.py).

## The H13 input for all open rectangles

Use [OpenRSI H13 at commit a1992a2d6795ab26172d34e8d69c8484cf523824](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean). The local source matched the Git blob f20d7d0a7735830e342eff21f7fd65b3b5f4aaa0. This is a mathematical use of the source. We have not rerun the Lean build. The [source audit](AUDIT.md) identifies the intermediate result and reviews its use here. Write

$$
 \mu_0=\frac{1041466727786596844}{576460752303423488},\qquad
 A=\frac{162613}{200000},\qquad \rho=7/8.
$$

We claim that on each finite open rectangle $R$, without a count or spin restriction,

$$
 H_R-\mu_0 N_R\ge (-A-\mu_0\rho)|R| I . \tag{4}
$$

1. In the source, lines 69–85 define the symmetric grand ground-state functional and words. Lines 1518–1524 specify the functional inequality. Line 11401 in the proof of `v2_main` supplies it by taking an arbitrary functional satisfying the stated hypotheses. The calculation through line 11480 uses the certificate assumptions and that functional alone. In lines 23764–23768 the verified parameters are $L=576460752303423488$, $M=1041466727786596844$, $\kappa=0$. Hence $(2M-\kappa)/(2L)=\mu_0$. The resulting inequality for every such functional $\omega$ is
$$
 -8\omega(\mathrm{hopWord})+8\omega(\mathrm{dblWord})-2\mu_0\omega(\mathrm{numWord})
 \ge -A-\mu_0\rho.
$$
The left side is the grand energy per site by the symmetries. This implication is inside the proof of the fixed-density theorem. The final theorem statement alone only gives information at $\rho$.

2. If (4) fails, take a real minimizing vector in a fixed spin-count block with grand energy per site $y<-A-\mu_0\rho$. Repeat it on square tori with sides divisible by four and both rectangle dimensions, using increasing multiples. Every hopping term between copies has zero expectation. Thus on these tori the minima of the grand Hamiltonian over the whole Fock space are at most $y$ per site. This satisfies precisely the hypothesis of the compactness step at lines 1138–1140 by taking normalized real lowest eigenvectors. The symmetrization at lines 1531 onwards preserves energy and gives a functional of the kind just used with grand energy at most $y$.

   Equivalently, average the finite grand minimizers over translations, lattice symmetries, spin interchange and spin sign changes. Take a diagonal subsequence of expectations of finite words, each of norm at most one. The CAR, adjoint, positivity, symmetries including the signed spin transformations and the bound on words pass to the limit. For every local polynomial $X$, the inequality $\langle X^\dagger [H-\mu_0N,X]\rangle\ge0$ holds because the minimum is taken on the full Fock space. Terms disjoint from $X$ commute with it since each Hamiltonian term is even. Thus this inequality also survives in the limit. The resulting contradiction proves (4).

## Parameters in the edge and array estimates

The edge variables $P,S,u,v$ and both identities in Section 3 of the baseline proof apply unchanged. Use (4) on the interior rectangle with $\mu=\mu_0$. For the path use the lower bound $-1.001m-2.822$. Indeed only two path eigenvalues exceed $1.001$. They lie below $1.880$ and $1.533$, respectively. Counting both spins gives $2[(1.880-1.001)+(1.533-1.001)]=2.822$.

The contribution per column above the affine minorant is now at least

$$
 g-(u+4v),\qquad g=8A+7\mu_0-2.822-(1.001+\mu_0)^2.
$$

Put $t_0=0.001265$. Under $E/64\le -A+t_0$ the two-column estimate implies

$$
 u+4v\ge g-32t_0>8.405 .
$$

Set $\lambda=11/5$. In Section 2 replace $Z_i$ by
$$
 8(1+\lambda)(n_{i\downarrow}-p_i)c_i-(1+4\lambda)c_{y(i)\uparrow}.
$$
Exactly the same Cauchy–Schwarz estimate gives
$$
 (u+v)+\lambda(u+4v)\le\sqrt{C S},
 \qquad C=8[16(1+\lambda)^2+(1+4\lambda)^2]=51976/25.
$$

Take an open array of 6 by 6 boxes with $V=2304$ sites and $B=60$ seams. Filter the product state on both sides by $23-W$ and normalize. This state has exactly 1008 electrons of each spin. Its gain per site is
$$
 \frac{B[8\cdot23 S-4(u+v)]}{V(23^2+4BS)} .
$$

It exceeds $t_0$ because for every real $y$, in particular $y=\sqrt S$,

$$
 (8\cdot23-4Vt_0)y^2-4\sqrt C\,y+
 4\lambda(8.405)-Vt_0\,23^2/B>0 .
$$

The leading coefficient is $538568/3125$ and the constant term is $1508353/31250$. The discriminant is strictly negative. The filtered state would therefore have energy per site below $-A$, contradicting (4) on the entire array at density $\rho$. This gives the stated strict lower bound.
