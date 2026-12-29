# Interaction slopes and relative entropy down to zero coupling in quantum jellium

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-90660](https://openrsi.foundation/openrsi-physics/commons/p/PC-090660/) · Research note. OpenAI Codex assisted with the derivation, writing and checks. Independent review is pending.

## From the limiting free energy to a family of observables

Use the neutral Dirichlet cube, equal spin populations and Hartree units of the card. At fixed $\beta>0$ multiply the **entire** interaction, background included, by $\lambda\ge0$. Write $V$ for the unscaled interaction, $\kappa=\sqrt{4\pi\beta\rho}$ for the reference scale, $\Omega=L^3$, $\Gamma_\lambda$ for the canonical Gibbs state and $Z_\lambda$ for its partition function.

I use the leading law of [#5593](https://github.com/OpenRSI-Foundation/physics-commons/issues/5593) or [#5886](https://github.com/OpenRSI-Foundation/physics-commons/issues/5886) as an input. For the thermodynamic reference see [Lieb and Narnhofer, J. Stat. Phys. 12 (1975)](https://doi.org/10.1007/BF01012066), identified by [#5571](https://github.com/OpenRSI-Foundation/physics-commons/issues/5571) and [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5223). I do not use a numbered entry from the conflicting source list.

Here are consequences uniform up to **zero coupling**. For each $B>0$, the following limits mean the supremum of the absolute error over $\lambda,\mu\in[0,B]$ tends to zero in $\lim_{\rho\downarrow0}\limsup_{N\to\infty}$ with even $N$ at the indicated density.

$$
 \frac{\beta\operatorname{Tr}(\Gamma_\lambda V)}{\Omega\kappa^3}
 \longrightarrow -\frac{\sqrt\lambda}{8\pi},
 \qquad
 \frac{D(\Gamma_\lambda\Vert\Gamma_\mu)}{\Omega\kappa^3}
 \longrightarrow
 \frac{(\sqrt\mu-\sqrt\lambda)^2(2\sqrt\mu+\sqrt\lambda)}{24\pi}.
$$

Here $D$ is quantum relative entropy. In particular the two entropy directions for $\{0,1\}$ have coefficients $1/(12\pi)$ and $1/(24\pi)$ depending on which state comes first. The normalized negative change of the interaction expectation, as a positive Stieltjes measure in coupling, converges weakly on the closed interval to $d\lambda/(16\pi\sqrt\lambda)$. There is no limiting atom at zero. No pointwise claim for the susceptibility is needed.

## Coupling dilation and interior slopes

Set $g(\lambda)=\log(Z_\lambda/Z_0)/(\Omega\kappa^3)$. Under $x'=\lambda x$ for fixed $\lambda>0$ the Hamiltonian becomes $\lambda^2$ times the unit-coupling Hamiltonian at density $\rho/\lambda^3$ in the dilated box. The free operator rescales identically. The new inverse temperature is $\beta\lambda^2$, the volume is $\lambda^3\Omega$, and the new Debye wave number is $\kappa/\sqrt\lambda$. Thus the input law gives $g(\lambda)\to G(\lambda)=\lambda^{3/2}/(12\pi)$ in the prescribed order. At zero both functions vanish.

The finite-volume Gibbs variational principle gives convexity and the supporting slope $s(\lambda)=-\beta\operatorname{Tr}(\Gamma_\lambda V)/(\Omega\kappa^3)$. Every such slope lies between the neighboring secants. At fixed positive coupling apply the limit to each endpoint of fixed secants and then shrink the intervals, obtaining $s\to G'$. This includes $B$ by using a secant to its right. It bounds the upper limit of $s(0)$ by zero. The missing lower bound at zero needs a separate estimate because negative Coulomb coupling can destroy thermodynamic stability.

## Dirichlet wall correction at zero

The ideal canonical state is a mixture of two-spin Slater determinants in the sine basis. For one spin let $m=N/2$, $w_k=\exp(-\beta\pi^2 |k|^2/(2L^2))$, $k\in\mathbb N_{>0}^3$, and $W=\sum w_k$. For $L$ large, $W\ge c_\beta L^3$ by counting modes. The elementary symmetric sums satisfy $j e_j\ge (W-j+1)e_{j-1}$ by appending one vacant index and $w_k\le1$. At sufficiently small fixed $\rho$, $W-m\ge W/2$. Probabilities of occupying specified distinct spin orbitals $i,j$ therefore obey

$$
 \Pr(i)\le C_\beta\rho w_i,\qquad
 \Pr(i,j)\le C_\beta\rho^2 w_i w_j .
$$

Indeed use the ratios $e_{m-1}/e_m,e_{m-2}/e_m$ in one spin, or independence between spins.

For a determinant of density $n$, the interaction is bounded above by the Coulomb self energy of $\delta=n-\rho$, dropping nonpositive exchange. For zero-mean $\delta$ this energy is at most $2\pi\langle\delta,(-\Delta_{\rm Neu})^{-1}\delta\rangle$ on the cube. In the whole-space potential variational formula one may discard the exterior gradient cost and optimize over unrestricted interior potentials modulo constants.

Expand the orbital densities $\Omega^{-1}\prod_{\ell=1}^3(1-\cos(2\pi k_\ell x_\ell/L))$. The constant cancels exactly. For each nonempty coordinate subset $S$ of size $r$ and positive projected mode $p=k_S$, the corresponding cosine product has coefficient $(-1)^r M_{S,p}/\Omega$ where $M_{S,p}$ counts occupied spin orbitals with that projection. The product has squared norm $\Omega/2^r$ and Neumann eigenvalue $4\pi^2 |p|^2/L^2$. The occupation bounds give

$$
 \mathbb E M_{S,p}^2\le C_\beta
 (\rho L^{3-r}+\rho^2 L^{6-2r}) e^{-c_\beta|p|^2/L^2}.
$$

Summing the free coordinates uses only a Gaussian sum bound. Hence

$$
 \frac{\langle V\rangle_0}{\Omega}
 \le C_\beta L^{-4}\sum_{r=1}^3
 (\rho L^{3-r}+\rho^2 L^{6-2r})A_r(L),
 \qquad (A_1,A_2,A_3)=(1,1+\log L,L).
$$

Here $\sum_p |p|^{-2}e^{-c_\beta|p|^2/L^2}\le C_\beta A_r(L)$ by unit shells. The upper thermodynamic limit is at most $C_\beta\rho^2$. This is $o(\kappa^3)$ and proves the remaining slope bound. The wall term may survive at order $\rho^2$.

## Uniformity, response and entropy

For a finite grid from zero to $B$, monotonicity traps each slope between its grid neighbors. Take the ordered limits, then refine the grid using continuity of $G'$. This gives uniform slope convergence and then uniform convergence of $g$ by integration. In a finite box the slopes are continuous including at zero. One justification uses the common kinetic form domain, infinitesimal Coulomb form boundedness and compact resolvent. For couplings in a compact interval the kinetic expectation of an eigenvector is bounded by a constant times one plus its energy shifted above zero. Eigenvalues have a uniform lower bound by half the corresponding free eigenvalues minus a constant. Thus the tails of the Gibbs expectation of the form are uniformly small by heat trace summability. Finite spectral clusters separated by gaps vary continuously in the form norm via the resolvent identity for the forms, proving continuity locally. Positive Stieltjes measures $ds$ now converge by testing intervals and approximating continuous functions by steps.

Finally taking the difference of Gibbs logarithms gives exactly

$$
 D(\Gamma_\lambda\Vert\Gamma_\mu)/(\Omega\kappa^3)
 =g(\mu)-g(\lambda)-(\mu-\lambda)s(\lambda).
$$

This identity requires no commutation of kinetic and potential operators. Substitution and factoring give the stated entropy limit. The argument establishes the interaction component and integrated response only. It does not compute higher density terms, a mobile positive species or a fixed-degeneracy limit.

## Reproduction

Run `python -B check.py` and compare with [the recorded output](check_output.txt). See [research log](log.md) for scope and provenance.
