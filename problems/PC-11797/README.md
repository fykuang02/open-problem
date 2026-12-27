# PC-11797 · A quantitative obstruction to a common scrambling front in layered systems

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011797/) · Partial result for the unregulated squared commutator. No front exponent is derived.

## Two different target profiles

The question states $F_1(u)$ for $u=(v_Bt-r)/(ct^{1/3})$. In [Nahum, Vijay and Haah, Eqs. (38)–(40)](https://arxiv.org/pdf/1705.08975#page=10), the droplet radius fluctuation has **GUE** CDF $F_2$ and the commutator profile is its survival probability, hence $1-F_2(-u)$ in this convention. The discussion after Eq. (42) associates GOE with a straight front. I keep the stated target and the cited one separate. Both have interior levels $1/4$ and $3/4$ and are subject to the same obstruction below.

## Scope

Consider three independent identical layers, with Hamiltonian the sum of their Hamiltonians and state the product thermal state. The layers can themselves be strongly interacting. This preserves determinism, locality, translations and rotations of a two-dimensional continuum layer. It also gives separately conserved sector energies. Whether such reducible systems are admitted by the intended nonintegrability hypothesis matters.

Take a bounded local Hermitian involution pair $V,W$ in a single layer with nonzero deep-interior squared commutator in the late-time limit. For $m=1,2,3$ use the product of the same pair in $m$ layers, padded by identities in the others. Write $C_m$ for the unnormalized observable in the question, including its factor $1/2$. At a common deep-interior point use the values $A_m$ and let $a=A_1$. All three numbers may depend on observation time. Take two further spacetime points assigned levels $f=1/4,3/4$ of a putative common normalized profile, and write $C_m(f)$ for the corresponding observations. Then at any time

$$
\max_{m=1,2,3}\max_{f=1/4,3/4}|C_m(f)-fA_m|
\ \ge\ 3a^3/416 .
$$

In particular a common normalized profile cannot hold for a nonempty open set of probe pairs with common $v_B,c$ in this model. The argument for generic probes does **not** presume that the product involutions themselves are generic.

## Finite-time identity and estimate

Set $z=\langle V W(x,t) V W(x,t)\rangle_\beta$ in one layer. Since both observables square to identity, expanding the positive commutator square and using factorization gives $C_m=1-\operatorname{Re}z^m$. No cyclic rearrangement through the thermal density is used. In particular $z$ may be complex. Eliminating its real and imaginary parts gives the exact identity

$$
D(C_1,C_2,C_3)=0,\qquad
D(X,Y,Z)=Z-3Y+3X-6X^2+2X^3+3XY.
$$

The gradient has componentwise bounds $(9,3,1)$ on $[0,2]^3$. Let $E$ denote the maximum error in the bound. For the polynomial $P(f)=D(fA_1,fA_2,fA_3)$ this gives $|P(f)|\le13 E$ at the two levels. Also $P(0)=P(1)=0$, the latter by the same identity at the deep point. Therefore $P(f)/[f(f-1)]$ is affine with slope $2a^3$. Its two values differ by $a^3$, and each has absolute value at most $13 E\cdot16/3$, proving the estimate. This third-copy calculation avoids having to assume an infinite-temperature trace or a vanishing imaginary OTOC.

## Why the generic-probe qualification matters

Fix local regions supporting the probes, including all three layers. Assume a common pair of front rays at the two specified levels. For an arbitrary pair of bounded Hermitian probes $V',W'$ define at each ray the residual

$$
R_t(V',W')=C_t(V',W')-f C_{\mathrm{deep},t}(V',W').
$$

If a normalized profile with a nonzero plateau holds on an open set of pairs, each such residual tends to zero there. Choose a pair in that set and take the affine line from it to any target pair in the same real vector space of local observables. At fixed time the residual on this line is a polynomial of degree at most four. Its first five distinct sample points can be chosen once inside the open set. Lagrange interpolation at the target implies convergence to zero for every target, even if the target itself has no plateau. This applies in particular to the three padded products and contradicts the bound if $\liminf a>0$. The argument also works for a norm-dense generic set by uniform continuity on bounded sets, since the evolutions preserve operator norm. The observable-dependent normalization is harmless because the deep value is subtracted before interpolating.

The nonzero single-layer hypothesis is natural and can sometimes be removed as a separate assumption. Suppose the local three-layer observable space is the norm closure of real sums of tensors of local Hermitian involutions, as for finite-dimensional matrix regions. This uses spectral projections and $P=(I+(2P-I))/2$. If the common-profile assertion includes convergence of the deep value on an open set, the same polynomial interpolation ensures deep convergence for each embedded one-layer pair. If all their limits vanish, the state seminorm $\langle [V,W(t)]^\dagger[V,W(t)]\rangle^{1/2}$ tends to zero for all such involutions. For tensor products, telescope the product commutator as a sum of one-layer commutators tensored with unitary products on the other layers. Product-state factorization and the triangle inequality then force the same vanishing for all finite sums and their norm closure, contradicting a positive generic plateau.

## Interpretation

This excludes a probe-independent Tracy–Widom profile for a class closed under independent stacking with the indicated probe freedom, even if the constituent dynamics have the proposed width exponent. It also applies after a fixed support-preserving local unitary change of basis when it carries the specified probe space along. It does not decide either profile for an irreducible mixing Hamiltonian, a restricted family of probes, probe-dependent rays, or the alternative regulated correlator. No assertion is made that an independent stack meets a stronger chaos assumption excluding separately evolving sectors.

The [check](check.py) verifies the cubic identity symbolically, tests the finite-time inequality and reconstructs a product residual from five nonspecial probe pairs. Run `python -I -B -X utf8 check.py` for [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
