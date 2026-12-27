# PC-4422 · Boost obstruction and spectra for the operator as printed, and a possible integrable label correction

The results in Sections 1 to 3 concern the labels **as printed** in Eq. (127). They may well reflect a label misprint of the intended integrable chain. Following the [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/8787#issuecomment-8098406319), I analyze the operator with the coefficient of $P_4$ moved to $P_1$ in Section 4. The latter passes the boost test. For $5\mid N$ and $\gamma=3+\sqrt5$ its components give the antiferromagnetic Fateev–Zamolodchikov clock chain, for which the literature reports $c=1$. The distinction matters when interpreting the proposed $8/7$.

1. There is an exact obstruction to the range-three constrained boost test underlying the proposed integrable combination. It remains present with an arbitrary endpoint-preserving range-three correction.
2. In a single alternating path component the low sector energies fail the charge-conjugate pairing test of the usual periodic $\mathbb Z_5$ parafermion spectrum on the available sizes. Even allowing a relabeling of the vacuum charge, the four non-vacuum minima do not look like two doublets. This is **finite-size evidence against that identification**, not a proof that the thermodynamic central charge differs from $8/7$.

I use [the original discussion, §7.3, Eq. (127) and Fig. 21](https://arxiv.org/pdf/2605.28946) and [the critical clock spectra and Appendix C of Finch, Flohr and Frahm](https://arxiv.org/pdf/1710.09620). The latter distinguishes the parafermion clock spectrum from other spectra with the same central charge. The first result below concerns the local algebra and is logically independent of the second.

## 1. Fix the operator before fitting

Put $N=L/2$, $\omega=e^{2\pi i/5}$, and
$$
 f=(0,0,3+\sqrt5,1,1),\qquad c_k=\tfrac15\sum_j f_j\omega^{-jk}.
$$
Each alternating path has $N$ freely chosen group labels $a_i$ and $N$ fixed labels $\rho$. There are **two** components of size $5^N$ exchanged by one-site translation. I count the support of a compatible path density including its fixed outer labels, as in the constrained boost convention. A projector with outer labels $\alpha_a,\alpha_b$ selects $j=b-a$. For outer labels $\rho,\rho$ it is the rank-one Fourier projector on the free label, by the $\rho\rho\rho$ associator. Overall signs and column phases in the Fourier matrix disappear. Take the Fourier matrix $F_{aj}=\omega^{-aj}/\sqrt5$ and the corresponding local block $F^\dagger\operatorname{diag}(f)F$. Complex conjugating that block instead leaves the spectrum unchanged and reverses the charge convention.

Define $Z|a\rangle=\omega^a|a\rangle$, $X|a\rangle=|a-1\rangle$. In one component the Hamiltonian is exactly
$$
 H=\sum_{i=1}^N\left[\sum_{k=0}^4 c_k X_i^k
                +\sum_{k=0}^4 c_k(Z_i^\dagger Z_{i+1})^k\right].
$$
In the $X$ eigenbasis with label $p$ and eigenvalue $\omega^p$, the onsite energy is $f_p$ and the bond transfers $k$ from $p_i$ to $p_{i+1}$ with amplitude $c_k$. The charge $Q=\sum_i p_i\bmod 5$ is conserved. We can remove one digit in every sector, reconstructing it from the other $N-1$ digits. The direct Fourier path matrices and this construction agree for all 125 levels at $N=3$.

A cyclic relabeling of **both** spectra is available by a product of clocks and a spatially varying shift when $5\mid N$. This cannot symmetrize the coefficients of the printed interaction. A reflection-symmetric list with one nondegenerate entry must be symmetric about that entry. Here $f_{2-1}\ne f_{2+1}$. In particular exchanging the coefficients of projectors 1 and 4 to make the list symmetric would change the question.

## 2. Local integrability cross-check

Order the Weyl generators $U_i$ as alternating $X_i,Z_i^\dagger Z_{i+1}$, so $U_{i+1}U_i=\omega U_iU_{i+1}$ and non-neighbors commute. Write $h_i=\sum_k c_k U_i^k$. Let $B=\sum_i[h_i,h_{i+1}]$. Endpoint-preserving range-three densities on a fusion path act on the middle label. They either act arbitrarily on one free label, or are arbitrary diagonal functions of two consecutive free labels. Since $H$ and $B$ are invariant under global shifts, average the correction under this symmetry. It becomes a polynomial on each onsite generator or bond generator. Averaging over clock translations leaves one polynomial of each type. Allow distinct coefficients $a_k,b_k$ on the two types, including complex values.

By Jacobi and commutation of non-neighbors, in $[H,B]$ the three-generator terms cancel, leaving $\sum_i[h_i+h_{i+1},[h_i,h_{i+1}]]$. For a fixed oriented onsite-to-bond pair, the coefficient of $U_i^k U_{i+1}^\ell$, $k,\ell\ne0$, is $M(k,\ell)-M(\ell,k)$ with
$$
 M(k,\ell)=c_\ell\sum_p c_p c_{k-p}
    (1-\omega^{p\ell})(1-\omega^{(k-p)\ell}).
$$
The correction commutator adds $(1-\omega^{k\ell})(c_k b_\ell-a_k c_\ell)$. These mixed Weyl words are independent of the other oriented pairs for $N\ge3$ because the onsite shift and the bond support are both specified. Thus
$$
 R(k,\ell)=\frac{M(k,\ell)-M(\ell,k)}
  {c_kc_\ell(1-\omega^{k\ell})}
 =\frac{a_k}{c_k}-\frac{b_\ell}{c_\ell}.
$$
Setting $k=\ell$ equates $a_k,b_k$, so every triangle sum of $R$ must vanish.

For an exact certificate use $\sqrt5=1+2(\omega+\omega^{-1})$ and reduce at $\omega=3$ modulo 11. The fifth cyclotomic polynomial vanishes there, $f$ becomes $(0,0,7,1,1)$ and $c=(4,5,9,5,10)$. The denominators are units. The values $R(1,2),R(2,3),R(3,1)$ reduce to $8,9,8$, with sum $3$ modulo 11. The triangle identity therefore fails already in characteristic zero. This argument reduces a necessary identity involving only the printed coefficients, without having to reduce the unknown correction.

Consequently the literal combination cannot pass this local boost test. The calculation does not rule out a different integrability mechanism. It gives a reason to check label order and the actual simulated matrices before transferring a fit between conventions. I cannot infer which matrices were used for the figure.

## 3. Velocity-independent spectrum diagnostic

For the conventional periodic parafermion clock realization, the two spin-field dimensions are $x_j=j(5-j)/35$ for $j=1,2$, hence $4/35$ and $6/35$. They follow from the diagonal order fields with holomorphic weights $j(j+2)/28-j^2/20$. The unit charges can be interchanged with the double charges by group automorphism. A single component should give a neutral vacuum and two charged conjugate pairs with leading gaps in the ratio $1:1:3/2:3/2$. An unequal left and right velocity does not split these spinless conjugates. The second alternating component merely duplicates the spectrum. This diagnostic assumes the usual untwisted realization and a nonsingular finite velocity.

The table gives $N(E_Q-\min E)$ for each charge-sector minimum. The $N=5$ row comes from Lanczos diagonalization over all momenta. The other rows are variational estimates with a periodic Hamiltonian and finite open-ended MPS, retaining up to 64 states on a cut. They are not certified eigenvalues.

| $N$ | 0 | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
| 5 | 0.90348 | 0 | 0.16649 | 1.61967 | 2.54027 |
| 10 | 3.1015 | 1.5000 | 0.2280 | 0 | 0.9450 |
| 15 | 1.8490 | 0.5632 | 0 | 0.2038 | 1.2205 |
| 20 | 0.8206 | 2.6587 | 0.9641 | 0.0627 | 0 |

At $N=10$, a separate Lanczos calculation in the zero crystal momentum block gives the minima within that block as $(4.87651837,4.71809404,4.59088223,4.56805127,4.66247891)$. This checks the variational scale but does not exclude lower states in other momentum blocks. At $N=20$, increasing the retained dimension to 96 gives $(8.972284,9.065211,8.980324,8.935009,8.931575)$, or scaled differences approximately $(0.814,2.673,0.975,0.069,0)$. The smallest estimated splitting is comparable with the change of individual energies under refinement. The much larger spread of the remaining minima survives. Independent alternating product seeds at dimension 72 give $8.97449,8.98207,8.93361$ in sectors 0, 2, 4 at that size. Sector truncation, metastability of variational sweeps, and slow crossover remain possible. In particular, the $N=15$ charge-four estimates vary by about 0.008 between different seeds and bond cuts.

An offset of all charges cannot repair the discrepancy in the sorted gaps. The ratios of largest to smallest positive entries are roughly 15, 14, 9 and 42 in these four rows, compared to $3/2$ for the target towers. In the literal neutral-vacuum assignment even the ordering is problematic. This evidence disfavors the simple periodic parafermion interpretation at the accessible lengths. It does not discriminate between an incommensurate crossover, additional effective sectors, and a different asymptotic theory. Establishing a nonzero limiting splitting would require larger commensurate rings with controlled sector errors.

## 4. The alternative labels suggested in review

For the modified operator $P_1+\gamma P_2+P_3$ the centered list is $g=(\gamma,1,0,0,1)$, since $g_j=f^{\rm new}_{j+2}$. On each clock component conjugate by the product of $Z_i^{-2}X_i^{2i}$ over the sites. It sends $X_i$ to $\omega^2 X_i$ and $Z_i$ to $\omega^{2i}Z_i$, hence every oriented bond to $\omega^2 Z_i^\dagger Z_{i+1}$ when $5\mid N$. Thus each local polynomial is shifted to the centered list. Other lengths would require keeping track of a boundary twist.

The centered Fourier coefficients are
$$
 d_0=(\gamma+2)/5,\qquad d_k=(\gamma+2\cos(2\pi k/5))/5\quad(1\le k\le4).
$$
For $\gamma=3+\sqrt5$, $d_1=d_4>0$ and $d_2=d_3>0$ with $d_1/d_2=(1+\sqrt5)/2=\sin(2\pi/5)/\sin(\pi/5)$. Hence, apart from $2Nd_0 I$, the Hamiltonian equals
$$
 d_1\sin(\pi/5)\sum_{i=1}^N\sum_{k=1}^4
 \frac{X_i^k+(Z_i^\dagger Z_{i+1})^k}{\sin(\pi k/5)} .
$$
This has positive coupling, i.e. the antiferromagnetic sign. [Finch, Flohr and Frahm, Sections II and IV.2](https://arxiv.org/pdf/1710.09620) report $c=1$ at $(n,\ell_{\rm FZ},J)=(5,1,+1)$, distinct from the ferromagnetic parafermion assignment. At $\gamma=-2-\sqrt5$ the nonconstant coefficients are the negatives of those above with the two harmonic pairs interchanged. The relabeling $|a\rangle\mapsto|2a\bmod5\rangle$ sends $X$ to $X^2$ and $Z$ to $Z^3$, effecting precisely this interchange on the even list. Thus the second choice has the opposite sign after a permutation and a constant shift.

For both choices one may set the boost correction to zero. In the notation of Section 2, substituting $d_k$ gives $M(k,\ell)-M(\ell,k)=0$ for all 16 pairs of nonzero indices. A finite exact verification is given in [the cyclotomic check](labels.py) and [its output](labels_output.txt). It works in the integer polynomial quotient by $1+x+x^2+x^3+x^4$ and multiplies every coefficient by five before testing the homogeneous cubic. Terms with a zero index cancel between consecutive oriented pairs because their coefficients are opposite under index exchange. Translating each polynomial by the same cyclic shift just multiplies $M(k,\ell)$ by a common phase depending on $k+\ell$. This algebraic check also works locally without imposing $5\mid N$.

These conclusions and the proposed change of labels follow the reviewer's observation. The change is consistent with the local test but does not establish which operator was simulated in Fig. 21. No identification of the continuum limit of the printed Hamiltonian is proved here.

## Reproduction

Run `python -B -I -X utf8 check.py` with one BLAS thread. [Output](check_output.txt) gives the exact residue test, small-ring diagonalizations and the five sectors of each sweep. Flags `--momentum`, `--larger` and `--alternate` reproduce respectively the optional $N=10$ momentum calculation, higher bond dimension and alternate starts. The clock code uses TeNPy 1.1.0. MPS output columns are $N,Q$, bond limit, alternate-seed flag, normalized energy, last sweep maximum discarded weight, and entropy at one cut. The discarded weight is no global energy error estimate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, TeNPy 1.1.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
