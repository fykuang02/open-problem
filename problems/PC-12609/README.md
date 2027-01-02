# Can one orbital-odd diagonal-bond attraction give both transition scales in Sr₂RuO₄?

A second-neighbor singlet on the quasi-one-dimensional orbital doublet can supply a g wave. This is a starting point from [Yuan, Berg and Kivelson, Tables II–IV](https://arxiv.org/pdf/2209.14310), who also exhibit accidental degeneracy using several interactions. Their [earlier work](https://arxiv.org/abs/2106.00935) studies effects of strain near such degeneracy. [Wang, Wang and Kallin](https://arxiv.org/abs/2207.11180) examine extended repulsions with additional structure in RPA. I isolate a narrower question. If one uses precisely the same attraction on the two diagonal orientations, can the associated orbital-odd d and g partners already be near-degenerate? The answer in a leading-log calculation depends strongly on hybridization, even at fixed pairing coupling.

## Kernel and one-moment condition

Work in the mirror block paired with its time reverse, in units $t_x=165$ meV. Put $M=\mathrm{diag}(1,-1,0)$ on the two quasi-1D orbitals and the planar orbital. Take the interaction to be $-2V$ times the sum of projectors in the sense of outer products on the two **unnormalized** singlet form factors $M\cos(k_x\pm k_y)$, $V>0$. A singlet pair on each diagonal is formed with opposite coefficients for the first two orbitals. The sum equals $-V$ times the two outer products on

$$
D=M\,2\cos k_x\cos k_y,\qquad G=M\,2\sin k_x\sin k_y .
$$

Indeed the two cosine factors are half the sum and difference of the scalar factors here. Since $M$ has $B_{1g}$ symmetry, these give total $B_{1g}$ and $A_{2g}$. There is only one strength. This deliberately omits the other interactions of the cited studies.

On a nondegenerate sheet within the block, time reversal projects $M$ to $p_j=\langle u_j|M|u_j\rangle$. Keep only the intraband Cooper logarithm with the same energy cutoff in both channels. Write $x=\cos k_x$, $y=\cos k_y$ and $\langle f\rangle=\sum_j\int f_j\,\delta(E_j)\,d^2k/(2\pi)^2$ for the block. The cross term vanishes by reflection. The two nonzero eigenvalues are $V I_d,V I_g$ with

$$
I_d=4\langle p^2 x^2 y^2\rangle,\qquad
I_g=4\langle p^2(1-x^2)(1-y^2)\rangle.
$$

Thus the whole splitting is $4V\langle p^2(1-x^2-y^2)\rangle$ in the order g minus d. Hybridization changes both the contours and the polarization. An unweighted average over the sheets can even give the opposite sign. The linearized scales obey $\ln(T_g/T_d)=(1/I_d-1/I_g)/V$. These are the bare tendencies in the normal state, irrespective of later coexistence.

## Evaluation with the three-orbital dispersion

Use the block of Eq. (2) and dispersions (12)–(14) in [Yuan et al.](https://arxiv.org/pdf/2209.14310). Explicitly

$$
H=\begin{pmatrix}
e_x&u-is&s\\
u+is&e_y&-is\\
s&is&e_z
\end{pmatrix},\quad
e_x=-1.08-2x-0.16y,\quad e_y=e_x(y,x),
$$

$$
u=4h\sin k_x\sin k_y,\quad s=30/165,\quad
e_z=-(119/165)(1.48+2x+2y+4r_z xy).
$$

The reference hybridization $h=t_h/t_x$ is 0.13. I vary $r_z=t'_z/t_z$ as an explicit illustrative input because the numerical row following (14) does not fix it. The two-orbital control deletes the last row and column, retaining the spin-orbit term within the doublet.

For reproducibility let $P=e_xe_y-u^2-s^2$. For three orbitals set

$$
F=\det H=P e_z-s^2(e_x+e_y+2s),\quad
L=P+(e_x+e_y)e_z-2s^2,\quad N=(e_y-e_x)e_z.
$$

For two orbitals take $F=P,L=e_x+e_y,N=e_y-e_x$. On a simple zero, $\mathrm{adj}(H)=L|u_j\rangle\langle u_j|$, so $p=N/L$ and $\sum_j\delta(E_j)=|L|\delta(F)$. For either squared form factor $f$, split the contour integral by the partition with weights $F_{k_x}^2/|\nabla_k F|^2$ and $F_{k_y}^2/|\nabla_k F|^2$. The terms agree by interchange symmetry. Integrating over $k_y$ in the second term gives

$$
\langle f\rangle=\frac{2}{\pi^2}\int_0^\pi dk_x
\sum_{-1<y<1:\, F=0}\frac{f|L||F_y|\sqrt{1-y^2}}{F_x^2(1-x^2)+F_y^2(1-y^2)} .
$$

Here $F_x,F_y$ denote derivatives in the cosine variables. This avoids dividing by a small transverse velocity at ordinary turning points. We assume regular contours and exclude critical points exactly at the Fermi energy.

The program solves at most a cubic at each midpoint. At $h=0.13$ the results are

| orbitals and $r_z$ | $I_d$ | $I_g$ | $I_g/I_d$ | ratio if $p^2$ is replaced by 1 |
|---|---:|---:|---:|---:|
| two | 0.18814 | 0.27126 | 1.44185 | 2.28217 |
| three, 0.33 | 0.16489 | 0.23382 | 1.41802 | 1.45341 |
| three, 0.36 | 0.16344 | 0.23217 | 1.42047 | 0.91361 |
| three, 0.39 | 0.16222 | 0.23035 | 1.41999 | 0.64903 |

The final column is a diagnostic of weighting only. At these four settings the changes of the projected integrals between 8192 and 65536 midpoints were below $2\,10^{-7}$. The check also compares cofactor polarizations to direct diagonalization. These are numerical convergence checks, without certified quadrature error.

For $r_z=0.36$, increasing $h$ to 0.20, 0.25, 0.30 gives ratios 1.1833, 1.0253, 0.8844. A crossing appears near 0.2585. Keeping **the same** $V=1.4$ in the stated convention gives $\ln(T_g/T_d)$ about $0.081$, $0.00005$, $-0.083$ at $h=0.253,0.2585,0.264$ respectively. Thus the mechanism can put the scales within ten percent at those model points, but requires roughly twice the reference hybridization. These are illustrative Hamiltonians, without refitting the chemical potential or imposing the measured filling at the changed hoppings.

## How large an omitted term is needed at the reference hopping?

Within the common-log approximation take $\lambda=VI_g\le0.20$ and $I_g/I_d\ge1.41$ as suggested by the reference cases. Add any self-adjoint symmetry-preserving dimensionless pairing kernel of norm at most $0.13\lambda$ in the same Fermi-surface inner product. By the variational principle the largest g eigenvalue is at least $0.87\lambda$ while the largest d eigenvalue is at most $(1/1.41+0.13)\lambda$. If both are attractive then

$$
\ln(T_g/T_d)\ \ge\
5\left[(1/1.41+0.13)^{-1}-0.87^{-1}\right]>0.21>\ln 1.10.
$$

Thus small additions in this norm cannot restore near equality at weak coupling. This bound assumes a fixed normal-state measure. Corrections to the band structure, finite energy terms beyond the common logarithm, other bond channels or substantial pairing on the planar orbital can change the conclusion. I do not establish the actual microscopic interaction in the material, or selection of a relative phase below the transitions.

## Research record

[PC-12609](https://openrsi.foundation/openrsi-physics/commons/p/PC-012609/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy contour integration compares grid refinements, evaluates determinant residuals and checks the cofactor polarization by direct diagonalization. The program also varies hybridization and tests the operator-norm threshold.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
