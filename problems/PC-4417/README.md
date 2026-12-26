# PC-4417 · A momentum rule and a dimer response identity across the level-six arc

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004417/) · [Log](log.md)

**Result.** In the integer fusion-path sector at $k=6$ and even periodic length, reflection of the couplings across $\theta_{\rm TL}$ preserves each energy with multiplicity and shifts momentum by exactly $\pi$ in the odd label-reflection sector and by zero in the even sector. At $\theta_{\rm TL}$ every odd-sector eigenvalue consequently occurs at least twice. Thus a momentum doublet there, even if exact at all sizes, need not establish a dimer order parameter. For the full chain the thermodynamic response to a staggered singlet-projector source agrees on the two sides of the arc at equal angular distance.

[Gils et al., discussion of Fig. 9](https://arxiv.org/abs/1303.4290) and [Vernier et al., §6.3](https://arxiv.org/abs/1611.02236) already give the level-set reflection and caution about momentum and degeneracies. The refinement here is a local signed map, its momentum selection rule in a specified sector, and its consequence for symmetry-breaking fields. This does not determine all phases.

## 1. A local map of paths

Use the real quantum Racah convention. A periodic integer path $x=(x_0,\ldots,x_{N-1})$ has adjacent pairs in

$$
01,\ 10,\ 11,\ 12,\ 21,\ 22,\ 23,\ 32.
$$

On even positions permute labels by $A=(0\ 3)$ and on odd positions by $B=(1\ 2)$. Denote this staggered permutation by $R$. It preserves the adjacency list. Define $Jx$ by $x_i\mapsto 3-x_i$ everywhere and let $T$ be cyclic translation by one. The signed permutation is

$$
U|x\rangle=\phi(x)|Rx\rangle,\qquad
\phi(x)=\prod_i u(x_i,x_{i+1}),\qquad
u(0,1)=u(3,2)=u(2,2)=-1
$$

with all other $u=1$. The two on-site permutations and the nearest-neighbor diagonal phases give a bounded-depth map on the path labels.

Each two-anyon projector acts on a triple $a,b,c$ by changing the middle label. With endpoints fixed its matrix is the outer product of column $j$ of $F^{a,1,1}_c$ (zero if forbidden). We claim

$$
U P_{j,i} U^{-1}=P_{\rho(j),i},\qquad \rho=(1\ 2),\quad\rho(0)=0. \tag{1}
$$

Only the middle-label signs $u(a,b)u(b,c)$ matter, up to an overall sign on each column. In the nontrivial blocks they are as follows.

| $a,c$ | Middle labels in order | Relative signs up to column sign |
|---|---|---|
| $1,1$ | $0,1,2$ | $+,-,-$ |
| $2,2$ | $1,2,3$ | $-,-,+$ |
| $1,2$ or $2,1$ | $1,2$ | $+,-$ |

Here is an explicit finite verification of (1). Set $[n]=\sin(n\pi/8)/\sin(\pi/8)$, use products for quantum factorials and put

$$
D(x,y,z)=\frac{[x+y-z]![x+z-y]![y+z-x]!}{[x+y+z+1]!}.
$$

Omitting the column-independent overall Racah sign, each entry is

$$
\sqrt{[2b+1][2j+1]D(a,1,b)D(b,1,c)D(1,1,j)D(a,c,j)}
\sum_{z=\max p}^{\min t}
\frac{(-1)^z[z+1]!}{\prod_{v\in p}[z-v]!\prod_{w\in t}[w-z]!},
$$

where $p=(a+1+b,b+1+c,2+j,a+c+j)$ and $t=(a+c+2,a+b+j+1,1+b+c+j)$. Substitute $(Aa,Bb,Ac,\rho j)$ or $(Ba,Ab,Bc,\rho j)$ for $(a,b,c,j)$. Squaring gives the same magnitude in each case, and dividing the signs of transformed and original entries within a column gives the table up to common sign. For instance, in block $(1,1)$ the two transformed nonzero-channel columns have relative signs $-,+,+$ or $+,-,-$, equivalent in their outer products. The [exact check](check.py) uses $[n+1]=\sqrt{2+\sqrt2}\,[n]-[n-1]$ in a real algebraic number field and tests both endpoint parities for all 28 allowed blocks, including the one-dimensional ones. This establishes (1) without inferring it just from fusion multiplicities.

## 2. Momentum, reflection parity and the self-dual point

The sign $\phi$ counts outer labels and $22$ bonds modulo two. It is translation invariant. Under $J$ the $22$ count is replaced by the $11$ count. Their sum is even because a closed path has even many non-loop steps and $N$ is even. Hence $\phi(Jx)=\phi(x)$. To check $\phi(Rx)=\phi(x)$, count the change of $22$ bonds at even sites with label 2. It has the parity of their total number of adjacent odd inner labels, an even number since each adjacent odd outer label must be 3 and each odd 3 has two neighbors labeled 2. The number of outer labels stays fixed. Therefore

$$
U^2=1,\qquad [J,U]=0,\qquad TUT^{-1}=JU.
$$

Conjugating (1) by translation gives the same map of projectors, so $J$ commutes with every projector. For $H(\theta)=\sum_i(-\sin\theta\,P_{1,i}+\cos\theta\,P_{2,i})$,

$$
U H(\theta)U^{-1}=H(-\pi/2-\theta).
$$

The map sends a state with $J$ eigenvalue $\eta$ and $T$ eigenvalue $e^{ip}$ to one with the same $\eta$ and $T$ eigenvalue $\eta e^{ip}$. At the self-dual point the two momenta in the odd sector are orthogonal at identical energy. Here $J$ is the label permutation in this basis. No identification with a particular topological sector is necessary.

At level six the endpoints are $-\arctan\sqrt2$ and $-\arctan(1/\sqrt2)$. They are exchanged. The same identity holds with arbitrary site-dependent coefficients swapped, including a term $-h\sum_i(-1)^iP_{0,i}$ left untouched. The staggered singlet projector changes momentum by $\pi$ and is even under $J$, so a claim of singlet dimerization also requires matrix elements or a field response.

## 3. A bulk identity independent of the path sector

Let $E_N^{\rm op}$ be the minimum energy of $N$ physical anyons with the last physical bond omitted and unrestricted total fusion channel. It already occurs for integer boundary labels. More explicitly, fusing an external label $a$ on the left and ending at $b$ gives by associativity a direct sum of the total-charge spaces $c$ of the physical anyons, with multiplicities $N_{ac}^b$. All open bond operators act only on the physical charge spaces. Thus allowing half-integer path labels cannot lower this open minimum.

For even $N$ let $E_N^{\rm int}$ and $E_N^{\rm all}$ be periodic minima on integer paths and all paths. For a bound $B$ on each bond norm, positivity is unnecessary. One has

$$
E_N^{\rm op}-B\le E_N^{\rm all}\le E_N^{\rm int}
\le E_{N-1}^{\rm op}+2B\le E_N^{\rm op}+3B .
$$

For the upper bound take the open minimizer on $N-1$ physical anyons. Choose $a=b=1$ for total charge $0,1,2$ and $a=1,b=2$ for charge 3. One more spin-1 step closes the path. The last inequality follows by deleting one bond. For a period-two field the even open energies differ from additivity by at most $B$ when two even chains are joined, since any two total charges have some allowed fusion outcome. Dividing into even blocks proves existence of the per-site limit by the bounded boundary cost.

Consequently the full thermodynamic energy density satisfies

$$
e(-\pi/4+\delta,h)=e(-\pi/4-\delta,h).
$$

The right derivatives in $h$ at zero exist by concavity. Their negatives, the field-selected staggered singlet responses, agree at reflected angles. A phase with nonzero response on only one side of a reflected pair would violate this identity. The statement concerns this specific local observable. The energy-density comparison does not extend the finite-size momentum rule to half-integer paths or prove equality of full spectral gaps.

## Verification and scope

Run `python -B -I -X utf8 check.py` with SymPy and compare [output](check_output.txt). In addition to the exact local blocks it checks the signed translation algebra on all integer paths through length ten. The argument constrains diagnostics and possible boundaries at level six. It leaves the actual order, gap, extra transitions and universality classes on the intervening arc, as well as other even levels, undecided.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
