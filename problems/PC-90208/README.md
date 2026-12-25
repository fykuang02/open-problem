# Exact three-site termination depends on the bond representative

[PC-090208](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090208) · Feng-Yuan Kuang

## Scope and theorem

The general convergence question has positive answers in [#2283](https://github.com/OpenRSI-Foundation/physics-commons/issues/2283) and [#2499](https://github.com/OpenRSI-Foundation/physics-commons/issues/2499). [#4426](https://github.com/OpenRSI-Foundation/physics-commons/issues/4426) treats exact finite termination for commuting interactions. Here I give a necessary and sufficient condition for exactness already at $n=3$ for a **noncommuting**, interacting qubit family. It produces a pair with the same periodic Hamiltonian in common energy units but different termination behavior, although the hierarchy already optimizes over all additive divergences.

Use the exact hierarchy of [Rai et al.](https://arxiv.org/abs/2411.03680) in the question. Work before normalization, in bond order $00,10,01,11$, with
$$
h=0\ \oplus\begin{pmatrix}a&-t\\-t&b\end{pmatrix}\oplus E,
\qquad a,b,E,t>0,\quad ab>t^2 .
$$
Take algebraic entries and at the end divide each bond by its norm. All gap quantities scale linearly, as is seen by rescaling the divergence variable quadratically. Write
$$
c=a+b,\quad d=c-2t,\quad K=2ab+ct,
\qquad H=E^2+(c+2t)E+ct+2t^2-2ab .
$$
Define the closed interval $I$ and the real number $x_*$ by
$$
I=\frac t2[c-\sqrt{c^2-4t^2},c+\sqrt{c^2-4t^2}],
\qquad x_*=\frac t2(3a-b).
$$
Then $\Delta=d$ and $\gamma_3=d$ **if and only if**
$$
3E\ge d,\qquad
K(H+2t^2)\ge t^2(c+2E+2t)^2,\qquad
K(H-2t^2)\ge 4\,\operatorname{dist}(x_*,I)^2. \tag{1}
$$
If these hold, all higher levels are exact since the additional disjoint anticommutators are positive (extend the shorter divergence by a trailing identity). Strict failure of any one gives $\gamma_3<d$.

For instance, fix $c=2,t=1/4,E=1/2$. At $(a,b)=(1,1)$ the second inequality has margin $-9/64$. At $(3/2,1/2)$ it has margin $47/64$, and taking $x=at$ in the test below works. The bond difference is $\tfrac12(n_1-n_2)$ with $n=|1\rangle\langle1|$, hence the sums on **all** rings agree before the separate normalizations. Thus the scale-free ratios $\gamma_3/\Delta$ differ. The nonlinear truncation to overlapping pairs retains information about the chosen representative.

## Ground state and gap

The bond kernel is exactly the vacuum. In particular $h\ge\epsilon(n_1+n_2)$ for some $\epsilon>0$. To check uniqueness even for infinite-volume ground states defined by local stability, reset any finite interval to vacuum. The expected energy removed on its interior bonds cannot exceed the replacement cost at the two crossing bonds, bounded by $2\|h\|$. This local channel inequality follows by summing the ground-state inequalities $\omega(A^*[H,A])\ge0$ over its Kraus operators $A$. Thus the total expected number of occupied sites is finite. On expanding the interval to infinity the crossing replacement cost tends to zero, since after reset it is bounded by $\|h\|$ times the sum of the mean occupations just outside. Every bond therefore has zero energy. The vacuum product state is injective with bond dimension one.

The commutator of adjacent terms has a one-particle matrix element of magnitude $t^2$ between the outer sites. On a ring lower bound the hopping by $-t$ times the projector onto single occupation of the bond. In any nonempty configuration short of full occupation, the counts of $10$ and $01$ are equal to the number of occupied clusters. The diagonal lower bound is $d$ per cluster plus $E$ per $11$ bond. The full state has energy $LE$. The uniform one-particle state has energy $d$. Consequently the periodic gap equals $d$ for all sufficiently large $L$. Summing a feasible three-site certificate on large rings and adding the omitted positive terms yields $H_L^2-\delta H_L\succeq0$, so $\gamma_3\le d$.

## Exact elimination of the divergence

At a finite supremum approached by feasible values, the positive corrected operators have bounded trace since the divergence is traceless. A convergent subsequence and the closed image of the finite-dimensional divergence map give attainment. Feasibility at $d$ can therefore decide equality. Averaging a putative certificate over particle-number rotations and complex conjugation allows a real, number-conserving divergence.

Put $f(h)=h^2-dh$. Shift half of this term to the right. The original expression at $d$ becomes
$$
M=\tfrac12(f(h_1)+f(h_2))+\{h_1,h_2\}+Y_{23}-Y_{12}.
$$
Thus the original witness is $Y+f(h)/2$. Subtract a scalar to set $Y_{00,00}=0$. Write $u=Y_{11,11}$. The vacuum block vanishes and the full block is $E(3E-d)$.

In the one-particle basis $100,010,001$, the all-ones vector has zero quadratic form. The two $f$ terms contribute $a^2+b^2+2t^2-2ct-d(c-2t)$ in sum after halving, the anticommutator contributes $2(b-t)(a-t)$, and the divergence sums to zero. Therefore positivity forces vanishing row sums. The corner entry is $t^2$ and the trace is $2ct+2t^2$ by direct expansion. With $x=M_{100,100}$, these conditions force
$$
P=\begin{pmatrix}
x&-x-t^2&t^2\\
-x-t^2&ct+2t^2&-y-t^2\\
t^2&-y-t^2&y
\end{pmatrix},\quad y=ct-x .
$$
The form is determined by the two outer coordinates after subtracting the middle coordinate from all three. The outer principal minor test gives exactly $x\in I$. Matching the entries uniquely fixes the single-occupation block of $Y$ to
$$
\begin{pmatrix}
(t^2-ab)/2+at-x & x-at\\
x-at & (ab-t^2)/2+at-x
\end{pmatrix}.
$$

In order $110,101,011$ the two-particle block is now
$$
B=\begin{pmatrix}
r&-L&t^2\\-L&K&-R\\t^2&-R&H-r
\end{pmatrix},
\qquad L=t(2a+E+t)-x,\quad R=t(b-a+E+t)+x .
$$
For explicit reconstruction,
$$
r=(-2ab+3aE+4at-bE+E^2+2Et+2t^2-2x)/2-u.
$$
These entries follow by inserting $h_1=E\oplus h_{\rm single}$ and $h_2=h_{\rm single}\oplus E$ on this block. The free $u$ makes $r$ arbitrary.

Eliminate $K>0$ by a Schur complement. The residual two-dimensional matrix has fixed trace $H-(L^2+R^2)/K$, fixed off-diagonal $t^2-LR/K$, and free diagonal difference. It can be positive exactly when its trace is at least twice the absolute off-diagonal. Equalize the diagonals by $r=(H+(L^2-R^2)/K)/2$. The test becomes
$$
K(H+2t^2)\ge (L+R)^2,\qquad K(H-2t^2)\ge (L-R)^2.
$$
Here $L+R=t(c+2E+2t)$, while $L-R=2(x_*-x)$. Projection of $x_*$ onto $I$ gives (1), including all equality cases.

A separate obstruction at every level follows by testing the fully occupied string, giving $\gamma_n\le(2n-3)E$ even though $\Delta=d$ stays fixed as $E$ decreases. This precludes a uniform finite cutoff over this noncommuting family. The criterion does not decide the first successful level when (1) fails or whether every fixed member terminates.

## Reproduction

Run `python -B -X utf8 check.py` with standard-library Python 3. The [output](output.txt) gives both margins and 616 exact rational tests. They build the original eight-dimensional operator, compare every block, and check the two reductions against principal minors. No SDP solver tolerances are involved. [Log](log.md) · [events](trace/events.jsonl).
