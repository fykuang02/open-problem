# A finite-volume lower bound with an occupation penalty

Set $V=16^2$, $U=8$, hopping $t=1$ and periodic boundaries. Write $K$
for the one-particle hopping including both spins. In the site basis it
has entry $-1$ along nearest-neighbor bonds and zero diagonal. Put
$$
 G_{ab}=\langle c_b^\dagger c_a\rangle,\quad
 n=V^{-1}\operatorname{Tr}G,\quad R=\operatorname{Tr}G(I-G),\quad
 D_W=\sum_x\det G_x,\quad E_W=\operatorname{Tr}KG+U D_W.
$$
Here $G_x$ is the on-site two-spin compression, $0\le G\le I$, and
$n=7/8$ for H2. No symmetry is assumed of $G$. With
$D=\sum_x n_{x\uparrow}n_{x\downarrow}$, the true energy satisfies
$E=E_W-U\delta$ for $\delta=D_W-\langle D\rangle$. The normal Wick
expression $E_W$ omits all anomalous and connected contributions.

Let $\Theta$ be the antiunitary product of the sublattice sign
$(-1)^{x_1+x_2}$ and spin time reversal $i\sigma_y$ times complex
conjugation in the site basis. Write $\widetilde A=\Theta A\Theta^{-1}$
and $T=\operatorname{Tr}G\widetilde G\ge0$. The tilde operation squares to
the identity on matrices. For $k\in(2\pi/16)\{0,\ldots,15\}^2$ let
$\varepsilon_k=-2(\cos k_1+\cos k_2)$. Choose any
$$
 h>0,\qquad 0<b_k\le\frac{1}{4h},\qquad
 \overline b=\frac1V\sum_k b_k\le\frac1U.
$$
Then
$$
 \boxed{\quad E_W/V\ \ge\ B(h,b;n)+h(R+T)/V,\qquad
 B(h,b;n)=\frac{Un^2}{4}+h(1-n)
     -\frac1V\sum_k\left(b_k\varepsilon_k^2+\frac1{4b_k}\right).\quad} \tag{1}
$$

## Proof

Write $G_x=(n_x I+\mathbf m_x\cdot\boldsymbol\sigma)/2$,
$\mathbf w_x=U\mathbf m_x/2$, $w^2=V^{-1}\sum_x|\mathbf w_x|^2$
and $H=K-\bigoplus_x\mathbf w_x\cdot\boldsymbol\sigma$. The identity
$4\det G_x=n_x^2-|\mathbf m_x|^2$ gives
$$
 E_W= U\sum_x n_x^2/4+Vw^2/U+\operatorname{Tr}HG .
$$
The sign reverses every hopping, including the wraps. Spin time
reversal reverses all three Pauli matrices, so $\widetilde H=-H$.
The trace of a product of two Hermitian matrices is real. Hence with
$O=G-\widetilde G$ we have $\operatorname{Tr}HG=\operatorname{Tr}HO/2$.
Also $-I\le O\le I$ and $\operatorname{Tr}O^2=2(nV-R-T)$.

Use $C=\bigoplus_k b_k I_2$ in the momentum basis. Completing a
Hilbert-Schmidt square gives the exact identity
$$
 \operatorname{Tr}HG+\tfrac12\operatorname{Tr}CH^2+
 \tfrac18\operatorname{Tr}C^{-1}
 =\tfrac12\|C^{1/2}H+\tfrac12 C^{-1/2}O\|_{\rm HS}^2
    +\tfrac18\operatorname{Tr}C^{-1}(I-O^2).
$$
This does not require that $H,O,C$ commute. Since $I-O^2\ge0$ and
$C^{-1}\ge4hI$, the last term is at least $h[V(1-n)+R+T]$.
The local field squared has spin matrix $|\mathbf w_x|^2 I$ at $x$.
Its mixed term with $K$ has vanishing spin trace at every momentum.
Consequently
$$
 \tfrac12\operatorname{Tr}CH^2=\sum_k b_k(\varepsilon_k^2+w^2),
 \qquad \tfrac18\operatorname{Tr}C^{-1}=\sum_k(4b_k)^{-1}.
$$
Combining the identities leaves the nonnegative terms
$V(1/U-\overline b)w^2$ and $(U/4)\sum_x(n_x-n)^2$ in addition to (1).

The auxiliary spin field is related to the Hartree-Fock variational
method of [Bach, Lieb and Solovej, Section IV.a](https://arxiv.org/pdf/cond-mat/9312044#page=56).
No half-filling minimizer theorem is invoked. Here the explicit $R+T$
term and the freedom to choose a different $b_k$ at each momentum are
useful at filling $7/8$.

## Integers and the direction of rounding

The witnesses in [check_energy.py](check_energy.py) use the scale
$S=10^{15}$. The five nonnegative values of $2\cos(j\pi/8)$,
$j=0,\ldots,4$, are
$2,\sqrt{2+\sqrt2},\sqrt2,\sqrt{2-\sqrt2},0$.
Reflection and sign give the full table. For an interval $[l,u]/S$
with $l\ge0$, enclose its square root between
$\lfloor\sqrt{lS}\rfloor/S$ and $(1+\lfloor\sqrt{uS}\rfloor)/S$.
Add the two cosine intervals and square the largest absolute
endpoint to obtain $e_k\ge\varepsilon_k^2$.
For a positive rational input $y$ take
$$
 b_k=\frac1S\min\left\{\left\lfloor\frac{S}{4h}\right\rfloor,
 \left\lfloor\sqrt{\left\lfloor\frac{S^2}{4(y+e_k)}
                    \right\rfloor}\right\rfloor\right\}.
$$
The program checks the constraints by exact rational comparisons and
evaluates (1) with $e_k$ in the subtracted cost. This can only lower
the bound. The parameters are explicit choices. Neither optimality
nor any numerical root solve is needed. For comparison $h=2$,
$b_k=1/8$ gives $B=-23/32$ using $V^{-1}\sum_k\varepsilon_k^2=4$.

## Immediate consequences

At $n=7/8$ the first witness gives $B>-0.701758$. Every Gaussian
state with this mean number obeys $E\ge E_W$ by Wick's rule, since
its extra on-site contribution is the squared anomalous amplitude.
An arbitrary product of independent up and down sectors with definite
numbers also has $E=E_W$. The energy bound survives a classical
mixture even if only its mean density is specified, by convexity
of $B$ in $n$ for fixed weights.

For an arbitrary state with $E/V<-0.7601$ at this filling the first
witness gives a necessary extensive correlation correction
$$
 \delta > 1.8669 + \frac{1.90466341}{8}(R+T).
$$
This is a lower bound on a **total** deficit in expected doubly
occupied sites. It is not a bound on a pair correlation at long distance.
