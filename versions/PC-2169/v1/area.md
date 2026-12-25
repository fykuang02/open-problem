# Transport of ordered spin pairs near the inverse-square endpoint

Let $t\to\infty$ with $\kappa\sqrt t\to0$ and use $J=1$, including $\kappa=0$ by continuity. The parameter $u$ denotes macroscopic time, so Heisenberg evolution is $e^{iut L}$ with $L=[H,\cdot]$. Unless an observable-space fiber is indicated explicitly, $L$ acts on the zero-momentum trace space per site. Write $\theta_x$ for translation, $S^\pm=S^1\pm iS^2$ and $s^\pm=S_0^\pm$ in the anchored Pauli-word space $\mathcal K$. The norms are $\|s^\pm\|^2=1/2$. All products representing translation sums are centered by subtracting their trace before passage to the per-site space.

This argument lifts the one-spin result to two independent slots. For a fixed $A>0$ and a smooth function $\phi$ supported in a bounded interval of $[0,\infty)$, one example is
$$
 Z_{At}=\sum_x\sum_{r\ge1}\phi(r/(At))\,(S_x\times S_{x+r})^3.
$$
With $w(y)=\operatorname{sgn}(y)\phi(|y|/A)$ one has
$$
          \frac{Z_{At}}{\sqrt t}
             =\frac i{2\sqrt t}\sum_{x,r}w(r/t)
                            S_x^+ S_{x+r}^- .                     \tag{A1}
$$
The sign follows from $(S_i\times S_j)^3=i(S_i^+ S_j^- - S_i^- S_j^+)/2$. Thus it suffices to use the charge $+1$ slot first and the charge $-1$ slot second, allowing both signs of the separation. We give a norm statement including passage through zero separation.

## 1. One-spin inputs

We use [the velocity construction](velocity.md). In the notation of that argument take $D=D_*$ of (V1), $Q_t^3=Q(t)$ with $\phi_0$ the cutoff of its Section 3, and $L_t^{\rm cut}=L_{\kappa,\le t}$. Formula (A2) below is (V6), and (A3) is (V3).

We specify the inputs from the one-spin proof so that momentum signs and domain requirements are explicit. Let $Q_t^3$ be its Yangian operator with coefficients $\tanh\kappa\,\coth(\kappa r)\,\phi_0(r/t)$, with $\phi_0$ a fixed smooth compactly supported cutoff equal to one near zero. Write $D_t=[Q_t^3,\cdot]$, on observables or on their fibers, and let $D$ be the self-adjoint limiting commutator in the zero fiber for the $1/r$ kernel. Let $\mathcal C_\pm$ be the closures of the polynomial spans of $s^\pm$ under $D$, and denote the self-adjoint restrictions by $D_\pm$. We use that the polynomial spans are cores for these restrictions. For example the one-spin bound $\|D^n s^\pm\|\le C^n n!$ suffices by the analytic vector theorem on each span. The resulting self-adjoint closures agree with the restrictions since their nonreal resolvents agree with the full resolvent on these subspaces. The two spaces are orthogonal by their distinct charges under rotations about the third axis.

Truncate the Hamiltonian to bonds of length $\le\lfloor t\rfloor$ and denote the corresponding commutator by $L_t^{\rm cut}$. Put
$$
             X_{n,t}^{\pm}=D_t^n S_0^\pm,\qquad
             x_n^\pm=D_\pm^n s^\pm .
$$
The input is the following convergence of anchored fiber vectors at each fixed $n$, locally bounded in $p$ and pointwise in $p$,
$$
 \begin{aligned}
  X_{n,t}^{\pm}(p/t)&\longrightarrow x_n^\pm ,\\
  \big(t L_t^{\rm cut} X_{n,t}^{\pm}\big)(p/t)
                         &\longrightarrow \pm p\,x_{n+1}^\pm.
 \end{aligned}                                                   \tag{A2}
$$
The convention for the transform is $X(k)=\sum_a e^{-ika}X_a$ for the coefficient vector of words anchored at $a$. Both types of observables in (A2) have bounded numbers of occupied sites and support in $[-C_n t,C_n t]$, with $C_n$ depending on the fixed degree. A scalar term, if present, is removed. In fact each has nonzero spin charge.

For clarity the truncation is harmless on any fixed finite set of occupied-site sectors, uniformly in momentum. For words with at most $b$ occupied sites,
$$
           \|(L-L_t^{\rm cut})V\|
             \le C_b\Big(\sum_{r>t} h_r^2\Big)^{1/2}\|V\|
             \le C_b t^{-3/2}\|V\|,                             \tag{A3}
$$
where $h_r=\sinh^2\kappa/\sinh^2(\kappa r)\le r^{-2}$. For the part increasing the occupied-site count, each output has at most $C_b$ possible inputs with specified acting bond, since the added site and the other endpoint are in the output. This remains true after folding to anchored words with the momentum phases. Cauchy-Schwarz over these choices and summing the squares of the bond coefficients for each input gives (A3). The decreasing part is the adjoint between neighboring size sectors, and these are the only two possibilities by the Pauli commutator. In particular (A2) follows just as well with the cut if the uncut convergence has already been proved.

## 2. A product estimate including coincident sites

For $f\in C_c^\infty(\mathbb R)$ in the momentum variable let
$$
 b_{t,f}(r)=t^{-1/2}\int f(p)e^{ipr/t}\frac{dp}{2\pi},
 \qquad
 \mathcal B_{t,f}(X,Y)=
           \sum_{x,r} b_{t,f}(r)\,(\theta_x X)(\theta_{x+r}Y).
$$
Centering is understood. For two centered finite observables supported in $[-Ct,Ct]$ and having degree at most $b$ in occupied sites, we claim
$$
 \begin{aligned}
 \|\mathcal B_{t,f}(X,Y)\|\le C_{b,C}
 \bigg[&
   \left(\int |f(p)|^2\|X(-p/t)\|^2\|Y(p/t)\|^2\frac{dp}{2\pi}\right)^{1/2}\\
   &+\int |f(p)|\,\|X(-p/t)\|\,\|Y(p/t)\|\frac{dp}{2\pi}
 \bigg] .                                                        \tag{A4}
 \end{aligned}
$$
Here $t$ is large enough that the support of $f$ lies inside $(-\pi t,\pi t)$. The bound is independent of the number of word shapes in the two observables. No uniformity in the degree is claimed.

For anchored word shapes $P,Q$ write $d$ for the offset of the anchor of $Q$ from that of $P$ after multiplying the translated observables. Before the two words are multiplied, their coefficient at this offset is
$$
         c_d(P,Q)=\frac1{\sqrt t}\int
            f(p)e^{ipd/t} X(-p/t)_P Y(p/t)_Q\,\frac{dp}{2\pi}.
 \tag{A5}
$$
Indeed if the original anchors in $X,Y$ are $a,b'$ then $r=d+a-b'$. Parseval gives the square of the first term of (A4) upon summing $|c_d(P,Q)|^2$ over all $P,Q,d$. For disjoint supports any product word can arise from at most $2^{2b}$ assignments of its occupied sites to the two factors. This proves the requisite bound for that part.

For the intersecting supports use the integral in (A5) before summing over the outputs. At fixed $p$ choose one shared site, for example the leftmost shared site, and reanchor there before folding the output back to a translation class. There are at most $b^2$ choices of the indices of this site in the two ordered words. With these indices fixed, reanchoring the two words preserves the individual coefficient square sums. The phase $e^{ipd/t}$ has modulus one.

We give explicitly the estimate before folding, since multiplication can remove all evidence of the shared sites. For each fixed pattern of the two lists of occupied sites, record which positions are shared and which labels coincide at a shared position. There are only boundedly many such patterns and label choices for bounded $b$. For a particular output with positions still referred to the chosen origin, the visible positions split into positions $U$ exclusive to the first factor, $V$ exclusive to the second, and $W$ shared but surviving with a changed label. The hidden positions $Z$ are shared with equal labels and disappear. Up to phases the coefficient is bounded by
$$
                    \sum_Z |x(U,W,Z)|\,|y(V,W,Z)|.
$$
Here $x,y$ are the two reanchored coefficient arrays at momenta $-p/t,p/t$. Unallowed patterns can be omitted, and including extra terms in the upper bound causes no problem. By Cauchy-Schwarz in $Z$, summing the squared bound over $U,V,W$ gives at most $\|x\|^2\|y\|^2$. Indeed one first sums independently in $U,V$ at fixed $W$, then uses the product of the two sums over $W$. This also covers a hidden origin. A constant output is removed by centering.

Each nonempty output lies in $[-2Ct,2Ct]$ relative to the chosen origin. Folding translations onto one anchored word can therefore cost at most $C'\sqrt t$ in norm, by Cauchy-Schwarz. This is exactly compensated by the $t^{-1/2}$ in (A5). Integrating the resulting bound proves the second term of (A4). For fixed observables of bounded support independent of $t$ the folding cost is bounded, so the entire intersecting part tends to zero.

## 3. The limiting norm of the products

Suppose $X_t,Y_t$ have the support and degree bounds of (A4), with charges $+1,-1$ respectively. Suppose $X_t(-p/t),Y_t(p/t)$ converge on compact momentum intervals to $x(p),y(p)$ in $\mathcal K$, pointwise with locally uniform norm bounds. In our applications the limits are constant vectors or fixed vectors times $\pm p$. For any finite linear combination with these properties,
$$
 \lim_{t\to\infty}\left\|\sum_j\mathcal B_{t,f_j}(X_{j,t},Y_{j,t})\right\|
   =\left\|\sum_j f_j(p)x_j(p)\otimes y_j(p)\right\|
                    _{L^2(dp/(2\pi),\,\mathcal K\otimes\mathcal K)} .
 \tag{A6}
$$
In stating (A6) it is enough to take the indicated polynomial limits, as we do here.

First consider fixed finite-word shapes as factors. On replacing $b_{t,f}$ by its restriction to $|r|>M$, where $M$ is any sufficiently large constant for these shapes, the error tends to zero by (A5) or direct inspection. In the norm square of the remaining product sum, factors in one pair have supports far apart. A configuration can contribute only when both centers have partners in the other pair, since each factor is centered. A center can have only one partner, and the trace factors into the two corresponding pair traces. An exchanged pairing vanishes because the two factors have opposite charges. Thus the norm square is obtained by pairing like slots only. Equivalently in (A5) the widely separated clusters have a unique left-right decomposition, and reversing the two slots is orthogonal by charge. The paired norm is exactly the Parseval expression for the tensor product in (A5), up to the vanishing contribution of bounded offsets. This argument also applies to inner products between terms in a finite sum, taking $M$ large for all of them. Shapes may be projected to their specified spin charge since global rotations about the third axis preserve the occupied set.

For the general factors, first approximate each limiting vector by a finite-word vector of the same charge, retaining any polynomial momentum multiplier. For a factor with limit $P(p)x$ the comparison with a fixed approximate vector $x'$ uses (A4) with the difference of its fiber and $P(p)x'$ inside the bounds. This is valid by the very proof of (A4), which uses only the coefficient arrays inside (A5), allowing scalar momentum multipliers. Equivalently the polynomial can be moved onto $f$. The approximating vector is realized by a fixed linear combination of words anchored at zero. The limiting vectors have bounded degree, since the fibers before the limit have bounded degree. We may thus use a common $b,C$ for each fixed finite list and every required accuracy, with the threshold for $t$ depending on the fixed word supports. Dominated convergence in (A4) and then passage to arbitrarily accurate approximants prove (A6). In particular, all contributions from coincident supports disappear in this limit. The constant depending on the degrees in (A4) does not enter (A6).

## 4. The two-slot propagator

On
$$
       \mathscr H=L^2(\mathbb R,dp/(2\pi),\mathcal C_+\otimes\mathcal C_-)
$$
use the self-adjoint multiplication operator
$$
             \mathsf G=-p(D_+\otimes1+1\otimes D_-),               \tag{A7}
$$
defined by the joint spectral calculus. A core $\mathscr D$ consists of finite sums of $f(p)x_n^+\otimes x_m^-$ with $f\in C_c^\infty(\mathbb R)$. In fact first truncate simultaneously in $p$ and in the two spectral variables of $D_\pm$. These truncations converge in graph norm by dominated convergence. On a bounded spectral box finite sums of simple tensors approximate in norm and hence graph norm. Each cut vector in an individual slot can then be approximated in its own graph norm by the one-slot core, and the momentum factors by smooth functions of bounded support. On simple tensors these approximations converge in the graph norm of (A7).

Lift a core vector by linearity on any fixed representation,
$$
       [f(p)x_n^+\otimes x_m^-]_t
                      =\mathcal B_{t,f}(X_{n,t}^+,X_{m,t}^-).
$$
Different finite representations give differences tending to zero by (A6). In particular a lift can be chosen on each finite list of core vectors consistently with linear combinations. For $F\in\mathscr D$ we have
$$
        \|[F]_t\|\longrightarrow\|F\|,\qquad
        \|tL [F]_t-[\mathsf G F]_t\|\longrightarrow0 .           \tag{A8}
$$
For the second statement, (A3) allows replacement by $L_t^{\rm cut}$ since the lifted vector has bounded degree and norm at fixed core data. Apply the derivation to the two factors in order. Formula (A2) at $-p$ in the positive slot and $p$ in the negative slot gives $-p x_{n+1}^+$ and $-p x_{m+1}^-$ respectively. Thus (A6) applied to the difference gives the second assertion with precisely the sign in (A7). The product rule is legitimate on finite partial sums and passes to the full sums in relative offsets by the rapid decay of $b_{t,f}$ at fixed $t$. Alternatively $L_t^{\rm cut}$ is bounded on each fixed finite collection of size sectors.

Here is the precise strong-limit meaning when the spaces differ. A family $U_t$ represents $U\in\mathscr H$ if
$$
                  \lim_{t\to\infty}\|U_t-[F]_t\|
                           =\|U-F\|\quad(F\in\mathscr D).
$$
It suffices to have arbitrarily good approximations by core vectors in both norms in the limit superior, by (A8) and the triangle inequality. If $U_t$ represents $U$, then
$$
                   e^{iutL}U_t\quad\text{represents}\quad
                   e^{iu\mathsf G}U                              \tag{A9}
$$
for every fixed $u$. The approximations may be made uniformly on bounded intervals of $u$.

For completeness, start with $U\in\mathscr D$. The exact curve $H(u)=e^{iu\mathsf G}U$ is continuously differentiable in norm and continuous in graph norm. On a fixed bounded interval containing zero, interpolate it by a polygonal curve through a fine mesh of times including zero. Approximate each of the finitely many sampled values by a core vector with graph error at most the square of the mesh length, taking $U$ exactly at zero. For a uniform mesh on each side of zero the resulting curve $h$ approximates $H$ uniformly in graph norm, and $h'$ approximates $H'$ uniformly away from the finitely many vertices. This follows from uniform continuity of the derivative and the error in the difference quotients. In particular $\|h'-i\mathsf G h\|$ is uniformly small on every open segment. Lift by the same linear interpolation between the selected representatives. For this fixed mesh, (A8) gives convergence of the lifted defects in norm to the norms of the corresponding defects of $h$, uniformly on each segment since only a finite list with bounded scalar coefficients is used. By Duhamel the evolved initial lift stays within the time integral of the lifted defect from the lifted polygonal curve. Taking $t\to\infty$ first and then refining the mesh proves (A9) on the core. Density and unitarity prove it for the stated families. No growth estimate for a product bound with the approximation degree is needed.

## 5. Interpretation for the area

For $w$ as in (A1), put $\widehat w(p)=\int e^{-ipy}w(y)\,dy$. The initial vector $Z_{At}/\sqrt t$ represents
$$
                 U(p)=\frac i2\,\widehat w(p)s^+\otimes s^- .
$$
Indeed for the two bare spins, the products at different nonzero signed offsets are orthogonal in the per-site norm, including opposite offsets by the spin charges. Their squared norms are $1/4$. The centered term at zero has bounded norm. Thus for any $f\in C_c^\infty(\mathbb R)$ the error on replacing the sampled $w$ by the inverse transform of $f$ has squared norm tending to $\frac1{16}\int|\widehat w-f|^2\,dp/(2\pi)$ by Riemann sums and Plancherel. A jump at zero is immaterial. By (A9),
$$
       e^{iutL}\frac{Z_{At}}{\sqrt t}
        \quad\text{represents}\quad
         \frac i2\,\widehat w(p)
              (e^{-iup D_+}s^+)\otimes(e^{-iup D_-}s^-).         \tag{A10}
$$
The same argument permits any compactly supported bounded piecewise smooth signed separation weight, or the corresponding positive and negative charge order chosen consistently.

More explicitly let $\nu_\pm$ denote the spectral probability measures of $D_\pm$ in the normalized vectors $\sqrt2\,s^\pm$. The limit of the squared displacement in per-site norm is
$$
 \lim_t \left\|(e^{iutL}-1)\frac{Z_{At}}{\sqrt t}\right\|^2
   =\frac1{16}\iint
        \int_{\mathbb R}
           |w(y-u(v_++v_-))-w(y)|^2\,dy\,
                          d\nu_+(v_+)d\nu_-(v_-).                \tag{A11}
$$
This follows from (A10), joint spectral calculus and Plancherel. In terms of the two physical one-spin velocity operators $D_+$ and $-D_-$, the random variable $v_++v_-$ is their velocity difference. A spin rotation by $\pi$ around the first axis exchanges the two initial vectors and sends $D$ to $-D$, so the physical velocities are independent draws from the same distribution. The single-spin distribution is symmetric as well by spatial reflection. In particular the ordered pair retains both velocity labels even when their macroscopic positions cross.
