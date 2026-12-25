# The first collision term and the scale of a fixed memory loss

Consider the supersymmetric $t$–$J$ model with electron probabilities $n/2,n/2$ and vacancy probability $1-n$, and the exchange convention of [the width proof](lower.md). Use $g=1$ here, equivalently dimensionless time $t=|g|t_{\rm phys}$ and divide the current correlation by $g^2$. Denote by $K_n(t)$ the zero-momentum spin-current autocorrelation **divided by** $\chi=n/4$, so $K_n(0)=2$. Write $G_{\rm Cat}=\sum_{m\ge0}(-1)^m/(2m+1)^2$.

We obtain a strict effect of the hole density on the slow departure from ballistic spin propagation. The coefficient is
$$
             \mathsf a=\frac{35G_{\rm Cat}-121/18}{\pi^2}
                         =2.56713162\ldots .                       \tag{C1}
$$
Uniformly as $t\to\infty$, $n\downarrow0$ with $nt\to0$,
$$
 \begin{aligned}
 2-K_n(t)&\sim \mathsf a\,nt,\\
 2-M_2(t)/t^2&\sim (\mathsf a/3)\,nt.
 \end{aligned}                                                     \tag{C2}
$$
In particular the onset is linear in the mean number of electrons in a ballistic interval. At all sufficiently large $t$ and $0<n<c/t$ both losses are **strictly increasing** in $n$. The same interval has a full profile estimate in [the dilute limit](dilute.md).

For each sufficiently small **fixed** $\delta>0$ the first times $\tau_K,\tau_M$ at which these two losses reach $\delta$ have order $1/n$. More precisely as $n\downarrow0$,
$$
 n\tau_K=\delta/\mathsf a+O(\delta^2)+o_n(1),\qquad
 n\tau_M=3\delta/\mathsf a+O(\delta^2)+o_n(1).                      \tag{C3}
$$
The errors $O(\delta^2)$ are uniform for small $\delta$, with the $o_n(1)$ taken at fixed $\delta$. We need no claim of a kinetic limit for arbitrary fixed $nt$. This is the time for a specified small loss of ballistic memory. The time to approach a KPZ profile could be much longer.

## 1. A uniform density expansion

Use the periodic **tensor** ring with the same graded swap matrix also on the closing bond. Write $J=\sum_x j_x^s$ on the ring of length $L\ge5$. Condition the product state on exactly $m$ electrons. Within this sector the state is uniform, positions are distinct and the initial spin labels are independent fair signs. As in [the dilute estimate](dilute.md), the static variance of $J$ is $m/2$. In particular
$$
       b_{m,L}(t)=\frac4m\,\langle J(t)J\rangle_{m,L},
                 \qquad |b_{m,L}|\le2  \quad(m\ge1).
$$
The brackets denote the normalized sector trace **without** division by volume. The sector of one electron has free hopping and a conserved uniform current, hence $b_{1,L}=2$. The normalized per-site correlation is exactly a Bernstein polynomial
$$
 K_{n,L}(t)=\sum_{m=1}^L {L-1\choose m-1}
        n^{m-1}(1-n)^{L-m}\, b_{m,L}(t).                          \tag{C4}
$$
By differentiating this expression, each derivative replaces its coefficients by forward differences and brings down the current degree. Thus $|\partial_n^j K_{n,L}|\le 2(2L)^j$ for $j=0,1,2$, including the endpoints of $[0,1]$.

We explain why the effective degree in this estimate can be kept of order $1+t$ on the infinite chain. For $L\ge A(1+t)$ one has
$$
            \sup_{0<n\le1}|K_{n,L}(t)-K_n(t)|\le C e^{-cL}.
                                                                    \tag{C5}
$$
Use the boundary expansion (4) of [the width proof](lower.md), truncating the evolved observable on separations $|x|\le L/4$ to radius $\lfloor L/10\rfloor$ and for greater separations to slightly less than half the distance. In the second case disjointness kills the product with the initial current. The division by $n$ is harmless even in operator-norm error estimates. Indeed the initial current on one bond commutes with the state and vanishes on the empty bond, so $|\omega(O j_0^s)|\le C n\|O\|_\infty$ for every bounded $O$. Sum the errors on the ring and the line to obtain (C5).

Starting at $L=\lceil A(1+t)\rceil$, telescope over doublings. Each successive difference is a polynomial of degree at most $2L$ at the corresponding step, with sup norm $O(e^{-cL})$ on $[0,1]$. Its first two derivatives are exponentially small with a polynomial prefactor. For example expand on $[-1,1]$ after a linear change of variable in Chebyshev polynomials. Their coefficients are bounded by twice the sup norm by cosine orthogonality, and $\|T_j'\|_\infty\le j^2$ follows from $|\sin(jx)|\le j|\sin x|$. Apply the same derivative estimate a second time. This proves convergence in $C^2[0,1]$, with
$$
       |\partial_n^2 K_n(t)|\le C(1+t)^2,\qquad
       2-K_n(t)=n\,B(t)+O(n^2(1+t)^2).                            \tag{C6}
$$
The derivative of the error is $O(n(1+t)^2)$. These estimates avoid a restriction such as $|\log n|\ll t$.

At the zero-density endpoint (C4) gives
$$
 B(t)=\lim_{L\to\infty}(L-1)(2-b_{2,L}(t))
     =\lim_{L\to\infty}\frac1{2L}
             \operatorname{Tr}_{m=2}(J(t)-J)^2.                  \tag{C7}
$$
Here the trace is **unnormalized**. Indeed the two-electron sector has dimension $2L(L-1)$. Stationarity gives $2-b_{2,L}=\langle(J(t)-J)^2\rangle_{2,L}$. This explains the factor $1/2$ in (C7).

## 2. The two-electron force

On the line order the electrons by $x_1<x_2$, set $r=x_2-x_1\ge1$ and Fourier transform in the center coordinate $(x_1+x_2)/2$, with momentum $k\in[-\pi,\pi]$. For each fixed $r$ the center runs on one translate of the integer lattice. Use the unilateral shift $S|r\rangle=|r+1\rangle$ and $P=|1\rangle\langle1|$. Up to a common additive constant the relative Hamiltonians for the triplet and singlet are
$$
    h_0=a(S+S^\dagger),\quad h_b=h_0+bP,
          \qquad a=2\cos(k/2),\qquad b=2.                         \tag{C8}
$$
Indeed a hop changes the center by half a lattice spacing, giving $a$. For separate electrons four empty-bond diagonal contributions are lost. At contact three are lost and the occupied bond contributes minus the ordinary spin exchange. Thus the additional contact potential is one minus that exchange.

For equal spins the position $X=\sum_x x s_x$ is plus or minus the center coordinate. The current is then, up to sign, the derivative of $h_0$ in $k$ and commutes with $h_0$. In the zero-spin sector take symmetric and antisymmetric combinations of the two ordered spin states. Now $X$ has off-diagonal entries $-r/2$ and zero diagonal. The triplet-row singlet-column entries of $J=i[H,X]$ and $F=i[H,J]$ are
$$
 \begin{aligned}
 J_{0b}&=\frac i2\left[a(S-S^\dagger)+bP\right],\\
 F_{0b}&=i(h_0 J_{0b}-J_{0b}h_b)=P(b h_b/2-a^2).
 \end{aligned}                                                     \tag{C9}
$$
Use $SS^\dagger=1-P$ and $S^\dagger S=1$. The opposite entries are adjoints. In particular the force has finite support in relative distance, independent of time.

For clarity, the passage from (C7) to these line fibers uses the force, without introducing a position operator across a periodic seam. On the ring write $J(t)-J=\int_0^t F(v)\,dv$. In the two-electron sector each term of $F$ is a commutator on at most three consecutive sites. On separated configurations the terms cancel because each single-electron uniform current commutes with single-electron hopping. Thus both the input and output of $F$ are supported at cyclic separation at most two, with $O(L)$ rows, and matrix entries agree locally with the line. One can also obtain this by applying (C9) around each possible close pair, cutting the ring far from that pair. The two-particle Hamiltonian after subtracting the vacuum constant and the two currents in (C9) have bounded row and column sums uniformly in $L$. For fixed times approximate each propagator in the trace of $F(v)F(w)$ by its Taylor polynomial. The trace error divided by $L$ goes to zero uniformly in $L$ by the support and norm bounds. At fixed degree the contributing paths lie in a bounded interval about an initial close pair. For large $L$ their trace per site equals the translation trace on the line, since there is one translate per site of each initial short ordered separation. Fourier transformation then gives the center momentum integral of the relative trace. Passing to the limit of Taylor polynomials and integrating in time proves the stated reduction.

## 3. The large-time coefficient

Denote the boundary spectral measures of $h_0,h_b$ at site one by $\mu_0,\mu_b$, with their dependence on $k$ understood. By (C7)–(C9) and the two adjoint blocks,
$$
 B(t)=\int_{-\pi}^\pi\frac{dk}{2\pi}
   \iint \left|\int_0^t e^{iv(E-E')}\,dv\right|^2
       (bE'/2-a^2)^2\,d\mu_0(E)\,d\mu_b(E').                       \tag{C10}
$$
This follows first for sums of factorized spectral functions by the rank-one formula (C9), then by uniform approximation. For $a>0$ the boundary density on the free chain, extended by zero, is
$$
       \rho_0(E)=\frac{\sqrt{(4a^2-E^2)_+}}{2\pi a^2}.
$$
It follows from the sine transform, or the boundary resolvent $m(z)=\langle1|(z-h_0)^{-1}|1\rangle$ satisfying $m=1/(z-a^2m)$ and $m(z)\sim z^{-1}$. At contact the resolvent is $m/(1-bm)$, so the continuous density is
$$
      \rho_b(E)=\frac{a^2\rho_0(E)}{a^2+b^2-bE},\quad |E|<2a.
$$
For $b>a$ there is also an atom of mass $1-a^2/b^2$ at $b+a^2/b$ by the simple pole. At $b=a$ the threshold singularity is integrable with no atom. These expressions exhaust the spectral measure by the explicit square-root resolvent.

The time kernel in (C10) divided by $t$ is an approximate identity of mass $2\pi$ by Plancherel and its $4/(t(E-E')^2)$ tail bound. The continuous bounded function $\rho_0$ thus yields a pointwise limit $2\pi\rho_0(E')$ for each $a>0$. The bound state does not contribute to this limit. For $a$ bounded away from zero domination follows from $\|\rho_0\|_\infty=1/(\pi a)$. At small $a$ the continuous part of $\mu_b$ has mass $a^2/b^2$ and the atom is separated by a fixed gap, so domination still holds for $t\ge1$. The case $a=0$ has zero momentum measure. We conclude
$$
 \begin{aligned}
 \lim_{t\to\infty} B(t)/t
   &=\int_{-\pi}^\pi\frac{dk}{2\pi}\,2\pi
      \int \rho_0(E)\rho_b(E)(bE/2-a^2)^2\,dE\\
   &=\int_{-\pi}^\pi\frac{dk}{2\pi}\,\frac{4a^3}{\pi}
       \int_{-1}^1 (1-x^2)
        \frac{(x-c)^2}{1+c^2-2cx}\,dx,\qquad c=\cos(k/2).
 \end{aligned}                                                     \tag{C11}
$$
This exhibits the nonzero loss as an on-shell two-electron contribution, with the singlet contact interaction retained. In particular it is strictly positive.

## 4. Evaluation and consequences

After $c=\sin\theta$ and integration in $x$, (C11) is $64/\pi^2$ times the integral over $0\le\theta\le\pi/2$ of
$$
 \frac{3c^6+21c^4-11c^2+3}{24c}
       -\frac{(1-c^2)^4}{16c^2}\,\mathcal L(\theta),
 \qquad
 \mathcal L=\log\frac{1+\sin\theta}{1-\sin\theta}.
$$
The apparent singularity at zero cancels. To verify the elementary integral, divide $c^3(1-x^2)(x-c)^2$ by $1+c^2-2cx$. The remainder is $-(1-c^2)^4/(16c)$. Now
$$
 (\cos^7\theta/\sin\theta)'=-7\cos^6\theta-\cos^8\theta/\sin^2\theta,
      \qquad \mathcal L'=2/\cos\theta.
$$
Integration by parts of the logarithmic term gives the endpoint $-1/8$, the new polynomial integrand $c^5/4+c^3/2-c/12$ after combination, and the remaining integral $(7/16)\int\cos^6\theta\,\mathcal L\,d\theta$. The endpoint plus the polynomial integrate to $31/120$. The four integrals of $\cos(2j\theta)\mathcal L$ for $j=0,1,2,3$ are respectively
$$
            4G_{\rm Cat},\quad -2,\quad 2/3,\quad -26/45.
$$
For the first use $\mathcal L=2\log\tan(\pi/4+\theta/2)$ and integrate $-\log u/(1+u^2)$ on $[0,1]$ by its geometric expansion. For the rest integrate by parts to obtain $-j^{-1}\int\sin(2j\theta)/\cos\theta\,d\theta$. Expanding $32\cos^6\theta$ with coefficients $10,15,6,1$ gives (C1).

Finally (C6) and (C11) give the first relation of (C2) and the derivative assertion for the current. For the second moment integrate the loss against $2(t-v)/t^2$ over $0\le v\le t$, using the integrated-current identity. The linear coefficient is divided by three while the uniform quadratic remainder and derivative estimate keep their orders. For large $t$ the derivatives of both losses are therefore bounded below by a positive multiple of $t$ when $nt$ is sufficiently small. In the same region the losses are respectively
$$
       (\mathsf a+o_t(1))nt+O((nt)^2),\qquad
       (\mathsf a/3+o_t(1))nt+O((nt)^2).
$$
For fixed sufficiently small $\delta$ this bounds the first crossings between times of order $\delta/n$. Indeed at bounded times the losses vanish uniformly as $n\downarrow0$ by (C6), and at large times the bounds place the losses below $\delta$ for all sufficiently small $nt/\delta$ and above it at a fixed sufficiently large value of that ratio. Evaluating the same estimates at the first crossings proves (C3), without monotonicity in time.
