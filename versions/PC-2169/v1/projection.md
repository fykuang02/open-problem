# From a thermal spectral gap to a two-spin-flip selection rule

We use the [trace fibers](drude.md) and the measures $\sigma_q,\mu_\kappa$ of [(F6)](profiles.md). Throughout, $\kappa>0$ is fixed. Write
$$
 \epsilon(p)=\sum_{l\ge1}h_l(1-\cos(pl)).
$$
On $\ell^2(\mathbb N)$ with indices $r\ge1$, extend $f$ evenly to negative indices and set $f_0=0$. Define
$$
 (A_P f)_r=\sum_{l\in\mathbb Z\setminus\{0\}}
      h_{|l|}\big(f_r-\cos(Pl/2)f_{r+l}\big)-h_r f_r,
      \qquad A=A_0.                                                \tag{G1}
$$
These are bounded self-adjoint operators, as is seen by compressing the even convolution to the complement of site zero and subtracting the diagonal. They are also bounded on $\ell^\infty$, with uniformly summable rows.

**Selection rule.** Let $\chi\in C_c^\infty(\mathbb R)$ be a frequency filter (only in this appendix $\chi$ denotes a function). Then
$$
\begin{aligned}
 \int |\chi|^2\,d\sigma_q=0
     &\ \Longrightarrow\ \chi(A-\epsilon(q))\,b^{(q)}=0,
      &b^{(q)}_r&=h_r(1-\cos(qr)),\\
 \int |\chi|^2\,d\mu_\kappa=0
     &\ \Longrightarrow\ \chi(A)\,b^{(*)}=0,
      &b^{(*)}_r&=r^2h_r .
\end{aligned}                                                      \tag{G2}
$$
All assertions concern the thermodynamic limit. We justify why a zero in the trace Hilbert space can be tested in a different representation with an all-down background. In particular we avoid any assumption of a positive thermal weight for a finite number of flipped spins.

## 1. Locality in operator norm

Call an observable rapid if it is a sum $\sum_{n\ge0}B_n$ with $B_n$ supported on $[-n,n]$ and $\sum_n(1+n)^m\|B_n\|_\infty<\infty$ for every integer $m\ge0$. For a charge $+1$ observable we can take the terms to have this charge by averaging over rotations about the third axis. Here charge $+1$ means that it raises the third spin by one.

For later use we give a direct operator-norm bound. For a local observable $B$ on an interval $I$ the evolution truncated to $I^{+d}$ differs from the full evolution in norm by at most
$$
             2\|B\|_\infty\min(1,e^{c_\eta|t|-\eta d}),
             \qquad 0<\eta<2\kappa .                              \tag{G3}
$$
Indeed work first in any larger finite interval. Expand by Duhamel with the evolution internal to $I$ applied first. The next commutator is a bond crossing the boundary of $I$. Enlarge $I$ to the interval hull with that bond, and repeat on the remaining evolution. Between successive commutators the internal evolutions preserve operator norm. The sum of commutator norm bounds weighted by $e^{\eta l}$ for bond length $l$ is at most $c_\eta=C\sum_{l\ge1}l h_l e^{\eta l}$ at each step, independently of the current interval. The remainder after $n$ iterations is bounded by $\|B\|_\infty(c_\eta|t|)^n/n!$. All histories whose hulls stay in $I^{+d}$ agree in the two expansions. Every other history has sum of bond lengths at least $d$. This proves the bound and gives the norm limit on increasing intervals, agreeing with the trace dynamics.

Consequently the evolution of a rapid observable admits decompositions with each of the above weighted sums bounded polynomially in $1+|t|$. For each $B_n$ start with the truncated evolution at radius $n+\lceil c_\eta |t|/\eta\rceil$ and telescope over larger radii using (G3). The same bounds hold uniformly for bounded times. The commutator $\mathcal L=[H,\cdot]$ acts on rapid observables by an absolutely convergent sum, since on radius $n$ the sum of bond norms meeting the interval, weighted by $(1+l)^m$, is at most $C_m(1+n)$. Each resulting term has radius at most $n+l$. These estimates also justify the integral evolution equation in the weighted sums, by local approximation or by integrating the evolved commutator of each $B_n$.

Use $\chi(\lambda)=\int g(t)e^{it\lambda}\,dt$ with $g$ Schwartz. For rapid $B$, the filtered observable $\chi(\mathcal L)B=\int g(t)\alpha_t(B)\,dt$ is rapid. The same holds for any smooth compactly supported filter in its place.

## 2. A zero fiber in operator norm

For centered rapid $B$ set
$$
 \Pi_z=\mathbb E_{[z,\infty)}-\mathbb E_{[z+1,\infty)},\qquad
 \mathcal B_q(B)=\sum_z e^{-iqz}\mathsf T_{-z}\Pi_z B ,
$$
where $\mathbb E$ denotes partial normalized trace keeping the indicated sites. On a radius-$n$ term only $2n+1$ anchors can contribute, each with operator norm at most $2\|B_n\|_\infty$ and recentered radius at most $2n$. Thus this series defines a rapid observable. In trace space it is exactly $\widehat B(q)$, the vector of Pauli coefficients with left endpoint recentered at zero. In particular
$$
         \mathcal B_q(\chi(\mathcal L)B)
            = \chi(L(q))\widehat B(q)                              \tag{G4}
$$
as a trace vector. Indeed the direct integral identity holds almost everywhere, and both sides are continuous everywhere by the absolute sums above and (D3). A zero vector on the right makes the left side zero in operator norm. To see this, every finite-interval trace expectation of the left side has zero trace norm and so vanishes as a finite matrix. These expectations converge to the observable in operator norm.

Use the all-down representation with basis labelled by finite sets of up spins. For charge $+1$ rapid $B$, incident momentum $p$ and transferred momentum $q$ put $P=p+q$ and define
$$
   \mathcal F_{q,p}(B)_r
      =e^{-iPr/2}\sum_{x,y\in\mathbb Z} e^{iqx+ipy}
             \langle 0,r|\,\mathsf T_x B\,|y\rangle,
                  \qquad r\ge1.                                   \tag{G5}
$$
For a radius-$n$ term at least one of $0,r$ must belong to $[x-n,x+n]$, and $y$ must be in this interval or coincide with an outside output site. The absolute sum is bounded by $C(1+n)^2\|B_n\|_\infty$ uniformly in $r$. These are well-defined matrix elements of the norm limit, with absolute convergence also after decomposing into anchors. Since $\mathcal F_{q,p}(\mathsf T_z B)=e^{-iqz}\mathcal F_{q,p}(B)$, summing $\Pi_z B$ gives
$$
            \mathcal F_{q,p}(B)=
            \mathcal F_{q,p}(\mathcal B_q(B)).
$$
In particular the left side vanishes whenever $\widehat B(q)=0$. This step uses rapid localization before changing representations.

## 3. Evolution of the matrix elements

Subtract the all-down energy bond by bond. Each term becomes $h_l(\mathrm{Swap}-1)/2$. On the one- and two-flip sectors the resulting Hamiltonians are bounded, with uniformly absolutely summable matrix rows and columns. On the incident wave $e^{ipy}$ the energy is $-\epsilon(p)$. For output at $a<b$, the translated matrix element in (G5) before removing the phase is $e^{iP(a+b)/2}f_{b-a}$ with $f=\mathcal F_{q,p}(B)$. The Hamiltonian acts on $f$ as $-A_P$. Indeed moving either particle by $l$ changes the center by $l/2$, and the two contributions to relative displacement $l$ give the cosine in (G1). A hop onto the other occupied site is forbidden, so the diagonal for those two hops must also be removed, accounting for $-h_r f_r$ in $A_P$.

It follows that
$$
 \mathcal F_{q,p}(\mathcal L B)=(\epsilon(p)-A_P)\mathcal F_{q,p}(B).
$$
The commutator can first be evaluated on local terms, using the bounded sector Hamiltonians obtained by strong convergence on finite configurations. Summing and changing order is justified by the absolute estimate after (G5) for the output at any pair and by the sector row and column bounds. Applying the integral evolution equation gives the unique bounded-space evolution on $\ell^\infty(\mathbb N)$ with generator $i(\epsilon(p)-A_P)$. If $\mathcal F_{q,p}(B)\in\ell^2$, this evolution agrees with the $\ell^2$ evolution by the exponential series. In this case
$$
 \mathcal F_{q,p}(\chi(\mathcal L)B)
        =\chi(\epsilon(p)-A_P)\mathcal F_{q,p}(B) .                \tag{G6}
$$
The polynomial bounds of Section 1 justify time integration of the matrix elements.

## 4. Spin and current

Spin rotation invariance makes the spectral measures of $S_0^+=S_0^1+iS_0^2$ and $j^+=j^1+ij^2$ twice those of the respective third components. The third-component measures are symmetric in frequency. Indeed the adjoint operation reverses $\mathcal L$ and exchanges $q,-q$, and reflection exchanges these momenta for a one-site spin. For the self-adjoint current at momentum zero the adjoint alone suffices. Thus in each zero-weight hypothesis we may use the reflected filter $\widetilde\chi(\lambda)=\chi(-\lambda)$.

For the spin take $p=-q$ and $B=(\mathcal L+\epsilon(q))S_0^+$. Its filtered fiber vanishes by (G4) applied to $S_0^+$ with filter $(\lambda+\epsilon(q))\widetilde\chi(\lambda)$. Before applying the defect operator, $\mathcal F_{q,-q}(S_0^+)_r=2\cos(qr)$. In (G1) the full convolution on $\cos(qr)$ gives $2\epsilon(q)\cos(qr)$, and omitting the hop to zero adds $h_r(1-\cos(qr))$. Hence
$$
     \mathcal F_{q,-q}(B)_r=2(2\epsilon(q)-A)\cos(qr)
                           =-2 b^{(q)}_r .
$$
This decaying sequence allows the use of (G6) and proves the first line of (G2).

For the current take $q=0$, $p=P$ and $B=j^+=\sum_{l\ge1}l h_l C_{0,l}^+$. Writing $n_i=S_i^3+1/2$ gives
$$
 C_{i,j}^+=i(S_i^3 S_j^+-S_i^+S_j^3).
$$
The constant parts of $S^3=n-1/2$ cancel in the translation sum at each fixed length. The pair $0,r$ therefore contributes
$$
 \mathcal F_{0,P}(j^+)_r
       =i r h_r e^{-iPr/2}(1-e^{iPr})=2r h_r\sin(Pr/2).
$$
The filtered fiber at zero momentum vanishes, so (G6) gives zero after applying $\chi(A_P-\epsilon(P))$ to this sequence for every $P$. Divide by $P$ and pass to zero. The vectors converge in $\ell^2$ by exponential decay, and $A_P\to A$ in operator norm by the absolutely summable convolution coefficients. This proves the second line of (G2).
