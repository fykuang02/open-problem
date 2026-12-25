# Every filling at infinite temperature

The longitudinal formula [equation (H1)](all_q.md) in fact holds throughout the family of infinite-temperature product states with any fixed filling, after replacing the amplitude $1/4$ by the static susceptibility. The proof here gives a second way to determine the leading coefficient in (H7), independent of the propagation argument or a preliminary Euler limit.

Let the one-site density matrix be diagonal in the third spin with probabilities $p,1-p$ for up and down. Put $s=p-1/2$, $\chi=p(1-p)$, $Z_j=S_j^3-sI$ and use the product state $\omega_p$. This is a grand-canonical state with a dimensionless magnetic bias held fixed as inverse temperature goes to zero. Take
$$
 \mathcal Z_m=\sum_{j=1}^N z_j^m Z_j,\qquad z_j=e^{-2\pi\mathrm i j/N},
 \qquad C_{N,p}(q_N,t)=
      \frac1N\omega_p(\mathcal Z_{-m}\,\alpha_t(\mathcal Z_m)).
$$
For $0<p<1$ and $1\le m<N$ the normalized longitudinal moments
$$
   M_{n,p}(N,m)=\frac{1}{N\chi}\,
       \omega_p\big(\mathcal Z_{-m}(-\operatorname{ad}_G)^n
                                         \mathcal Z_m\big)
$$
are in exactly the frequency convention of (M1). Since the state commutes with $G$ the spectral measure is positive of unit mass after normalization by $\chi$. We show that for $q_N=2\pi m/N\to q\in[0,2\pi]$,
$$
 \boxed{\displaystyle
 \lim_{N\to\infty}C_{N,p}(q_N,t)
      =\chi\,\operatorname{sinc}\left(\frac{Jq(2\pi-q)}4 t\right).} \tag{Z1}
$$
The two pure polarizations give zero connected correlations identically. The law of the normalized frequency converges weakly as in (H1).

## 1. Polynomiality with a bias

Both degree bounds of (H6) remain valid. In [the moment argument](moments.md) apply rotations of the **operator** identity (M2) to get the uncentered third spin formula. The scalar subtracted in $\mathcal Z_m$ contributes a scalar power sum under the parameter derivative. When expanding (M4) one can use the uncentered spin at the starting site even with a centered final probe. Indeed applying the differential derivation to the difference produces a scalar times the identity, whose pairing with the centered probe vanishes. The same holds on each subset of the labels. The final probe of negative index may stay centered, since the added scalar power sum at index $-m$ has the same homogeneity and growth estimates. In the pole-removal argument the product density matrix commutes with every permutation and hence with the conjugating matrix at each collision. The trace with this insertion is unchanged by the conjugation. Permutation symmetry, (M5), the exact-support subtraction and (H3)–(H6) now hold with the new normalization. In particular the last probe is centered in the chosen state, so cannot add a fresh label to any nonzero trace. These arguments use no invariance under global spin rotations of the biased state.

## 2. A tree calculation at fixed mode index

Consider the coefficient of $N^n$ in the moment polynomial for any positive integer $m$. From (H2), with $2$ replaced by $1/\chi$, only $r=n+1$ and the discrete partition into singletons can contribute. We therefore take a constant term in $n+1$ distinct variables, without identifying any of them. Use the raw expansion of $(-2\mathcal D)^n$ as in (H3). At every step a new label must appear. Thus the graph on the labels starts at the initial site $i$ and acquires one new vertex by one edge at each step. It is a tree. A derivative applied to an existing rational factor may change its value but introduces a new edge through the coefficient $p_\ell$ of the differentiated label $\ell$, as in (H4). No edge is repeated.

Choose any ordering of radii for the constant term, and let $j$ be the final probe position. On a tree, the only possible flow in (H5) has zero magnitude off the unique simple path from $i$ to $j$. For $i=j$ it is zero everywhere. Each exchange commutator introduces a $g$ factor. It has zero constant term in either orientation, still true after any number of logarithmic derivatives. Hence **every exchange edge must lie on the simple path**. In particular at most one exchange edge can touch the original site $i$.

If any exchange commutator occurs, the first such commutator must touch the original spin since earlier operations were only parameter derivatives. It changes its third component to a transverse one by the elementary bond commutator. No subsequent exchange can touch that site, and a diagonal probe and diagonal density have zero trace with this single transverse factor. This eliminates the entire contribution from terms with commutators. This argument concerns the coefficient of $N^n$ only.

In the remaining terms, the spin stays at $i$ and therefore $j=i$ by centering. A derivative of an existing $W$ has zero constant term, so at every step the derivative must hit $z_i^m$. Only the star with $n$ new leaves attached to $i$ survives, giving scalar $(-2m p_i)^n$ restricted to distinct leaves. The pairing of the two spins is $\chi$. In a fixed order of radii the constant terms of $W_{ik}$ are $+1$ when the radius of $i$ is larger than that of $k$ and $-1$ when it is smaller. For a fixed center $i$ the $n!$ assignments of all distinct leaves to derivative steps have the same product, and the $n+1$ center choices give signs $(-1)^l$, $0\le l\le n$. Including the factor $1/2$ in $p_i$ at each step and the factorial from (H2) gives
$$
      [N^n]M_{n,p}(N,m)
       =\frac{(-m)^n n!}{(n+1)!}\sum_{l=0}^{n}(-1)^l
       =\begin{cases}
               m^n/(n+1),& n\ \text{even},\\
               0,& n\ \text{odd}.
         \end{cases}                                             \tag{Z2}
$$
Here $[N^n]$ denotes polynomial coefficient extraction at fixed $m$. This calculation also covers $n=0$.

Reflection still gives invariance under $m\mapsto N-m$. Thus (H7) and (Z2) prescribe the full part of degree $2n$. The moment argument of Section 4 of the all-wave-number proof yields (Z1), including the conserved mode $m=0$. More generally for any integers $1\le m<N$ with $m/N\to0$,
$$
 \frac{M_{n,p}(N,m)}{(Nm)^n}
 \longrightarrow
       \begin{cases}1/(n+1),&n\ \text{even},\\0,&n\ \text{odd}.\end{cases}
$$
Indeed the other monomials $N^a m^b$ have $a<n$ and $a+b\le2n$. After division they are bounded by $(m/N)^{n-a}$ for $m\ge1$. This proves the finite-ring longitudinal Euler limit at every filling. None of these results identifies a transverse structure factor at nonzero polarization.
