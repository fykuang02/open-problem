# A static limitation of the energy and position bounds

Let $H=\sum_e h_e$ on an open spin chain, with
$h_e=(I-\mathrm{Swap}_e)/2=1/4-\mathbf S_i\cdot\mathbf S_{i+1}$
on the bond $e=(i,i+1)$. Energies are in units of $J$. The cut lies between
sites 0 and 1. Number sites on each half by their distance $x=1,2,\ldots$
from the cut, with the two central spins at distance one. Let $n_{+,x}$
count up spins on the right and $n_{-,x}$ count down spins on the left.

For every $T\ge1$ we construct a pure state with total $S^z=0$ satisfying
$$
 \langle H\rangle=\tfrac12,\qquad
 B_\pm=\sum_{x\ge1}(x-1)^2\langle n_{\pm,x}\rangle=O(T^2),\qquad
 S_{\mathrm{half}}=\lfloor\sqrt T\rfloor\log 2+O(1).
 \tag{S1}
$$
The same position bounds hold with $x^2$ as weight. Every positive integer
energy moment is bounded uniformly in $T$ and the chain length. Thus a
general entropy bound based solely on these constraints cannot have order
$o(\sqrt T)$. The parameter $T$ labels different states. This construction
gives no lower bound on the entropy produced by evolving the sharp wall.

## 1. Packets and the central bond

Take $N=\lfloor\sqrt T\rfloor$ and $L=\lceil 8T^{1/4}\rceil$.
Start with a background of up spins on the left and down spins on the
right. On each half place $N$ intervals of $L$ sites, starting at distances
$4+(j-1)(L+2)$ for $1\le j\le N$. Use equally long halves, leaving at
least one background site beyond the final interval. The length can be
increased arbitrarily by extending the background.

In each interval write $|0\rangle$ for the background and $|u\rangle$
for the superposition with a single reversed spin at relative site $i$
with amplitudes
$$
 u_i=\sqrt{\frac{2}{L+1}}\sin\frac{\pi i}{L+1},
 \qquad i=1,\ldots,L,\qquad u_0=u_{L+1}=0.
$$
Use the following state on each pair of mirror intervals
$$
 \frac{|0\rangle_-|0\rangle_+ + |u\rangle_-|u\rangle_+}{\sqrt2}.
$$
On the two central sites, in left-to-right order, use
$$
 |\chi_\theta\rangle=\cos\theta\,|\uparrow\downarrow\rangle+
 \sin\theta\,|\downarrow\uparrow\rangle,\qquad 0\le\theta\le\pi/8.
$$
Take the tensor product over the pairs, the central state and all remaining
background sites. Each factor has the same total magnetization as the
background on its sites. The construction also respects reflection through
the cut combined with spin reversal.

Including the two outer bonds of an occupied interval, its energy is
$$
 \epsilon_L=\tfrac12\sum_{i=0}^{L}|u_{i+1}-u_i|^2
 =1-\cos\frac{\pi}{L+1}.
$$
Indeed on the one-reversal subspace each bond projects onto the normalized
difference of two adjacent positions. Each interval is occupied with
probability $1/2$, so the pairs contribute $N\epsilon_L\le\pi^2/128$.
The central bond contributes $(1-\sin 2\theta)/2$ and its two neighbors
together contribute $\sin^2\theta$. Their sum is
$1-(\sin 2\theta+\cos 2\theta)/2$, decreasing from $1/2$ to
$1-1/\sqrt2$. Since $\pi^2/128<1/\sqrt2-1/2$, choosing
$$
 \sin 2\theta+\cos 2\theta=1+2N\epsilon_L
$$
gives precisely the wall energy in (S1).

The mean reversed-spin count per half is $N/2+\sin^2\theta$. Its support
lies within distance $O(NL)$ of the cut, giving the bound $O(N^3L^2)$ on
either weighted sum. The reduced density matrix is a tensor product of
$N$ maximally mixed two-level states, the central distribution
$(\cos^2\theta,\sin^2\theta)$ and pure background states. This proves
(S1), also for every Rényi entropy of order from zero to infinity, since
the central contribution lies between 0 and $\log 2$. In particular the
largest Schmidt probability is at most $2^{-N}$. Any selection of Schmidt
terms retaining probability at least $1-\varepsilon$ requires at least
$(1-\varepsilon)2^N$ terms.

## 2. Uniform energy moments

In fact for every $0<s<\log 2$ there is an absolute bound
$$
 \langle e^{sH}\rangle\le
 \exp\!\left[(3+2N(L+1)c_L)\frac{e^s-1}{(2-e^s)^2}\right],
 \qquad c_L=\frac{\pi^2}{(L+1)^3}.
 \tag{S2}
$$
The prefactor $3+2N(L+1)c_L$ is uniformly bounded. Positivity of $H$
then gives $\langle H^p\rangle\le p!s^{-p}\langle e^{sH}\rangle$.

Call the cut bond and its two neighbors central. Call the $L+1$ bonds
meeting each packet interval packet bonds. All other bonds annihilate the
initial vector $|\Psi\rangle$ constructed above. The following estimate
holds for any set $D$ of packet bonds with pairwise disjoint site supports
$$
 \left\|\prod_{e\in D} h_e|\Psi\rangle\right\|^2\le c_L^{|D|}.
 \tag{S3}
$$
Two such bonds in one interval, including its two adjacent background
sites, give zero since they require two reversals there. For one bond
the squared norm on the occupied packet is
$|u_{i+1}-u_i|^2/2\le c_L$ and on the vacuum it is zero. If both halves
of an entangled pair are tested, only the occupied branch survives and
the two bounds multiply. The intervals enlarged by one site on each side
are disjoint, and different pairs are independent. This proves (S3).

Expand $H^p$ into ordered words of bond projections. Split a word into the
connected components of its used bonds, so each component occupies a
consecutive interval of bonds and distinct components act on disjoint
sites. For a component avoiding the central bonds, its first and last
letters must be packet bonds or the expectation vanishes. Indeed they
can be commuted past the other components to act directly on the bra
and ket. For a one-letter component use $h_e^2=h_e$ to put one copy at
each end. All remaining operators are contractions. Applying (S3) at
both ends and Cauchy–Schwarz bounds the absolute expectation by the
product of a factor $c_L$ per component avoiding the center and one per
component meeting it.

For a given interval of $d$ bonds the exponential generating function
of ordered words using each of its bonds at least once is $(e^s-1)^d$.
This follows by summing over positive multiplicities with multinomial
weights. There are at most $3d$ intervals meeting a central bond and at most
$2N(L+1)d$ meeting a packet bond. Hence the generating function of single
connected words weighted by the preceding bounds is at most
$$
 (3+2N(L+1)c_L)\sum_{d\ge1}d(e^s-1)^d .
$$
For a collection of distinct disjoint component intervals the ways to
interleave the words give exactly the multinomial factor canceled by the
factorial in the exponential series. Summing over unordered collections
is bounded by exponentiating the single-component sum, since dropping
the disjointness constraint adds only nonnegative terms. This proves (S2).
The construction so far matches the first moment and bounds the others.

## 3. Exact matching through any fixed order

Fix an integer $k\ge1$ **before** varying $T$. There is a family satisfying
(S1) which matches the first $k$ energy moments of the sharp wall exactly,
$$
 \langle\Psi_T|H^r|\Psi_T\rangle
 =\langle\mathrm{DW}|H^r|\mathrm{DW}\rangle,\qquad 1\le r\le k .
 \tag{S4}
$$
Constants in this section may depend on $k$. We change the central state,
packet length and spacing. The number $N$ of entangled pairs stays the same.

**Geometry and separation of moments.** Take a central segment of
$R=3k+3$ sites on either side of the cut, with internal Hamiltonian $H_c$
and sharp wall vector $\phi$. On each side, outwards from this segment,
place $N$ packet cells, each comprising $g=k+2$ background sites, a packet
of length $L=\lceil K_k T^{1/4}\rceil$, and another $g$ background sites.
Take $K_k\ge8$ sufficiently large as specified below. Thus each half has
length $R+N(L+2g)$, with any further equal background extensions included
as extra outer sites of the last cell on each side.
Prepare the mirror packets as in Section 1 and use a normalized vector in
$\operatorname{span}\{H_c^j\phi:0\le j\le k\}$ on the central segment.

Delete the bonds between successive cells and the bonds at the two
central segment ends. Write $H_0$ for the
resulting Hamiltonian. Each term of $H_c$ annihilates a pair of equal
background spins. Starting at the wall, $j$ bond operations can disturb
only the first $j+1$ sites on either half. Thus the central state leaves
at least $R-k-1$ polarized sites at either end. Each deleted bond has
at least $k+2$ sites of matching polarization on **each** side of it.
Acting by $H_0$ can shrink each such polarized strip by at most one site
per step. Consequently $(H-H_0)H_0^j\Psi_T=0$ for $0\le j<k$, which gives
$H^r\Psi_T=H_0^r\Psi_T$ through order $k$. The same locality argument at
the sharp wall gives
$$
 m_j:=\langle\phi,H_c^j\phi\rangle
 =\langle\mathrm{DW}|H^j|\mathrm{DW}\rangle,\qquad 0\le j\le 2k .
$$

**Energy of the packet pairs.** Under $H_0$ the internal energies of the
mirror pairs are independent random variables in the product state, and
independent of the central energy. Each pair has mean $\epsilon_L$ as in
Section 1 and spectrum on the occupied sectors in $[0,4]$. In fact each
cell stays in the vacuum or one-reversal sector, where its Hamiltonian is
zero or half the path Laplacian with norm at most two. Write $P_r$ for
the $r$th moment of the sum $Y$ of all the pair energies, with $P_0=1$.
Convexity of the exponential on $[0,4]$ gives
$$
 \mathbb E e^Y\le
 \left(1+\frac{e^4-1}{4}\epsilon_L\right)^N
 \le\exp\!\left(\frac{(e^4-1)\pi^2}{8K_k^2}\right).
$$
Hence $P_r\le r!(\mathbb E e^Y-1)=O_k(K_k^{-2})$ for $1\le r\le k$,
uniformly in $T$. To make the moments of the sum equal to $m_r$, the
central moments must be
$$
 C_0=1,\qquad C_r=m_r-\sum_{i=0}^{r-1}\binom ri C_iP_{r-i}
 \quad(1\le r\le k).
$$
Induction gives $C_r=m_r+O_k(K_k^{-2})$ for these finitely many orders.

**Tuning the center.** For a real vector $a$ near zero, normalize
$$
 \phi+\sum_{j=1}^k a_j(H_c^j-m_j I)\phi
$$
to obtain $\phi(a)$. The map taking $a$ to the first $k$ energy moments
of $\phi(a)$ has Jacobian $2(m_{i+j}-m_i m_j)_{i,j=1}^k$ at zero. This
matrix is positive definite. Indeed $H_c^j\phi$ contains a nonzero
amplitude for moving the rightmost up spin $j$ steps right. That
configuration has $j$ inversions, hence no lower power reaches it, and
every shortest path contributes with the same sign. The vectors
$(H_c^j-m_j I)\phi$ are therefore linearly independent and the Jacobian
is twice their Gram matrix.

The inverse function theorem supplies an open neighborhood of
$(m_1,\ldots,m_k)$ of attainable moment vectors. This neighborhood depends
only on the fixed central segment and $k$. Choose $K_k$ large enough that
$(C_1,\ldots,C_k)$ lies in it for every $T\ge1$. The corresponding central
state proves (S4) by the binomial formula and the separation of moments.

The central vector retains total $S^z=0$ and the combined reflection and
spin-reversal symmetry. It adds at most $R\log 2$ to any half-chain Rényi
entropy. The largest distance supporting a reversal is $O_k(T^{3/4})$,
with at most $N+R$ reversals on either half, proving the position bound.
For the **full** Hamiltonian, (S2) still holds with $3$ replaced by $2R+1$.
Simply classify every bond touching the central segment as central.
The disjoint packet estimate (S3) is unchanged and all remaining bonds
annihilate the prepared vector. Thus exponential moments for fixed
$0<s<\log 2$ stay uniformly bounded even beyond the matched orders.
The argument gives no uniformity as $k$ increases and does not provide
a state matching the entire energy distribution.
