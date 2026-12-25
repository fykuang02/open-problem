# PC-9989 · Exact entanglement death on strips has exponential depth in width divided by noise

**Partial result.** For open rectangular qubit strips of width $w\ge1$ and unrestricted length let $T(w,p)$ be the least depth from which all circuits at every greater or equal depth produce exactly fully separable states. Use [the card's model](https://openrsi.foundation/openrsi-physics/commons/p/PC-009989/) with zero input, disjoint nearest-neighbour unital trace-preserving quantum channels, and independent depolarization with Bloch multiplier $a=1-p$ on every site after every layer. Write $\lambda=-\log a$. Uniformly in $w$,
$$
\log T(w,p)=\Theta(w/p)\qquad (0<\lambda\le0.03).
$$
The lower examples have negative partial transpose (NPT). The upper bound applies to arbitrary product inputs, and gives finite depth on every fixed strip for every $p>0$. In particular this resolves the small-noise order of the logarithm **on a path**. The constants in the exponent are far apart.

## Attribution

[Denis Titov, #2858](https://github.com/OpenRSI-Foundation/physics-commons/issues/2858), [pinned proof §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/99168760b08b49a05eb842105d9006173fbfc13d/pc-9989-noise-depth/proof.md), already refutes universal constant depth in the plane and proves constant depth on a line at fixed noise. We use his single Pauli word, decoder, signed Pauli decomposition and deletion method. The quantitative issue in his (5) is that summing over site gaps costs order $1/p$ per gap. We group observables before the expansion at length of order $1/p$, keeping the gap sum bounded. In the opposite direction a long initial binary cascade before the square construction has an exactly countable price per logarithmic scale. Together these give the two-sided strip law.

[King, Corollary 2](https://arxiv.org/pdf/1210.8412) supplies the only external norm theorem used below. Related context includes [Nelson et al. on noisy circuits](https://arxiv.org/abs/2610.00548), [their Clifford setting](https://arxiv.org/abs/2411.02535), [Yan et al. on entangling power](https://arxiv.org/abs/2306.02836) and [Bakshi et al. on high-temperature Gibbs states](https://arxiv.org/abs/2403.16850). No effective Gibbs Hamiltonian is assumed here.

## Upper bound

Suppose $0<a<1$. Put $\ell=\lceil1/\lambda\rceil$, $b=w\ell$. We prove separability whenever $D=d/\ell\ge e^{120b}$. Partition the long coordinate into consecutive cells of $\ell$ columns, shortening only the last. Independently select uniform signed Pauli axes $u_i\in\{\pm X,\pm Y,\pm Z\}$. For cell $j$ set
$$
F_j=\bigotimes_{i\in j}(I+3u_i)-I,\quad
W(A)=\mathrm{Tr}\,\rho\prod_{j\in A}F_j,\quad Z(V)=\sum_{A\subseteq V} W(A).
$$
The normalized Hilbert-Schmidt norm of $F_j$ is $\sqrt{10^{|j|}-1}\le10^{b/2}$ where $|j|$ counts sites. Positivity of $Z(\mathrm{all})$ suffices since
$$
\rho=\mathbb E_u\, Z(\mathrm{all})\bigotimes_i(I+u_i)/2
$$
by checking the one-site formula on the Pauli basis and tensorizing. The weights integrate to one. Join cells whose indices differ by at most $R=\lceil2D\rceil+1$. Distinct components of $A$ have disjoint backward cones with no common gate, so product input gives factorization of $W(A)$.

Consider a connected $A$ of $k\ge1$ cells with successive index gaps $g_i\le R$. Propagate its observable backward through $m=\lfloor d/2\rfloor$ layers. At the noise with $t$ later layers already crossed, every Pauli word present covers at least one site per original selected cell by radius-$t$ balls about its support. Indeed each initial word acts nontrivially in each cell. Every active pair maps backward into a combination of active pairs since the adjoint preserves trace, and empty pairs stay empty. A surviving path through the Pauli expansion thus supplies the covering. Cancellation can only delete words.

Each such word has weight bounded below separately by
$$
1,\qquad \frac{k\ell}{2(t+\ell)},\qquad
\#\{i:(g_i-1)\ell\ge2t\}.
$$
One horizontal interval of radius $t$ meets at most $2+2t/\ell$ cells. Each marked gap separates any two representatives across it by at least $(g_i-1)\ell+1>2t$. These arguments include a short last cell. Use the average of the three bounds. In normalized 2-norm, noise contracts on this subspace by $a$ to at least that average power. All intervening adjoints contract normalized Schatten norms by unitality, trace preservation and interpolation. Summing over $0\le t<m$ gives a total exponent at least
$$
\frac m3+\frac{k\ell}{6}\log(1+m/\ell)
+\frac{\ell}{36}\sum_i(g_i-1).
$$
Indeed each gap contributes at least $\min(m,(g_i-1)\ell/2)$ before averaging, and $m\ge d/3$, $R\le4D$.

On the remaining layers King's inequality sends normalized exponent $r$ to $1+(r-1)/a^2$ with norm at most one, hence from 2 to $q=1+e^{2\lambda(d-m)}$. The backward cone uses at most $kw(\ell+2d)$ sites. Passage to operator norm therefore costs at most $2^{kw(\ell+2d)/q}\le2^k$, since $q\ge e^D$ and $b(1+2D)\le e^D$. Thus
$$
e^{2k}|W(A)|\le e^{-D/9} h^k\prod_i e^{-(g_i-1)/36},\qquad
h=2e^2\,10^{b/2}(1+D/3)^{-1/6}.
$$
Here $\lambda\ell\ge1$ was used in all three terms. Since $\log(1+D/3)\ge118b$, $h<10^{-6}$, and $G=\sum_{g\ge1}e^{-(g-1)/36}<40$. A prescribed cell $x$ has at most $k$ positions along the list determined by the gaps. Consequently
$$
\sum_{A\ni x\ \mathrm{connected}} e^{2|A|}|W(A)|
\le e^{-D/9}h/(1-hG)^2\le \eta,\qquad \eta=(2R+1)^{-1}.
$$
For the last comparison $2R+1\le9D$ suffices.

Starting from $Z(\varnothing)=1$, induct on $|V|$ to obtain $Z(V)/Z(V\setminus\{x\})\ge1-\eta$ for each $x\in V$. The difference of numerator and denominator sums $W(A)Z(V\setminus N[A])$ over connected $x\in A\subseteq V$, by component factorization, with $N[A]$ the closed neighbourhood. Relative to the denominator each last $Z$ costs at most $(1-\eta)^{-(2R+1)|A|}\le e^{2|A|}$ by successive deletions in smaller sets. The bound proves the induction and positivity. For $a=0$ the output is maximally mixed after one layer.

## Lower bound

Take the largest dyadic $W\le w$, $s=\lfloor W/(20\lambda)\rfloor$, $L=W2^s$, $K=LW$. Work in $W$ rows and $2L$ columns, paired horizontally into dominoes. In one layer retain the upper-left zero and replace every other site by the maximally mixed state using product channels on dominoes. This is unital. The noisy density is proportional to $I+aZ_{\rm corner}$. Track the single nonidentity word, calling each $Z$ a token. To split across $h$ sites use a CNOT controlled by the empty neighbour targeting the token, then $h-1$ SWAPs moving the new token outward. Each split has two tokens after every layer.

For $h=L,L/2,\ldots,2W$ split to the right by $h$ in parallel within each horizontal block of $2h$ columns, starting with one token at its top left. This costs $2L$ token-layer hits per scale. Then in every $W$ by $2W$ rectangle apply Titov's square cascade. At scales $h=W,\ldots,2$ halving successively, each $h$ by $2h$ cell splits right by $h$, then down by $h/2$ in the two resulting columns. All paths stay in their cells. Cost per cell is $4h$, so the second phase costs $4(K-L)$. One token now occupies each left end. Including the initial hit, and counting one more layer for decoding only in the depth, we have
$$
B=1+2Ls+4(K-L),\qquad d=2+2(L-W)+3(W-1).
$$

On each domino take Titov's unitary with columns $00,\Psi^+,11,\Psi^-$ in ket notation, $\Psi^\pm=(01\pm10)/\sqrt2$. It maps $ZI$ to $(ZI+IZ+XX+YY)/2$. After noise and transpose of every right qubit, each such factor vanishes off the $00,11$ block where its matrix is
$\left(\begin{smallmatrix}a&a^2\\a^2&-a\end{smallmatrix}\right)$.
Hence the global partial transpose has eigenvalue $4^{-K}(1-a^B r^K)$ with $r=a\sqrt{1+a^2}$. Since $1+a^2\ge2a$,
$$
K^{-1}\log(a^B r^K)
\ge \tfrac12\log2-\tfrac32\lambda-\lambda(5+2s/W)
\ge \tfrac12\log2-6.5\lambda-0.1>0
$$
for $\lambda\le0.03$. A separable state stays positive under this transpose, proving the obstruction. Unused rows can idle. Since $d\ge2L$, $\log T\ge(s+1)\log2\ge w\log2/(40\lambda)$. The upper bound and $\lambda\asymp p$ finish the proof.

## Checks and limits

The same calculation also gives exponential growth in width for **every fixed** $\lambda$ with $\delta=\log r-4\lambda>0$, the strict interior of Titov's planar sufficient range. Indeed choose $s=1+\lfloor W\delta/(2\lambda)\rfloor$ instead. The exact count gives $B/K\le4+(2s-3)/W$, so $K^{-1}\log(a^B r^K)\ge\lambda/W>0$. Then $\log T\ge(s+1)\log2$ while the cell upper bound still applies. No matching small-noise constants are inferred.

Run **python -I -B -X utf8 check.py** to reproduce [output.txt](output.txt). The script simulates token paths with collision checks and tests the squared NPT inequality in exact arithmetic at $p=1/50$. It also checks representative interval coverings. These finite checks supplement the proof. The threshold in an unrestricted plane, the optimal exponential coefficient, and detection with limited statistics remain open here.
