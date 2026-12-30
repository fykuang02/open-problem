# PC-4544 · Certified intensities at two trimer thresholds

For the set $B_h$ and intensity $\lambda_h=|B_h|/4$ in the [three-site result](README.md), I obtain

$$
 \boxed{0.2800508<\lambda_{0.45}<0.2801796,\qquad
        0.0400818<\lambda_{0.50}<0.0401287.}
$$

The difference between thresholds matters for the required length. In the Poisson limit the probability of at least one isolated triple reaches one half at $L/W^2\to(\log 2)/\lambda_h$. The bounds give $2.47<(\log 2)/\lambda_{0.45}<2.48$ and $17.27<(\log 2)/\lambda_{0.50}<17.30$ (use $0.693147<\log 2<0.693148$). This is a prediction in the joint limit, without a finite-$W$ error estimate.

### Reproducing the certificate

Run `python -I -B certify_intensity.py 14` with standard Python 3. All arithmetic in the [program](certify_intensity.py) is integral or rational. The default depth 12 gives a quicker, slightly wider enclosure. The following counts are in units of the smallest square at each depth.

| Depth $k$ | Evaluated boxes | $h$ | Inside $I$ | Unresolved $U$ |
|---:|---:|---:|---:|---:|
| 12 | 26,966 | 0.45 | 2,347,598 | 4,336 |
| 12 | 26,966 | 0.50 | 335,643 | 1,579 |
| 14 | 97,830 | 0.45 | 37,587,791 | 17,271 |
| 14 | 97,830 | 0.50 | 5,379,698 | 6,281 |

The exact enclosure at each row is $[I,I+U]\,2^{1-2k}$. Both thresholds are checked in a single traversal. Every unresolved square contributes its full area to the upper bound and zero to the lower bound, irrespective of the shape or regularity of the boundary.

### Reduction to seven shifted rational functions

If $\max(|x|,|y|)\ge 10$, the three bare energies $x,0,-y$ have range at least ten. A gap of at least five isolates one extreme site from both others. In the particle and hole blocks, after reversing fields as needed, the same site stays at distance at least four from both others in the diagonal part $D$ since all diagonal corrections belong to $[-1,0]$. For the off-diagonal part $V$ one has $\|V\|=1/\sqrt 2$. From $[D,e^{-it(D+V)}]=-[V,e^{-it(D+V)}]$, each transition amplitude away from that site is at most $2\|V\|/4$. Its escape probability is at most $2(2\|V\|/4)^2=1/4$. This applies to each spectator choice and the dephased average as well.

Put $p=x-y$, $d=x+y$. For one block, after shifting the middle energy to zero and doubling, the matrix has diagonal $(P+D,0,P-D)$ and unit nearest-neighbor couplings. Here $P=e p+1+(s+t)/2$, $D=e d+(s-t)/2$ with $e,s,t\in\{-1,1\}$. Let $f_j(P,D)$ be the dephased escape probability for site $j$. Simultaneous negation of $P,D$ preserves $f_j$ by negating the matrix and changing the sign of its middle basis vector. Thus $R_j$ is the average of $f_j(p+i,d+l)$ with the eight shifts
$$
 (i,l)=(0,0),(0,0),(\pm2,0),(\pm1,\pm1)
$$
where the last signs are independent. Reversing the sign of $d$ exchanges the endpoint labels, as does reversing $p$ by the previous symmetry. This preserves the minimum. The Jacobian from $(p,d)$ back to $(x,y)$ is $1/2$ in absolute value, hence $\lambda_h$ is half the qualifying area in the positive quadrant. There $\max(|x|,|y|)=(p+d)/2$, so we may omit $p+d\ge20$.

For the doubled matrix $A$ set $T_i=A^i$, $0\le i\le 2$, $H_{im}=\operatorname{Tr}(T_i T_m)$ and $w_i=(T_i)_{jj}$. The three eigenvalues are simple, so the powers span the diagonal operators in the eigenbasis. Projecting the site projector onto this span gives
$$
 f_j=1-w^T H^{-1}w
     =\frac{\det(H-ww^T)}{\det H}=\frac{N_j}{G}.
$$
Each determinant has degree at most six since entry $(i,m)$ has degree at most $i+m$. The program checks the four polynomial expansions by evaluating both sides on $\{-3,\ldots,3\}^2$, sufficient by interpolation separately in each variable. In particular
$$
 G=4D^2(D^2-P^2)^2+24D^4+40D^2P^2+48D^2+4P^2+32\ge32 .
$$

### Rigorous box evaluation

Tile $[0,20]^2$ by squares of side two. At subdivision level $j$ let $s_0=2^j$. Including a shift, each square has coordinates $((a+u)/s_0,(b+v)/s_0)$ with integers $a,b$ and $|u|,|v|\le1$. Multiply numerator and denominator by $s_0^6$. For every monomial the absolute sum of its expansion coefficients is obtained by replacing $a,b$ by their absolute values and $u,v$ by one, with the coefficient taken in modulus. Subtract its constant and two linear coefficient magnitudes, then sum the resulting remainders over monomials. This gives integer bounds $r,t$ in
$$
 N=n+w u+z v+\Delta_N,\quad |\Delta_N|\le r,\qquad
 G=g+x u+y v+\Delta_G,\quad |\Delta_G|\le t .
$$
In this display $x,y$ are local coefficients. Define $B=|x|+|y|+t$, $g_*=\max(32s_0^6,g-B)$, $X=wg-nx$, $Y=zg-ny$. Subtracting the linear approximation and multiplying through by $G$ yields
$$
 \left|\frac{N}{G}-\frac ng-\frac{X u+Y v}{g^2}\right|
 \le \frac{r g^2+|n|t g+(|X|+|Y|)B}{g^2g_*}.
$$

The program floors each of the three signed coefficients on a grid of step $2^{-48}$ and adds three grid units to the upward-rounded remainder. It sums the signed linear coefficients across all shifts before taking their absolute values, retaining the cancellation of gradients. The resulting bounds enclose $8\cdot 2^{48}R_j$ for each site. Taking the minimum of the three lower bounds and of the three upper bounds encloses the minimum loss. A strict lower bound above threshold certifies the full square. An upper bound at most threshold excludes it. Otherwise subdivide into four equal squares until depth $k$. A square resolved earlier counts for $4^{k-j}$ finest squares. The factor $2^{1-2k}$ in the table is half a finest square's area.
