# A sharp eight-point packing bound for the annulus

In the unit flat square torus, at most **eight** points can have every pair at distance at least $1/(2\sqrt2)$. Eight are attained by $(a/4,b/4)$ with $a,b\in\{0,1,2,3\}$ and $a+b$ even. The proof below uses the positive Fourier coefficient bound for packings and a finite integer certificate.

For a displacement let $x,y$ be twice the absolute values of its two shortest coordinate differences. Then $0\le x,y\le1$, and the far condition is $2(x^2+y^2)\ge1$. Write $c_i(x)=\cos(\pi i x)$ and
$$
 f(x,y)=9920+\frac12\sum_{(i,j,w)} w
   \big(c_i(x)c_j(y)+c_j(x)c_i(y)\big)
$$
with triples
$$
 \begin{array}{rrrr}
 (1,0,31220)&(1,1,23644)&(2,0,9228)&(2,1,12264)\\
 (3,3,879)&(4,1,375)&(4,2,784)&(4,3,677).
 \end{array}
$$
As a function of the original torus displacement, this is a trigonometric polynomial with nonnegative Fourier coefficients and constant coefficient $9920$. The integer check below proves $f\le0$ on the closed far region. For $N>0$ mutually distant points sum $f$ over all ordered displacements including the diagonal. Each Fourier character contributes the squared modulus of a sum of phases times its nonnegative coefficient. Thus
$$
 9920 N^2\le \sum_{a,b} f(x_{ab},y_{ab})\le Nf(0,0)=88991 N,
 \qquad N\le88991/9920<9 .
$$

## Integer enclosure

Run [verify_packing.py](verify_packing.py) with Python 3.10 or later. It subdivides $[0,1]^2$ into closed dyadic squares, discarding a square as near only if its upper-right corner satisfies $2(x^2+y^2)<1$. Otherwise it bounds $f$ on the entire square from above. If the bound is positive it tests all four children. The finest side used is $1/1024$.

At a corner, fold each cosine argument $\pi s$ to $0\le s\le1$ by evenness and period two in $s$. Use $D=10^6$. The code bounds $|\pi-355/113|<1/D$ by the alternating series for Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, which follows by the tangent addition formula. This replacement changes a cosine by at most $1/D$. The degree-20 cosine polynomial is also its degree-21 Taylor polynomial at zero, giving error at most $4^{22}/22!<1/D$. Exact rational evaluation, flooring to a multiple of $1/D$, and clipping to $[-1,1]$ therefore give cosine error at most $3/D$. A product error is at most $6/D$. The corner upper bound adds $6\sum w/D$ to the computed value.

On a square of side $1/n$, bilinear interpolation has uniform error at most
$$
 \frac{\|\partial_{xx} f\|_\infty+\|\partial_{yy} f\|_\infty}{8n^2}
 \le \frac{2\sum w(i^2+j^2)}{n^2}.
$$
Indeed interpolate successively in the two coordinates using the single-variable linear interpolation remainder and the fact that interpolation is a contraction in the uniform norm. Differentiating the displayed cosine sum gives the last inequality from $\pi^2/8<2$. The interpolant is a convex combination of the four corner values. The checker adds this error to the largest corner upper bound using integer arithmetic after clearing denominators. This covers every point including the circular boundary.

## Independent integer enclosure

The checker also uses a uniform grid of denominator $n=1024$. Starting from the exact values at zero and $\pi$, it repeatedly halves the angle in $[0,\pi]$ using the positive square root of $(1+\cos t)/2$, then reflects about $\pi/2$. At scale $U=10^{12}$ each lower endpoint is rounded down by integer square root and each upper endpoint up by adding one. This gives a maximum interval width of $\delta=82$ units of $1/U$ and uses no approximation to $\pi$ in the vertex values.

Compute $2U^2 f$ using the lower cosine endpoints, then add $4U\delta\sum w$ since either factor can have either sign. At a vertex $(a/n,b/n)$ it suffices to test $2((a+1)^2+(b+1)^2)\ge n^2$, a superset of the vertices of all cells meeting the closed far region. Symmetry reduces this to 320,049 vertices. Adding the same interpolation remainder to their common upper bound still gives a strictly negative result. The script also checks the 28 distinct pairs of the eight-point configuration.

## Consequence for weighted pairs

For a finite probability distribution, the ordered sum of products of masses on far pairs is at most $7/8$. When two positive masses are not far apart, put their combined mass at the one with the greater total mass of far neighbors. This cannot decrease the objective, since there is no edge between them or to themselves. Repeating gives a mutually distant support of size at most eight. The sum there is one minus the sum of squared masses, hence at most $7/8$. For any probability measure take $N$ independent samples, assign each weight $1/N$, and take expectations. The expected ordered far mass is $1-1/N$ times the far probability for two independent samples. Sending $N\to\infty$ gives the same bound, attained by equal masses on the eight-point configuration.

In [the profile representation](PROFILES.md), apply this estimate to $|b|/\int|b|$ when the denominator is positive, with zero contribution otherwise. Since $\int|b|\le m$, the annular observable obeys $|q|\le 7m^2/(8d)$ with $d=1-\pi/8$. Sharpness for the unrestricted geometric packing does not imply sharpness for H14 profiles.
