# The three-unit estimate down to twice the residue

We extend [the sparse matching proof](sparse.md) to
$$
                  W=3(q+r),\qquad 2r\le q<3r,\qquad r>0
$$
at **every** height and twist. Write $N=Wd$, $n=N/3$, $m=rd$ and $x=W/r\in[9,12)$. Here $n$ is the size of a face class. Write $a=141/50$. It suffices to show
$$
                     C_{111}\ge3(C_{210}-C_{300}).                 \tag{O1}
$$
Assume $C_{210}>0$. In particular $c\equiv d\bmod3$.

## 1. Refining the central lower bound

From the construction of (S2), we get
$$
            C_{111}\ge\max\{a^n,\,3(a^n-(5/2)^n)\}.                 \tag{O2}
$$
Indeed keep the zero color fixed, and use each of the three face classes in turn as the initial class $A$. In a given construction with a fixed independent flip set $T$, distribute weight $2^n 4^{-|T|}$ equally among its distinct outputs. This gives each output weight at most one. For a single initial class the total weight is at least $a^n$ by (S2).

An output common to constructions starting at $A$ and $B$ must have either every $AB$ edge zero or none zero. In fact on each $AB$ edge the indicator is the flip status of its $B$ endpoint in the first construction and of its $A$ endpoint in the second. The bipartite face graph on these classes is connected. In the planar triangular lattice its two-step displacements include the differences of $(1,0),(0,-1),(-1,1)$, generating the index-three sublattice of one class, and connectivity passes to the quotient. Thus all these indicators coincide. It follows that an output with flips of both types occurs in just one construction, since a full class of flips precludes all flips of the other type. A proper nonempty subset of a single class permits at most two constructions, because some but not all edges to that class are zero. The empty set or a full class permits at most three.

Retain all weight on mixed sets, half on proper nonempty pure sets, one third on the empty or full sets. Now each output has total weight at most one. The loss per initial class is
$$
  2^n\left[\tfrac23(1+2\cdot4^{-n})+(5/4)^n-1-4^{-n}\right]
          \le(5/2)^n .
$$
This proves (O2).

## 2. Encoding the matching of index zero

Let $D=Wp+cq$ be the east change in one step on the line. The index-zero matching has north count $m$, east count $E=n-D$ and stay count $S=N-m-E$. We may take $E\le S$ by interchanging east and stay. The integral map on black cells $(u,y)\mapsto(-u-y,y)$, with an added $(1,0)$ on white cells, keeps the north type and takes the twist to $-c-d$ modulo $W$. It preserves $q,r,d$. Apply the [intersection inequality](polygon.md) to the other two colors of indices two and one in a contributing coloring. This gives
$$
           0\le dq+2D\le3m,\qquad
 U=E/m,\quad V=S/m,\quad U+V=x-1,\quad (x-4)/2\le U\le V.         \tag{O3}
$$
The first lower bound is $E\le S$, and $|dq+2D|\le3m$ follows using the difference $q/W$ in north proportions. In particular $V\ge4$.

Label the index-zero north inputs in the first row in cyclic order, choosing any one as a mark and using increasing integer lifts $A_{0,i}$ with $A_{0,i+r}=A_{0,i}+W$. In each row $t$ the input at $A_{t,i}$ is followed by $\ell_{t,i}\ge0$ east edges and then a north output at
$$
 A_{t+1,i}=A_{t,i}+\ell_{t,i},\qquad
 g_{t,i}=A_{t,i+1}-A_{t,i}-1,\qquad
 s_{t,i}=g_{t,i}-\ell_{t,i}\ge0 .
$$
Indeed the path must end before the next input since its white vertex is already used. The rest of the gap consists of stays. No horizontal cycle is possible in this matching since every row has north inputs. Hence $\sum\ell=E,\ \sum s=S$ over one period.

Twisted closure and preserved order give $A_{d,i}=A_{0,i+j}+c$, where summing the increments gives $E=cr+jW$, i.e. $j=(d-c)/3-p$. Continue the labels with this rule. Put
$$
                      h=\gcd(r,j),\qquad L=m/h .
$$
Following the same strand through successive rows cyclically permutes the $m$ input labels, with the index shifted by $j$ at the seam. There are $h$ orbits of length $L$. The $\ell$ values along **each** orbit sum to $E/h$, because $r/h$ passages of the seam give displacement $(r/h)c+(j/h)W$.

For prescribed $\ell$ values, fixing the first marked position still leaves at most
$$
                    \binom{\lfloor S/L\rfloor+h-1}{h-1}            \tag{O4}
$$
possibilities. To see this, fix one valid realization if any. The difference in lifted positions from that realization is constant along each orbit, so it is an integer $\beta_i$ depending only on $i\bmod h$. One $\beta$ is fixed to zero. Therefore the $s_{t,i}$ change by $\beta_{i+1}-\beta_i$. Their minima within the $h$ orbits determine these differences and hence the realization. These nonnegative minima have fixed sum, since the changes telescope, and their sum is at most $\lfloor S/L\rfloor$. Counting weak compositions proves (O4).

Let $k$ count contractible cycles in the complement. Each requires a cap, as in the proof of (S3). Each cap can be charged to a distinct **positive** east run. Along the east-stay row circle follow the cap from its left white end toward the right, allowing a wrap. Its first edge is a stay. Thus the entering east edge is in the fixed matching and the first black vertex has its outgoing north edge in that matching. This is the end of a positive run. In particular $k\le\#\{\ell>0\}$.

Write $F(z)=(1+z)/(1-z)$ and $f(b,s)=[z^s]F(z)^b$, so a positive run has weight two. Marking the initial input in $W$ possible positions and dividing by the $r$ choices of mark on each matching gives
$$
 \sum_{\text{index-zero matchings}}2^k\ \le\
   x\binom{\lfloor S/L\rfloor+h-1}{h-1} f(L,E/h)^h
                       \quad (L\ge2).                              \tag{O5}
$$
For $L=1$ we have $d=1,h=r$ and all $\ell$ equal the integer $U=c$ by the seam relation and $0<U<W$. Since $c\equiv1\bmod3$, (O3) forces $U=4$. A run filling its gap cannot witness a cap in this case. Indeed the next input starts another positive run and so the complementary path arriving there goes through the stay to a top port. Thus a witnessed cap requires $s_{t,i}>0$. Recording just the gaps now gives
$$
                  \sum 2^k\le x f(m,S)\qquad (L=1).               \tag{O6}
$$

## 3. Uniform estimates

We prove (O1) analytically for $m\ge68$. Use $z=4/5$, so $F(z)=9$. For $b\ge2$,
$$
                f(b,s)\le 9^b(5/4)^s\,\gamma,\qquad
                \gamma=\frac{16(4/5)^4}{81}.
$$
Indeed the probabilities $f(b,s)z^s/F(z)^b$ are convolutions. Their maximum cannot increase with $b$, and at $b=2$ the coefficients are one at zero and $4s$ at $s>0$. The maximum is attained at four and five.

For $H(V)=(1+V)^{1+V}/V^V$ the binomial in (O5) is at most $H(V)^h/(1+V)$. This follows by considering the sum of $h$ independent geometric variables with probabilities $\Pr(X=k)=(V/(1+V))^k/(1+V)$ for $k\ge0$. The probability at $\lfloor Vh\rfloor$ is at most the largest single-site probability $1/(1+V)$. Also $H(4)\gamma=80/81$ and $H(V)\le H(4)(5/4)^{V-4}$ by concavity of $\log H$ for $V\ge4$. Hence (O5) gives at most
$$
        \frac{x}{1+V}\,9^m(5/4)^{mU+h(V-4)}
            \le 2\left[9(5/4)^{x-5}\right]^m.
$$
In (O6) the same last bound follows from $x\gamma<2$ and $V=x-5$.

By the two-color count in [the sparse proof](sparse.md), $C_{210}-C_{300}\le 2\sum 2^k$. Thus (O2) proves (O1) provided
$$
     \left(\frac{a^3}{9(5/4)^4}\right)^m
                       \left(1-\left(\frac{5/2}{a}\right)^{3m}\right)\ge4 .
$$
Here we used $x\ge9$ and $a^{1/3}>5/4$. Both factors increase, and the inequality at $68$ is checked with rational arithmetic.

## 4. Finite certificate

[The Python certificate](orbit.py) and [its output](orbit_output.txt) complete the proof. For $1\le m<68$ enumerate $d\mid m$, set $r=m/d$, and try $2r\le q<3r$, all $c\equiv d\bmod3$ and all primitive $p$ allowed by (O3). Test (O5) or (O6) against (O2). The factor two in the two-color bound can be dropped if $C_{300}=0$, which holds in particular if the index-three east or stay count $n+2D$ or $n-2(D+dq)$ is negative. The coefficient $f$ is evaluated by convolving the binomial coefficients of $(1+z)^b$ and $(1-z)^{-b}$.

Only nine parameter choices remain. For these the code tries every sequence of size-$r$ north sets, computing the low matching from the unique output in each gap and checking the east count. Trace the complementary cycles, counting their winds by signed edge totals. With one or three essential cycles of the required class the contributions to $C_{210}-C_{300}$ are $2^k$ and $2^{k+1}$ respectively. Other cases contribute zero. In the three cases where (O2) still does not suffice, the same enumeration with north content $W/3$ and east count $n$ counts the central coefficient. Its complementary cycles need equal numbers of the two orientations among the essential ones because the two heights must agree. All tests use integer or rational arithmetic. This proves (O1).
