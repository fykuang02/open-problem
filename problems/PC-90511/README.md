# Adapted polygon probes for the Chern number at finite hopping range

Feng-Yuan Kuang (Huazhong University of Science and Technology) · Research note developed with OpenAI Codex · 2026-12-31

[PC-90511](https://openrsi.foundation/openrsi-physics/commons/p/PC-090511/) · [Independent check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

**Partial improvement to explicit upper bounds.** I obtain $M_{24}\le107$, $M_{80}\le445$ and $M_{1000}\le7609$ without enumerating hopping cells. I use [Bo Chen's #4448](https://github.com/OpenRSI-Foundation/physics-commons/issues/4448), in particular the scaled probe inequality in [the fixed manuscript](https://github.com/bochencs/pc90511-maximal-chern-number-qwz-recurrence/blob/2c80823ba3a5aa9b4d0c263913cda4fdf5e45c00/shells.tex). That work already provides an exact, potentially expensive, recurrence for the full model. My calculation sharpens some inexpensive analytical estimates. The new values are upper bounds, with no claim of equality. The original model is in [#3788](https://github.com/OpenRSI-Foundation/physics-commons/issues/3788).

## A polygon adapted to the shell

Let $P$ be the hull of the integral points of squared norm at most $\rho_N$, $k=\lfloor\sqrt{\rho_N}\rfloor$, and $D_k$ the diamond with axial vertices at distance $k$. Put
$$
 a=\min_{n\ \mathrm{edge\ normal\ of}\ P}
 \frac{2h_P(n)-k\|n\|_\infty}{\|n\|_1},
 \qquad W=P\cap\bigcap_{\epsilon\in\{-1,1\}^2}(2P-a\epsilon),
$$
where $h$ denotes support. Thus $W$ uses the same translated-copy construction as the circular lens in #4448, with the exact shell polygon replacing the disk and an additional intersection with $P$. The definition of $a$ guarantees $D_k\subseteq W\subseteq P$, since $h_{D_k}=k\|n\|_\infty$. The construction preserves reflection symmetry in each axis.

Set $U$ equal to $P$ in quadrants I and III and $W$ in the other two. Exchange $P,W$ to form $V$. Both sets are convex: divide any segment at its crossings with the axes, on which the two polygons have identical intervals. The Fourier expansions of $X+Y$ and $X-Y$ have supports in $U,V$ respectively, since their frequencies have like and unlike signs. The mass support lies in $P$. A support normal in any quadrant sees its maximizer in that quadrant, by coordinate reflection for each constituent polygon and the common axial endpoints. Therefore
$$
 U+V=P+W,\qquad |U|+|V|=|P|+|W|,\qquad
 \operatorname{conv}(U\cup V)=P .
$$
It follows that $D_*=\operatorname{MV}(U,V)=\operatorname{MV}(P,W)$ with the mixed-area convention of #4448. The strict test in its scaled estimate is $D_*/2<D_*$, automatic. Applying that estimate at scale one yields
$$
 M_N\le\left\lfloor\operatorname{MV}(P,W)/2-|W|/4\right\rfloor .
$$
A rational lens poses no integrality issue because the scaled estimate uses arbitrarily large integer dilations before taking the limit.

## Comparison

The [calculation](check.py) clips the polygon by the translated edge half-planes using rational coordinates. It computes $\operatorname{MV}(P,W)$ by summing $h_W$ at the outward normals $(dy,-dx)$ of the oriented edges of $P$, which already include the edge length. The columns of [the output](check_output.txt) are shell number, squared radius, the face bound of #4448, new rational estimate and its floor.

| Shell | Squared radius | Prior face bound | New upper bound |
|---|---:|---:|---:|
|24|50|109|107|
|80|202|452|445|
|350|1066|2408|2372|
|1000|3365|7776|7609|

The circular estimate of #4448 alone also exceeds the new bound at each of these four shells. Some shells favor the face estimate, e.g. shell 23. One can take the better upper bound at each shell. This argument leaves the asymptotic constant open.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
