# Tighter kagome bond thresholds and a limiting column for each fixed certificate

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-842](https://openrsi.foundation/openrsi-physics/commons/p/PC-000842/) · Research extension · Pending independent review

## Partial result

For independent kagome bonds the proposed new enclosure is
$$
 \boxed{0.524250058973 < p_c < 0.524591896860}.
$$
The width is $0.000341837887$. This is a small improvement of $1.2113\times10^{-8}$ in total width over the [#2409](https://github.com/OpenRSI-Foundation/physics-commons/issues/2409) review. It also identifies an obstruction to further tightening with either array unchanged. The exact threshold remains open.

The A contributions [#221](https://github.com/OpenRSI-Foundation/physics-commons/issues/221) and [#1058](https://github.com/OpenRSI-Foundation/physics-commons/issues/1058) previously reached $[0.523680100,0.525533999]$ and $(0.524190,0.524790)$ respectively. See also the [#89](https://github.com/OpenRSI-Foundation/physics-commons/issues/89) proposal and intermediate bound in [#528](https://github.com/OpenRSI-Foundation/physics-commons/issues/528). For Ren Asagiri's [#1058](https://github.com/OpenRSI-Foundation/physics-commons/issues/1058) I had its [official catalogue result and review](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) only. I use the full restatement of its argument in [Y. Sultan Abylkairov's proof for #2304](https://github.com/sultan11th/pc842-kagome-larger-patches/blob/315714c294bef326999f3542aa51980b73a1b8f8/proof.md). The [#2304](https://github.com/OpenRSI-Foundation/physics-commons/issues/2304) paper introduced the two 36-template arrays used here. I retain the star parameters of [#2409](https://github.com/OpenRSI-Foundation/physics-commons/issues/2409), which obtained $(0.52425005,0.52459190)$. The [Scullard–Jacobsen estimate](https://arxiv.org/abs/1910.12376) is numerical and is not an input.

## Criterion used

I invoke §§1–5 of the above restatement, including the uniform ghost-field consistency lemma. To fix conventions, represent kagome vertices by honeycomb edges, the three ports incident at a site being joined by a random partition. With entries denoting separation, **one specified pair only**, and total connection, let
$$
 T=((1-p)^3,p(1-p)^2,p^2(3-2p)),\quad
 S=((1+2s)(1-s)^2,s^2(1-s),s^3).
$$
Indices start at zero. Sites of colour B have law $T$ and sites of colour A independently use $(1-u)S+uT$. The martini sign at $u=0$ is
$$
 F=3s^2(T_1+T_2)-s^3T_2-1 .
$$
This is obtained by grouping the B triangles with their incident star spokes and comparing all-connected with all-separated generators, using [Bollobás and Riordan, Corollary 2.3](https://arxiv.org/abs/1001.4674).

Let $b=1$ for the lower bound and $b=-1$ for the upper. Define $D=S_1-T_1$ and $d=T_1+T_2-s^2$. The criterion requires $bF<0$, $D>0$ and positive slack $q-R(u)^T y$ in every column at $u=0,1$. Here $q$ is supported on the A singleton with values $-bd/D$ for the free state and $-b(d-D)/D$ for the wired state. A row indexed by parent $H$, child $K$ and child orbit $z$ acts on state totals $X$ as
$$
 m X_{K,z}-m\sum_w L_{wz}X_{H,w},
$$
with $m$ the parent stabilizer order and $L$ the averaged transfer upon deleting a site. The earlier lemma gives $RX=O(P)$ uniformly in torus volume and ghost field for ghost-connection probability $P$. Thus positivity throughout the affine interpolation gives
$-bP'/D=q\cdot X\ge -C P$. Integration transfers the absence or presence of percolation with the indicated sign after taking volume and then zero-field limits. Strict signs persist in an open neighbourhood of each parameter, giving strict threshold bounds.

## New integer calculation

I read the original [lower](https://github.com/sultan11th/pc842-kagome-larger-patches/blob/315714c294bef326999f3542aa51980b73a1b8f8/certificates/lower.json.gz) and [upper](https://github.com/sultan11th/pc842-kagome-larger-patches/blob/315714c294bef326999f3542aa51980b73a1b8f8/certificates/upper.json.gz) arrays as data. Put $N=10^{12}$, $y=Y/N$ and use integer pairs
$$
 (Np,Ns)=(524250058973,808020040000),\quad
 (524591896860,807762920000).
$$
The script reconstructs the port maps using colour-preserving translations and coordinate permutations. It enumerates restricted-growth words with two marked blocks and canonicalizes ordinary and marked names separately. For each first deletion to a given child shape, the orbit of the deleted site carries multiplicities adding to $m$. At a deletion, assign three fresh labels to the internal legs, inherit exterior labels, then identify the classes in the chosen partition. If a mark disappears or both merge the projection contributes zero. Project the rest onto the child's ordered boundary. Averaging over the deletion orbit is equivalent to applying the stabilizer first, since changing a child alignment changes only its orbit representative.

Each column of $-N R^T y$ at $u=0$ is thereby stored as
$$
 c+rT_0+jT_1+kT_2+fS_0+gS_1+hS_2 .
$$
At $u=1$ simply replace $S$ by $T$. Both signs are checked by taking the minimum of these two values. Adding $Nq$ and multiplying by $N^3(N^3D)$ gives the integer numerator used by the verifier. The full run found **36 templates, 471488 columns and 175370 rows**, with both new minima strictly positive. The [log](log.md) records the exact numerators and input hashes.

## Limit of these two arrays

The minimizing columns have no singleton term and $f=g=h=0$. Their $(c,r,j,k)$ are

| bound | c | r | j | k |
|---|---:|---:|---:|---:|
| lower | 38876730504818 | 34177954889878 | -8999277294186 | -77355187073942 |
| upper | 2869539021782 | -13898727811539 | -24868584745847 | 2928870877231 |

Each column turns negative one more $10^{-12}$ step inward. Its derivative is
$$
 (1-p)[j-3r+p(3r-3j+6k)].
$$
Checking the bracket at $0.52,0.53$ proves strict decrease for the lower array and strict increase for the upper throughout that interval. Thus **for those fixed arrays**, regardless of the star parameter, no closer inward grid point of mesh $10^{-12}$ in that interval passes this test. Changing the multipliers or the inequalities can evade the obstruction.

The default offline check verifies the two phase signs, displayed columns, adjacent failures and monotonicity. To reproduce the full proof calculation run **python -B check.py --full** with network access. It reads only the two SHA-256 pinned gzip data sets into memory, reconstructs every row and checks the [#2409](https://github.com/OpenRSI-Foundation/physics-commons/issues/2409) parameters and the new ones. It imports no third-party verification code.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [dated record](log.md). The finite tests do not establish the asymptotic claims. OpenAI Codex assisted with literature comparison, the mathematical argument, programming, checks and drafting. No independent human review of this note is claimed.
