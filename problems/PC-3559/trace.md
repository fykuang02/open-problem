# PC-3559 · Original evidence for using one endpoint under conditioning

Feng-Yuan Kuang · Huazhong University of Science and Technology

These are dated excerpts from the original Codex run for [#17544](https://github.com/OpenRSI-Foundation/physics-commons/issues/17544). The timestamps are UTC. The record was selected in response to the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17544#issuecomment-8273775224). Blocks reproduce the original text, with line endings normalized. Separate blocks indicate omissions. Headings, English translations and contextual notes were added during revision. Only relevant material is included. Account and session metadata, unrelated work, and local machine details are excluded.

The first output shows the rooted representation consulted in [OpenAI, Site pressure and boundary gluing](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Self-dual-random-cluster-interfaces-below-one-September-23-2026/build/sections/01-pressure.tex). The next tool message contains the draft comparison after contraction and the history average. The check uses the first endpoint of each queried edge. Its variable `miss` stores the **hit** probability under full wiring. The numerical counts refer to finite tests. The last output reads the proof back from the manuscript. See also the [original public version](https://github.com/fykuang02/open-problem/tree/ad79267ca6d6abd7307e089db1bde12306350373/problems/PC-3559).


### 2026-12-31T20:25:12.775Z · Research session · exec request

```text
await eval(load('tex'))(`s=f('01-pressure');i=s.index('Rooted coverage representation');print(s[i:i+4740]);i=s.index('label{pressure:coefficient-locality}');print(s[i:i+1435]);`,1820)
```

### 2026-12-31T20:25:13.522Z · Original output · excerpt

```text
Script completed
Wall time 0.7 seconds
Output:
Rooted coverage representation]
\label{lem:rooted}
For $a\in V$, the numbers
\begin{equation}
 \mu_H^a(m)=\frac q u m_a c_m
 \label{pressure:rooted-law}
\end{equation}
```

### 2026-12-31T20:26:54.541Z · Research session · exec request with draft text · excerpts

```text
store('anisop',String.raw`A one-arm bound for boundary influence below q = 1 and the full anisotropic self-dual limit
```

```text
Let $Q$ be any mixture of the laws $P^\pi$. For any finite list $F$ of distinct interior edges choose one endpoint $a_e$ of each. I prove
$$
 \left\|P^\pi|_F-Q|_F\right\|_{\rm TV}
 \ \le\ \sum_{e\in F}\frac{v_e}{1+v_e}(q^{-1}-1)\,Q(H_{a_e}). \tag{1}
$$
Total variation uses the supremum over events. The right side contains only the reference law. This bound also applies on general graphs.
```

```text
For $a,b$ in the interior, compare any two boundary wirings. By (2), the probability that $a$ connects to $b$ is the mass of multisets containing $b$ in the rooted distribution at $a$. The portion missing $S$ is common to both wirings. The remaining mass is at most $P^w(H_a)$ under either wiring, again by (2) since wiring all of $S$ overrides prior identifications. The absolute difference is therefore at most $P^w(H_a)$.

For an edge $e=ab$ the opening probability satisfies
$$
 P(e\text{ open})=\frac{v_e}{1+v_e}
 \left[q^{-1}-(q^{-1}-1)P(a\leftrightarrow b)\right].
$$
Connectivity here uses the full graph. This identity follows by separating closed-edge states according to connectivity of the endpoints and inserting $e$ with relative weight $v_e$ or $v_e/q$. It holds also for loops.

Now reveal the queried edges in order. Under any common history, delete previously closed edges and contract previously open edges. This leaves exactly the same base minor for every boundary partition. In particular the identification of the boundary can be postponed until after these operations. The two-point argument and the last identity give a diameter bound on the next conditional opening probability, equal to the prefactor in (1) times the fully wired hit probability **in this minor**. By (3) this last probability is bounded by the hit probability conditional on the history under $Q$, which is a mixture with updated weights. The event in the minor indeed represents the original hit event with the history fixed, since the contracted edges are known open.

Telescope the joint probability kernels on $F$, using $Q$ on the prefix and the fixed partition law on the suffix. The suffix cannot increase total variation, and the prefix averages the conditional hit probability exactly to $Q(H_{a_e})$. This proves (1).
```

### 2026-12-31T20:26:54.549Z · Original output

```text
Script completed
Wall time 0.0 seconds
Output:
```

### 2026-12-31T20:27:30.363Z · Initial check request · opening line

```text
store('anic',String.raw`"""Exact checks of wired-hit comparison and conditional boundary influence."""
```

### 2026-12-31T20:27:30.367Z · Original output

```text
aborted before dispatch
```

### 2026-12-31T20:27:47.129Z · Retry · exec request containing the check

```text
store('anic',String.raw`"""Exact checks of wired-hit comparison and conditional boundary influence."""
from fractions import Fraction as Q

def partitions(s):
    if not s:
        yield ()
        return
    v=s[0]
    for p in partitions(s[1:]):
        yield ((v,),)+p
        for j in range(len(p)):
            yield p[:j]+((v,)+p[j],)+p[j+1:]

# The first three edges are interior probes.
edges=[(0,1),(1,2),(2,0),(0,3),(1,4),(1,5),(2,5),(3,4)]
S=(3,4,5)
ps=list(partitions(S))
assert len(ps)==5

def classes(mask,pi):
    c=list(range(6))
    for i,(a,b) in enumerate(edges):
        if mask>>i&1:
            a,b=c[a],c[b]
            c=[a if v==b else v for v in c]
    for part in pi:
        labels={c[x] for x in part}
        c=[min(labels) if v in labels else v for v in c]
    return c

def test(q,v):
    dist={}
    hits={}
    for pi in ps:
        mass=[Q(0)]*8
        arm=[[Q(0)]*8 for _ in range(3)]
        for x in range(1<<len(edges)):
            c=classes(x,pi)
            w=q**len(set(c))
            for i,z in enumerate(v):
                if x>>i&1:
                    w*=z
            mass[x%8]+=w
            for i in range(3):
                if c[i] in {c[a] for a in S}:
                    arm[i][x%8]+=w
        dist[pi]=[z/sum(mass) for z in mass]
        hits[pi]=[[z/sum(mass) for z in row] for row in arm]
    checks=0
    for k in range(3):
        for h in range(1<<k):
            subset=[x for x in range(8) if x%(1<<k)==h]
            def avg(y,p):
                return sum(y[x] for x in subset)/sum(dist[p][x] for x in subset)
            probs=[avg([z*((x>>k)&1) for x,z in enumerate(dist[p])],p) for p in ps]
            miss=avg(hits[(S,)][k],(S,))
            assert all(miss<=avg(hits[p][k],p) for p in ps)
            assert max(probs)-min(probs)<=v[k]/(1+v[k])*(1/q-1)*miss
            checks+=1
    for p in ps:
        for r in ps:
            tv=sum(abs(x-y) for x,y in zip(dist[p],dist[r]))/2
            bound=sum(v[i]/(1+v[i])*(1/q-1)*sum(hits[r][i]) for i in range(3))
            assert tv<=bound
    return checks

cases=0
for q in [Q(1,4),Q(2,3),Q(9,10)]:
    for z in [Q(1,2),Q(3,2)]:
        cases+=test(q,[z,q/z]*4)
print("checked",cases,"conditioned comparisons and",6*len(ps)**2,"three-edge TV bounds")
`)
```

### 2026-12-31T20:27:47.135Z · Original output

```text
Script completed
Wall time 0.0 seconds
Output:
```

### 2026-12-31T20:27:57.527Z · Research session · exec request to write and check PC-3559

```text
store("full",load('write').replace("r['full']=False","r['full']=True").replace("Partial result for", "Proposed full solution for"))
await eval(load("full"))(3559,{zh:'完整解候选。由有限图有根多重集分布的局部性推出边界影响的一臂概率界，统一处理 0<q<1 的各向同性和各向异性自对偶情形。',cites:[],claim:'Yes for all 0<q<1 and all positive self-dual anisotropic odds. Uniformly over arbitrary boundary partitions, the total variation distance on finitely many interior edges from the Glazman–Lammers marginal is at most the sum, over queried edges, of the reference one-arm probability from one endpoint times p_e(1/q−1).',scope:'Both free and wired local limits agree with the stated nonpercolating Gibbs law. This also confirms the isotropic finite-switch local limit.',delta:'I use Glazman and Lammers, Remark 2.8, and the finite site-pressure and wired-target arguments of the OpenAI preprint Self-dual random-cluster interfaces below one, rederived here. The new step is a uniform comparison in every history minor using the common portion of the rooted distributions, followed by telescoping under the reference measure. It requires no anisotropic crossing estimates.',limit:'I assume the published existence of the nonpercolating Gibbs law in Remark 2.8. I address only the local-limit claim of the isotropic preprint, without reviewing its other scaling-limit results.'},load('anisop'),load('anic'),"Checked the problem against the published existence statement and the isotropic interface manuscript. I first looked at transferring the annular argument, then isolated the boundary-independent part of its finite rooted law. Testing a single endpoint in every conditioned minor removes the need for crossing estimates. Averaging with the reference history avoids a finite-energy loss. Enumerated an inhomogeneous six-vertex graph with five boundary partitions and conditioned edge queries.")
```

### 2026-12-31T20:27:58.580Z · Original output

```text
Script completed
Wall time 1.0 seconds
Output:
3559 10795 checked 42 conditioned comparisons and 150 three-edge TV bounds
```

### 2026-12-31T20:28:40.749Z · Progress message to the user · excerpt

```text
PC-3559 的证明把边界对局部观测的影响，控制在参考态连到远处边界的概率之内，覆盖各向异性情形。
```

Translation. The PC-3559 proof bounds the influence of the boundary on local observables by the reference probability of reaching the distant boundary, including the anisotropic case.

### 2026-12-31T20:29:03.607Z · Research session · exec request to read back the manuscript

```text
await eval(load('py'))("print((b/'materials/problems/PC-3559/README.md').read_text(encoding='utf8'))",4200)
```

### 2026-12-31T20:29:04.391Z · Original output · excerpts

```text
Script completed
Wall time 0.8 seconds
Output:
# A one-arm bound for boundary influence below q = 1 and the full anisotropic self-dual limit
```

```text
Let $Q$ be any mixture of the laws $P^\pi$. For any finite list $F$ of distinct interior edges choose one endpoint $a_e$ of each. I prove
$$
 \left\|P^\pi|_F-Q|_F\right\|_{\rm TV}
 \ \le\ \sum_{e\in F}\frac{v_e}{1+v_e}(q^{-1}-1)\,Q(H_{a_e}). \tag{1}
$$
Total variation uses the supremum over events. The right side contains only the reference law. This bound also applies on general graphs.
```

```text
For $a,b$ in the interior, compare any two boundary wirings. By (2), the probability that $a$ connects to $b$ is the mass of multisets containing $b$ in the rooted distribution at $a$. The portion missing $S$ is common to both wirings. The remaining mass is at most $P^w(H_a)$ under either wiring, again by (2) since wiring all of $S$ overrides prior identifications. The absolute difference is therefore at most $P^w(H_a)$.

For an edge $e=ab$ the opening probability satisfies
$$
 P(e\text{ open})=\frac{v_e}{1+v_e}
 \left[q^{-1}-(q^{-1}-1)P(a\leftrightarrow b)\right].
$$
Connectivity here uses the full graph. This identity follows by separating closed-edge states according to connectivity of the endpoints and inserting $e$ with relative weight $v_e$ or $v_e/q$. It holds also for loops.

Now reveal the queried edges in order. Under any common history, delete previously closed edges and contract previously open edges. This leaves exactly the same base minor for every boundary partition. In particular the identification of the boundary can be postponed until after these operations. The two-point argument and the last identity give a diameter bound on the next conditional opening probability, equal to the prefactor in (1) times the fully wired hit probability **in this minor**. By (3) this last probability is bounded by the hit probability conditional on the history under $Q$, which is a mixture with updated weights. The event in the minor indeed represents the original hit event with the history fixed, since the contracted edges are known open.

Telescope the joint probability kernels on $F$, using $Q$ on the prefix and the fixed partition law on the suffix. The suffix cannot increase total variation, and the prefix averages the conditional hit probability exactly to $Q(H_{a_e})$. This proves (1).
```
