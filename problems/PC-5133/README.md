# PC-5133 · A posterior path inequality for noisy circuit outputs

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005133/). **Partial result.** For every realized circuit, even with non-Haar gates, I obtain the requested Markov bound at every depth if
$$
 3q<1,\qquad q=1-\frac{p^2}{4-3p}.
$$
At depth at most two I obtain it for every fixed $p>0$. Both regimes permit polynomial sampling. A path estimate below also covers sparse gate schedules. The weak-noise, unrestricted-depth question remains open.

The target here is the averaged conditional $L^1$ error. See [approximate Markovianity](https://arxiv.org/abs/2510.06324), [conditional correlations](https://arxiv.org/abs/2510.06328), [depth-dependent sampling](https://arxiv.org/abs/2610.00548), and [measurement-based unraveling](https://arxiv.org/abs/2306.16455). The argument uses two posterior reset histories. A single sampled history does not justify conditional independence in the mixture.

## 1. Geometry and posterior odds

Take gates as vertices, filling idle sites with identity vertices. Internal wires between consecutive layers are undirected edges. On each edge independently, with probability $p$, discard the qubit and insert $I/2$ at the next gate. Call that edge cut. Include the last layer's noise in the output POVMs. The circuit has product input, and each cut separates tensors. Given the pattern of cuts, the joint law of output bits is a product over components of the uncut graph. Each component has a normalized output law even if it emits no final bits. This follows by using normalized inputs and partial traces at its boundary.

Fix outcomes $B=b$ and condition on the other cuts. On the remaining edge, the likelihood with an intact wire is at most four times the likelihood with a cut. Indeed four times the replacement map minus identity is a sum of the three nonidentity Pauli conjugations. Inserting this completely positive difference into the circuit gives nonnegative probability weight, also with side information on all the other wires. Hence even under arbitrary partial exposure of the cuts the posterior probability of cutting a specified unexposed wire is at least
$$
 \mu=p/[p+4(1-p)].
$$
This holds for any nonzero conditioning probability.

## 2. Double cuts and swapping

Sample $b$ from its actual marginal. Given $b$, sample two independent copies of the joint flag and output law conditioned on $b$. Keep an edge in the union if at least one copy leaves it intact. If no component of this union contains both an output in $A$ and one in $C$, interchange the two copies on every component meeting $A$. Swap both the internal edge flags and the output variables there. All external edges are cut in both copies, so the joint product of priors and conditional likelihoods is preserved, as are $b$ and the union. The map is an involution.

Consequently the laws of $(A_1,C_1)$ and $(A_2,C_1)$ agree as subprobabilities on the disconnected event. Their full conditional laws are the joint and product distributions in the question. The target $L^1$ error is at most twice the union connection probability averaged over $b$.

For a fixed simple path of $k$ edges condition on $b$ and copy one's flags. On its $M$ cut edges the other copy must be intact. By successive exposure this costs at most $(1-\mu)^M$. Now average over the first flags **and** $b$. The first flags revert to the independent prior, so the path probability is bounded by $(1-p\mu)^k=q^k$. The two histories need not be independent after averaging.

## 3. Bounds and sampling

If $r$ is the distance between $A$ and $C$, a path from one to the other needs at least $r-1$ edges. Each traversed gate contributes at most one spatial step. For $r\ge2$, the number of simple paths of length $k\ge1$ from $A$ is at most $4|A|3^{k-1}$. This includes multigraphs. Therefore
$$
 \|P_{ABC}-P_{AB}P_{C|B}\|_1
 \le \frac{8|A|}{3}\frac{(3q)^{r-1}}{1-3q}
$$
when $3q<1$. For depth at most two, the graph has degree at most two, replacing the right side by $4|A|q^{r-1}/(1-q)$. In both cases use the trivial bound 2 at smaller distances. Empty supports or a zero-depth circuit give zero error. These estimates are uniform in the conditioning set and need no average over gates.

For sampling draw a single prior flag history. In the first regime $3(1-p)<1$. Component exploration is dominated after its first generation by a branching process with offspring $\mathrm{Bin}(3,1-p)$, since new vertices require fresh intact wires. The root has at most four trials. A component of size at least $k$ requires at least $k-1$ successes in at most $4+3(k-2)$ independent trials for $k\ge2$, giving an exponential tail. In the second regime use at most $2+(k-2)$ trials. By a union bound over at most $nd$ vertices, aborting on components larger than $O_p(\log(nd/\delta))$ costs at most $\delta$ in total variation. Simulate the components independently by density matrices and measure their outputs. Each costs exponential time only in component size. With efficiently approximable gate and noise entries the polynomially many arithmetic operations on logarithmic-size components can use polynomial precision. For example approximate each gate by a unitary to operator error $O(\delta/(nd))$ and each noise probability to the same order, then use the telescoping channel bound and sample the small output tables to total additional error $O(\delta)$. This suffices for inverse-polynomial accuracy.

## Check

The [finite test](check.py) contracts a three-layer circuit exactly up to rounding, conditions on two intermediate **spatial** sites at final readout, enumerates its reset patterns and their posterior pairs, and checks both inequalities. See [output](check_output.txt) and [record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
