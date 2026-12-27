# PC-4354 H17 · How far can coexistence extend from half filling?

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [H17](https://openrsi.foundation/openrsi-physics/hubbard-2d/H17/) in the [2D Hubbard collection](https://openrsi.foundation/openrsi-physics/hubbard-2d/). The sign of the coexistence endpoint remains open in this argument.

## Main result

Set $t=1$. On even square tori with nearest-neighbor hopping and zero flux, fix the total electron number and minimize over spin. Take volume to infinity at **fixed finite** $U$ and fixed net hole density $d$. Write $e(d)$ for the energy per site after adding $Ud/2$ to the ordinary energy. Let $d_*$ be the largest $r\ge0$ for which $e$ is affine on $[0,r]$. This includes the possibility $d_*=0$.

We prove $d_*<1/8$ for every $U\ge12220$. Other examples are $d_*<1/2$ for $U\ge68$ and $d_*<1/4$ for $U\ge825$. The bound $d_*=O((\log U)/\sqrt U)$ takes large $U$ **after** the thermodynamic limit. There is no extrapolation to $U=8$.

At $U\ge12220$ and fixed $0<\delta<1/8$, the chord through zero and one eighth lies above $e(\delta)$ by more than
$$
 a(\delta)=\frac{1}{2000000}\min\{\delta,\tfrac{2}{29}(1/8-\delta)\}.
$$
Write $V=L^2$ and let the net hole count satisfy $h/V\to\delta$. In every state spectrally supported within $a(\delta)V$ of the fixed-count minimum, the probability that some translate of an axis-aligned square of side nearest $\sqrt{8h}$ contains at least $(1-\epsilon)h$ net holes is at most $4V\exp(-cL^3)$ for suitable $c,\epsilon>0$ and sufficiently large $L$. This includes every ground state. Coexistence at a lower hole-rich density is still possible. The estimate is pointwise in $\delta$.

## Reading order

1. [Conventions and thermodynamic limit](CRITERION.md) gives the model, convexity, and the rectangle lower bound. These suffice for the main argument.
2. [Endpoint proof](ENDPOINT.md) compares motion of empty and doubly occupied sites with a hard-core hopping problem. A polarized trial and a lower bound at half filling eliminate the unknown intercept. See (E1) for the general inequality, the table for all 15 bounds, and (E8) for the explicit chord gap.
3. [Charge measurement](FIXED.md) converts that gap into a bound on a whole spectral subspace. It also constructs states attaining a prescribed contrast up to subextensive energy errors.

## Additional tests for a positive endpoint

[Pressure criterion](PRESSURE.md) bounds the charge on arbitrary sets by the grand energy cost and the number of boundary bonds. [Integer tests](INTEGER.md) give an equivalence at rational $U,r$ using an unbounded sequence of open squares at the same parameters. The improved trials use the [induced-region estimate](EXCESS.md).

At $U=1024$ and candidate $r=1/64$ we give explicit integer product witnesses on all sides divisible by eight through 560. A second argument proves existence of witnesses on every integer side through 868. The latter uses an unknown half-filled energy in the witness definition. The checker verifies the inequalities giving existence. It does not construct an 868-by-868 many-body matrix. No finite list proves $d_*>0$.

## Reproduction

From this directory run the following with Python 3.10 or later, using only the standard library.

~~~sh
python -I -B -S verify_all.py
~~~

Compare with [check_output.txt](check_output.txt). [check_endpoint.py](check_endpoint.py) uses integer fractions and includes a rational enclosure of $\pi$. [check_kernel.py](check_kernel.py) tests the link recurrence. [check_pressure.py](check_pressure.py) checks the boundary counts, polynomial identities and witness estimates. The analytic inequalities and the thermodynamic limit require mathematical review. See the [work log](log.md) and [selected research events](trace/session.jsonl) with [manifest](trace/manifest.json).

## Relation to previous work

[Goel’s preprint](https://github.com/david44hello/paper_hubbard-model-phase-separation-from-zero-doping/blob/f9bb806dab733fc60dcda32fc591174e9c293ae1/paper/hubbard_model_undoped_and_hole_rich_v1.tex#L116-L123) reports positivity at sufficiently large fixed $U$ and a sharper large-$U$ asymptotic for the endpoint. Our results provide explicit finite thresholds independently of those claims. The preprint is cited for comparison. We make no claim here about the validity of its full proof.

The supplementary region estimate uses the marked-path method from [H16, #9152](https://github.com/OpenRSI-Foundation/physics-commons/issues/9152), building on [Xinyi Bai, #6406](https://github.com/OpenRSI-Foundation/physics-commons/issues/6406). The half-filling comparison uses the spin-reflection method of [E. H. Lieb](https://pubmed.ncbi.nlm.nih.gov/10039602/). We give the matrix argument and use no numerical box estimate from H16.
