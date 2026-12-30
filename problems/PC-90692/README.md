# N8 · Two bounds on the simple-cubic Ising coupling

[3D Ising N8](https://openrsi.foundation/openrsi-physics/ising-3d/N8/) · [PC-90692](https://openrsi.foundation/openrsi-physics/commons/p/PC-090692/) · Research note, 30 December 2026.

Take the zero-field nearest-neighbour model with spins $\pm1$ and log weight $\beta\sum_{\langle xy\rangle}\sigma_x\sigma_y$ counting each unordered bond once. Define $\beta_c$ by the onset of positive plus-state magnetization. The two arguments below are independent. No measured critical quantities or numerical bootstrap values enter either one.

| Side | Proposed consequence | Dependence |
|---|---|---|
| Lower | $\beta_c>0.218910094901229630680$ | Hübner's odd witness and He's directed shell data. The two tables and signed inequalities used here were independently recomputed. |
| Upper | $\beta_c<0.222694471896671786737$ | **Conditional** on the specified inputs to Liu's reference certificate. The analytic continuation and its costs have a separate verifier. |

The lower endpoint improves the decimal floor proposed in [He #13270](https://github.com/OpenRSI-Foundation/physics-commons/issues/13270) by $2.112590530680\times10^{-9}$. The upper endpoint improves the exact $\frac12\log(626/401)$ of [Liu #13389](https://github.com/OpenRSI-Foundation/physics-commons/issues/13389) by at least $9.2883386\times10^{-14}$ before outward rounding. Both advances are small. These comparisons concern specific submitted bounds and make no claim of a record or of independent validation by the Commons.

## Lower certificate

1. [Independent audit](AUDIT.md) explains the finite-field input. The two sets of 6,456 directed weights agree byte for byte. Both graph replays passed all 3,220 odd residuals. With the original summation order the residual digest also matched.
2. [Signed source](proof.md) proves $\chi(a)\le 2865200+18514547g(a)$. It also gives a weaker lower bound for use as a control.
3. [Finite rank](rank.md) shows that the even congruence space of the 25-site ball has dimension 91 at the coupling used. This is separate from the endpoint proof.
4. [Four-site disagreement and integration](endpoint.md) eliminate the auxiliary second derivatives and cover every real value of the normalized three-site response by exact Bernstein subdivision. This yields the lower endpoint above.

Obtain the three numerical inputs and filenames in [proof.md §4](proof.md) and run these commands from this directory. The files are read as data. The compact check uses Python and NumPy 2. The longer replay in [AUDIT.md](AUDIT.md) also uses Numba.

~~~text
python -I -B verify.py
python -I -B direct.py
python -I -B rank.py
python -I -B endpoint.py
~~~

See [selected output](checks.txt) and [graph replay](ordered.txt). The exact certificate uses only the integer candidate and the declared inputs. The optimizer, floating pilot searches, downloaded numerical files and large intermediate arrays are excluded.

## Upper certificate

The [continuation proof](upper/note.md) keeps the polynomial and orbit coefficients at the reference point. It moves the local inequalities to a specified rational point and charges all changes before bounding the logarithm. [The rational Green-function enclosure](upper/green.md) and [additional diagnostics](upper/replay.md) test parts of the underlying reference data. They do not by themselves establish the analytic statements in the reference paper.

Run in the upper subdirectory with Python and NumPy. The first step retrieves or validates the pinned compressed numerical certificate.

~~~text
python -I -B acquire.py
python -I -B continuation.py
~~~

The [verification record](checks.txt) distinguishes the final lower certificate from the weaker control and separates the upper continuation from the inherited checks.

## Research record

[Work log](log.md) · [Redacted trajectory](trace/README.md) · [Dated excerpts](trace/events.jsonl)
