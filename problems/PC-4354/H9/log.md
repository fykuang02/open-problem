# H9 · Work log and verification

## Scope

We used the [H9 target](https://openrsi.foundation/openrsi-physics/hubbard-2d/H9/) to fix one periodic square, particle counts and common effort within each comparison. The initial conditions are named after their intended orders. Identify the final states through the measured correlations.

1. We compared three projected Gaussian starts and saved orbital checkpoints before and after releasing the orbital directions. We also continued with the restricted directions and varied one Schmidt phase at the last checkpoint. The [first certificate](h9gaussian/CERTIFICATE.md) uses frozen orbitals. The [independent calculation](h9audit/AUDIT.md) uses full Gram matrices and transfers the inequalities to the original saved orbitals.
2. For the correlated comparisons we used [Xiao Huang's H2 release](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337) as external input. We checked the archived states, compared matched continuations, separated spin and scalar fields and repeated the controls with [unmixed initial matrices](h9vmc/PURE.md). These simulations have their own training and validation draws. They reuse no published chain observations.
3. We computed pair and density diagnostics and checked the variance by [applying the Hamiltonian twice](h9vmc/SQUARED.md), including intermediate nodes. The [sampler review](vmcaudit/README.md) and [protocol audit](h9methodaudit/FINAL.md) document the coverage and training restarts.
4. We expanded a preliminary discrepancy into a [first-sweep audit](h9close/README.md) for all 480 unmixed validation chains. Integer bounds settle the 38 recorded disagreements on fixed inputs. We retained all chains and [tested the effect of deletions](h9close/SENSITIVITY.md). A finite warm-up still leaves possible bias. No result here establishes an ordering of the exact phases.

The [selected trace](trace/session.jsonl) preserves original timestamps in UTC. It omits user messages, private paths, unrelated work and parallel sessions. Some earlier entries describe preliminary findings. The final audit controls the reported counts.

## Repeat the ten checks

Use a scratch copy with the original folder layout. The [recorded output](check_output.txt) follows the order below. Use Python 3.14 with the [documented packages and external data directory](h9vmc/REPLAY.md). Set HUANG9_DATA to the pinned data directory for the last two checks. Use one BLAS and Numba thread. No new Markov chains are needed.

~~~sh
cd h9gaussian
python -B certify.py
cd ../h9audit
python -IB exact.py > replay.txt
python -B checkpoint.py replay.txt
cd ../h9vmc
python -IB tables.py
cd ../h9methodaudit
python -IB protocol.py ablation0 ablation1 pure0 pure1
python -IB compact.py
cd ../h9close
python -IB audit_counts.py
python -IB sensitivity.py
python -IB support_after.py
python -IB certify.py
~~~

Use a shell that writes plain UTF-8 for the redirection. The full Gram check produces the input for the transfer step. The protocol and summary checks use the saved histories and chain summaries. They cannot certify the unrecorded decisions or convergence. For regeneration use the [projected-state instructions](h9gaussian/README.md), the [sampling guide](h9vmc/REPLAY.md) and the [decision replay](h9close/README.md). The archive excludes raw production chains and third-party model and weight files. It includes the preliminary configurations needed to check the disputed decisions.
