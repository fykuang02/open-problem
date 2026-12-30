# H9 · File guide and reproduction

## Checks without sampling

Run from h9vmc, with the included sibling audit folders. The recorded environment used Python 3.14.0, NumPy 2.4.3, Numba 0.67.0 and SciPy 1.17.1. Only NumPy is needed for the first and third commands. The second imports the optimizer. None of these commands draws Markov chains.

~~~console
python -IB tables.py
python -IB ../h9methodaudit/protocol.py ablation0 ablation1 pure0 pure1
python -IB ../h9methodaudit/compact.py
~~~

* [tables.py](tables.py) uses [per-chain summaries](results/checkpoints.npz) to recompute the energies, direct and support variances, far correlations, representative structure factors and errors of all 72 checkpoints. It also compares [the combined CSV](results/endpoints.csv) to the original summaries. Each array key is group followed by a double underscore and the state. Rows correspond to chains. Columns in order are mean energy per site, mean square of the per-site local energy, mean shifted two-hop estimator divided by 256, raw far correlation, site-resolved Wick pseudovalue, uniform pair weight, longitudinal spin at (7,8), charge at (2,0), total spin at (7,8), charge at (4,0), and translation-averaged Wick pseudovalue. The Hamiltonian shift is −0.7 times 256.
* [Protocol audit](../h9methodaudit/protocol.py) uses the saved histories in training/ and unmixed/ and the pre-validation manifests. [Compact audit](../h9methodaudit/compact.py) checks the [replication](resolution/summary.json) against individual CSV means and the [joint analysis](JOINT.md) against the 12 per-chain NPZ tables in results/joint/. The [final review](../h9methodaudit/FINAL.md) lists which additional checks require full records.
* For all statistical contrasts see [fixed](results/fixed.json), [matched 0](results/matched0.json), [matched 1](results/matched1.json), [field deletions 0](results/factorial0.json), [field deletions 1](results/factorial1.json), [unmixed 0](results/pure0.json) and [unmixed 1](results/pure1.json). Each contrast includes the signed endpoint coefficients. Per-state CSVs of the same names give selected observables and diagnostics. The factorial tables repeat the reference branches. Never count those twice. In those tables variance means support variance. The physical estimator is in each group's square/summary.json and in variance_H of the combined CSV.

## Full rerun

Start in a fresh scratch copy containing only the Python files from h9vmc. The sampler skips completed chains and training histories. To reuse the supplied checkpoints, copy training/, unmixed/ and the six manifest.json files as well, and skip the two training commands. Do not mix a new training trajectory with validation draws from another run. The portable copies remove only the original date, run queue, RAM and Windows priority checks. Set BLAS and Numba thread counts to one before running. Numerical trajectories can depend on libraries, hardware and scheduling.

Set HUANG9_DATA to the **data** directory of [Xiao Huang's pinned release](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/tree/2d6afec7f3c32e5ffb707a2100e87682354dc603/data). Use unmodified bytes from that revision for the files models/model_16x16_L{1,2}_{Stripe,dBCS,Coex}.txt and weights/w_L{1,2}_{Stripe,dBCS,Coex}.txt. The [input reader in the audit](../vmcaudit/support.py) contains and checks all twelve Git blob identifiers. No third-party data, raw chain files or external programs are bundled. Input attribution and initialization details are in [the sampler review](../vmcaudit/README.md).

The following reproduction sequence includes all stages. The training loop in quotes is one command. Use a clean directory with enough space for the raw trajectories and matrices.

~~~console
python -B test_small.py
python -B check_joint.py
python -B sample.py 0
python -B sample.py 1
python -B check_squared.py
python -B analyze.py
python -B resolution.py
python -B resolve_analysis.py
python -B -c "from relax import train,HOME,MODES; [train(b,a,r,HOME/'training') for r in (0,1) for a in ('uniform','release') for b in MODES]"
python -B validate_relax.py
python -B intervention.py
python -B pure.py train 0 1
python -B pure.py test 0 1
python -B contrasts.py fixed 0 1 a0 a1 pure0 pure1
python -B squared.py frozen test0 test1 ablation0 ablation1
python -B square_analysis.py frozen test0 test1 ablation0 ablation1
python -B pure.py square 0 1
python -B joint.py test0 test1 pure0 pure1
python -IB tables.py --reduce
~~~

For independent audits with regenerated records use a clean copy of the whole sibling folder layout, or point H9_SAMPLER at the new output directory. See [the initial audit](../vmcaudit/README.md), [second audit](../h9methodaudit/README.md) and [final audit](../h9methodaudit/FINAL.md). The supplied compact tables support arithmetic verification without full resampling. They do not independently certify the sampler, equilibration or the physics of the trial states.
