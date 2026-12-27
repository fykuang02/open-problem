# Research and verification log · H19

Exploratory momentum sums and a two-parameter minimization suggested density cutoffs for an affine contact interval. These floating-point estimates were used to choose trial parameters. The proof fixes rational parameters and encloses the sums by integer arithmetic. The harmonic test was developed separately to quantify how a large first mode forces higher harmonics.

An independent audit replaced the original momentum rule by chord bounds with half-angle arithmetic and checked the supporting-field substitutions. The optional source and stored-trial checks in [AUDIT.md](AUDIT.md) passed. The H13 Lean build and full H3 modular strip contraction were not repeated as part of this submission. The unconditional result applies to momenta tending to zero.

In a clean directory containing only the scripts, the output of `python -I -B -S check_all.py` agreed with `python -I -B -S -O check_all.py` after newline normalization. See [check_output.txt](check_output.txt).

The [timestamped excerpts](trace/session.jsonl) and [manifest](trace/manifest.json) are a partial record of the research, including intermediate fragments. The proof and programs in this directory supersede those fragments. User messages, private material and unrelated work are excluded. The work used OpenAI Codex with GPT-6 and parallel agents.
