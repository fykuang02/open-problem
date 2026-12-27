# Research and verification log · H16

The original flat-link argument used real frames separately on the small boxes at $U/t\ge12$. The extension down to 11.996 also needs the old neighbors and their incident edges when testing insertions. A radius-two enlargement of the inserted site or pair suffices. The proof conjugates the full charge-projected local form before any spin reduction.

We checked the particle-hole signs on all two-site columns, a noncommuting set of links on a flat torus, all translates of four rectangle shapes and the rational insertion slack. We use the original 2,799 real-box certificates by unitary equivalence. They were not recomputed for this supplement.

In a clean directory containing only the scripts, the output of `python -I -B -S verify_flat.py` agreed with `python -I -B -S -O verify_flat.py` after newline normalization. See [check_output.txt](check_output.txt).

The [timestamped excerpts](trace/session.jsonl) and [manifest](trace/manifest.json) are a partial record of the research, including intermediate fragments. The proof and programs in this directory supersede those fragments. User messages, private material and unrelated work are excluded. The work used OpenAI Codex with GPT-6 and parallel agents.
