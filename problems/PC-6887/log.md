# PC-6887 research record

2026-12-27. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006887/) and [Lam and Sen](https://arxiv.org/pdf/2511.18861), in particular the distinction between arbitrary deterministic tree balls and cyclic graphs. Checked the scopes of [Kang and Liu](https://arxiv.org/abs/2603.19003) and [Jing, Lam and Sen](https://arxiv.org/abs/2609.39219). No same-question submission was identified in the batch search.

An initial monotonicity idea fails because ancestors can require opposing inequalities on a selected message. The proof instead compares measures at equal candidate scores before imposing the ancestor tests. A union bound excludes paths on which too few scores permit this comparison. The exterior cut handles distributions with no moment bound.

Ran `python -B -I -X utf8 check.py` with rational interpolation and exhaustive deletions. This tests the recursion and mixed-depth cut signs. The probabilistic proof requires a tree ball and a sufficiently large absolutely continuous component with the indicated support.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
