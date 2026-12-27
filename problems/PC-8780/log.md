# PC-8780 research notes

27 December 2026 UTC. Edited log.

* 20:12–20:14. Read [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008780/), status and issue search. Consulted [Grover and Fisher](https://arxiv.org/abs/1307.2288), the [nonintegrable study](https://arxiv.org/abs/1606.05650), [Hubbard analysis](https://arxiv.org/abs/1611.02075), [disorder-free dynamics](https://arxiv.org/abs/1705.09143) and [thermalization survey](https://arxiv.org/abs/1805.01616).
* 20:17–20:18. Compared the mean conditional-entropy bound in [Ben-Zion et al.](https://arxiv.org/pdf/1912.01027), [new ladder results](https://arxiv.org/abs/2602.19586) and [fixed-charge entropies](https://arxiv.org/abs/1708.08453). A rank bound using the largest Schmidt coefficient required extra assumptions. Grouping the low-entropy outcomes before using the dimension bound removes that requirement.
* 20:18–20:20. Derived the charge-count obstruction and constructed a sharp family by pairing left and right basis labels across species. Ran the [standard-library checks](check.py) and recorded [the output](check_output.txt). No Hamiltonian realization or eigenstate test is assumed.

## Final local check

27 December 2026, 20:30–20:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. The work remains subject to independent review.
