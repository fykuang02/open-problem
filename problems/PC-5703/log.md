# PC-5703 verification record

Read the ring graph law and soft-cluster definitions in the paper, the official problem and the graphicality criterion. The project status, current contributions and all-state issue search showed no same-number submission. I searched for the role of disconnected fixed-degree components in the long-range Ising model. The argument assumes the specified product law over all simple degree-six graphs.

A Gaussian bond law rules out accidental ties between different bond products but does not remove inversion of an isolated balanced component in a uniform field. I first looked for a regular even component and then checked that the degree constraints permit inserting it in a block with many unexposed vertices. The graph entropy estimate keeps a positive fraction of such blocks. A two-edge switch permits widely separated sites in the same doublet. The high-field estimate tests whether a gap atom alone indicates large connected clusters.

Running `python -I -B -X utf8 check.py` gave exactly two minimizers on both test graphs and nonzero pair couplings of 59 and 20, respectively. All 1201 selected residual lists satisfied the graphical inequalities. See [output](check_output.txt). No project checker is supplied.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
