# PC-13628 research record

I located the problem in [Biskup's Chapter 4 literature remarks](https://arxiv.org/pdf/math-ph/0610025). The qualitative relation between magnetization continuity and FK uniqueness is background. I sought quantitative bounds valid even for two different parameters. A merger-count budget retains more information than counting all changed edges. I subtracted a positive density of cycle closures and checked that all resampling schedules preserve the marginals. In the attachment estimate only the success event depends on the chosen ray. Making the scan itself adaptive could invalidate the argument. The proof needs neither a slab theorem for general cluster weight nor a presumed tail rate. Removing all supercritical jumps remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
