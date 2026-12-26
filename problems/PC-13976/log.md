# PC-13976 research record

Compared #7587 and the regularity and remixing results. Used their interval concentration but replaced variance control by a pointwise stationary pattern estimate and a legal-order surgery. Checked that postponed last sleeps cannot have subsequent arrivals and that destination stacks can be restored uniquely. The microscopic check keeps the visit mask rather than inferring visits from occupancy changes. The power exponent itself remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
