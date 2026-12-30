"""Offline checks for the new bounds, using the signed residual summary."""
from fractions import Fraction as Q
import runpy

import geometry
import spectrum
import upper

if not __debug__:
    raise RuntimeError("Enable assertions")

spectrum.check()
geometry.check()
assert upper.group("0145") == 3223
assert upper.group("0145|0145@0,0,0,0") == -1
assert upper.group("0145|0145@0,0,2,0") == 1612
lo = runpy.run_path(str(upper.HERE / "lower.py"))["U"]
hi = upper.verify((upper.HERE / "residual.txt").read_text("ascii"))
assert hi == Q(199079030917080347339230398184934969, 302242468829840785091723982339348800)
assert lo == Q(477543, 10**6) and hi < upper.TARGET
width = upper.TARGET - lo
assert width == Q(181131, 10**6)
print("Outward enclosure:", lo, upper.TARGET, "width:", width)
print("Checks passed. The requested width 1/1000 remains open.")
