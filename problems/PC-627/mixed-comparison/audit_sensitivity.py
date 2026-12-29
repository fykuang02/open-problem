"""In-memory Taylor sensitivity controls for the prescribed cylinder."""
from collections import Counter
from pathlib import Path

src = Path(__file__).with_name("check_rectangles.py")
code = src.read_text(encoding="utf-8")
code = code.replace("app = D(0)", "app = base = mirror = D(0)")
begin = code.index('                for degree in (')
end = code.index('\n',begin)
code = code[:begin]+'                for degree in (6,18,36,80,300):'+code[end:]
code = code.replace("app += value*partial", """app += value*partial
                        base += value
                        mirror += value*(-h*slope).exp()""")
code = code.replace("counts += 1", """counts += 1
                    for label,val in (("actual",app), ("zero",0), ("constant",base), ("reversed",mirror)):
                        failure[label,degree]+=abs(val-dec(result)) > 2*D(2)**(-degree)""")
code = code.replace('print("two-spin layers, exact spectral comparisons", counts//4, "Taylor tests", counts)', 'pass')
failure = Counter()
env = {'failure':failure}
exec(code,env)
env['transfer']()
for key in ('actual','zero','constant','reversed'):
    print(key, "rejections at degrees 6/18/36/80 vs 300",
          sum(failure[key,i] for i in (6,18,36,80)), failure[key,300])
if failure['zero',300] != 21 or failure['constant',300]!=18 or failure['reversed',300]!=18:
    raise ValueError('unexpected sensitivity')
