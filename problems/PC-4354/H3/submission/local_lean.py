"""Emit the local Lean 4.36 check of the bridge, assuming only H13's energy conclusion."""
from pathlib import Path
import sys
here=Path(__file__).parent
sys.path.insert(0,str(here.resolve()))
from inputs import public_files,DEFAULT
base=Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT
public_files(base)
dest=here/'leanwork'
dest.mkdir(exist_ok=True)
def load(name):
    return (base/name).read_text(encoding='utf8').splitlines()
def write(name,ls):
    (dest/name).write_text('\n'.join(l for l in ls if l!='import Mathlib.Data.Real.Basic')+'\n',encoding='utf8')
hub=load('H13-Hubbard.lean')
head=hub[:hub.index('/-! ### Charge order -/')]
write('Hubbard.lean',head+['end','end Hubbard'])
h=load('H03-Solution.lean')
g=load('H13-Solution.lean')
write('H3Base.lean',[x.replace('tendsto_finset_sum','tendsto_finsetSum') for x in h[:3646]])
write('Ground.lean',h[:24]+['namespace LocalH3','open Hubbard Matrix','open scoped BigOperators Finset','variable {m : ℕ}']+g[2869:2908]+['end LocalH3'])
write('Bridge.lean',(here/'Bridge.lean').read_text(encoding='utf-8').splitlines())
