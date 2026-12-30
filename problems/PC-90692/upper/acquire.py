"""Read only the pinned numerical text payload of Liu #13389."""
from pathlib import Path
import hashlib,urllib.request
root=Path(__file__).resolve().parent
dest=root/'cert8_626_401.txt.xz'
source='https://raw.githubusercontent.com/theodoretliu/ising-3d-upper-bound/75124e66e3569183441daa9021b497d4439df027/submission/cert8_626_401.txt.xz'
if not dest.exists():
    with urllib.request.urlopen(source,timeout=60)as r:payload=r.read(26_000_000)
else:payload=dest.read_bytes()
if len(payload)!=25687964 or hashlib.sha256(payload).hexdigest()!='766ffe3b5d2ac30e8d4d1649fd568d3ba2de49b55f0e5c5b72b1b4d09897639b':raise ArithmeticError('payload mismatch')
if not dest.exists():dest.write_bytes(payload)
print('verified compressed payload',len(payload))
