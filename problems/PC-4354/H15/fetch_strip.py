"""Optional retrieval of Jiewen Wang's integer MPS tensor data for H15.
Run with --fetch or supply source.npz manually from the cited revision.
No external executable code is fetched. The pinned SHA-256 is checked first.
"""
from pathlib import Path
from urllib.request import Request, urlopen
import hashlib
import sys

ROOT=Path(__file__).resolve().parent
URL=('https://raw.githubusercontent.com/wjw12/hubbard-2d-certificates/'
     'e58b8c471eb6e72095ffb4347e4a41e1d5254143/'
     'H13-energy-bounds/upper/x324_C600_int.npz')
SHA='35f19ed177f2c44cbe21c47e81b0d25dc371d05c65f2ba64d00a35dbb2af7266'
SIZE=7541407

def get(name,URL,SHA,SIZE):
    dst=ROOT/name
    if dst.exists():
        b=dst.read_bytes()
    elif sys.argv[1:]==['--fetch']:
        with urlopen(Request(URL,headers={'User-Agent':'H15-integer-trial'}),timeout=180) as stream:
            b=stream.read(SIZE+1)
    else:
        raise SystemExit('Missing '+name+'. Run python -IB fetch_strip.py --fetch\n'+URL)
    if len(b)!=SIZE or hashlib.sha256(b).hexdigest()!=SHA:
        raise ValueError('Unexpected '+name)
    if not dst.exists():
        with dst.open('xb') as f:
            f.write(b)
    print('PASS Wang strip input',name,SIZE,SHA)

def main():
    get('source.npz',URL,SHA,SIZE)
    get('strip16x4_n3-4.npz',URL.replace('upper/x324_C600_int.npz','density/strip16x4_n3-4.npz'),
        '073065e4fbbc8778f7c2a3a43f68763392807d4db84fdc4f06c1989ae6a74842',1502063)

if __name__=='__main__':
    main()
