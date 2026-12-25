"""Pinned public Lean inputs. No network access unless --fetch is specified."""
import argparse
import hashlib
from pathlib import Path
from urllib.request import Request, urlopen

COMMIT='a1992a2d6795ab26172d34e8d69c8484cf523824'
URL=f'https://raw.githubusercontent.com/OpenRSI-Foundation/hubbard-2d-lean/{COMMIT}/'
FOLDERS={'H03':'H03-pair-ceiling','H13':'H13-energy-upper'}
DIGESTS={
'H03-Hubbard.lean':'0413e26dee9f4804c685f6953a9340219409b5d3a61eff9d46d1adc8643707ed',
'H03-Solution.lean':'1edd45384a08b644ace04a24ccd00ae6be0d0f4752c2f99a5eedcd0d5cf62aa6',
'H13-Hubbard.lean':'b14dababd5e7f62069bbe8711559d9d256a7e1aa8a630e9247ce24b5145ded5c',
'H13-Solution.lean':'9df70067f9775c80de09a65389bf88755dddb395a3fb3ba50ee218b16a80a3fa'}
ROOT=Path(__file__).resolve().parent
DEFAULT=ROOT/'upstream'
def need(ok,why):
    if not ok:raise ArithmeticError(why)

def public_files(folder=DEFAULT,fetch=False):
    out={}
    for name,digest in DIGESTS.items():
        f=folder/name
        if f.is_file():data=f.read_bytes()
        elif fetch:
            block,file=name.split('-')
            addr=URL+FOLDERS[block]+'/'+file
            print('Fetching',addr,flush=True)
            with urlopen(Request(addr,headers={'User-Agent':'H3-integer-replay'}),timeout=160) as r:
                data=r.read(10_000_000)
        else:raise FileNotFoundError(f'{f} missing. See README.md for bootstrap.')
        need(hashlib.sha256(data).hexdigest()==digest, 'digest mismatch in '+name)
        if not f.exists():
            folder.mkdir(parents=True,exist_ok=True)
            with f.open('xb') as w:w.write(data)
        out[name]=data.decode('utf-8').splitlines()
    need(out['H03-Hubbard.lean'][6:144]==out['H13-Hubbard.lean'][8:146],'model mismatch')
    print('Verified four SHA-256 digests and identical model declarations.')
    return out
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--fetch',action='store_true')
    a.add_argument('directory',nargs='?',type=Path,default=DEFAULT)
    opt=a.parse_args()
    public_files(opt.directory,opt.fetch)
