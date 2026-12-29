"""Read only the files in chen.json, with SHA-256 checks, from disk or in memory."""
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen
from urllib.error import URLError
from http.client import IncompleteRead
import numpy as np
from harmonic import require


HERE = Path(__file__).resolve().parent
OUT = HERE / 'results'
PIN = 'f9f5918aa3d8dc020b1c73bb06a6fd82951e9cef'
URL = 'https://raw.githubusercontent.com/ChenAo-Phys/NeuralHubbard/'+PIN+'/'
FILES = json.loads((HERE/'chen.json').read_bytes())


def read(k,folder=None):
    digest = FILES[k]
    if folder:
        buf = (Path(folder)/k).read_bytes()
    else:
        for i in range(4):
            try:
                with urlopen(URL+k,timeout=60) as f:
                    buf=f.read()
                break
            except (URLError,IncompleteRead,TimeoutError,ConnectionError):
                if i==3:
                    raise
    require(hashlib.sha256(buf).hexdigest()==digest,k)
    if k.endswith('.npz'):
        with np.load(io.BytesIO(buf),allow_pickle=False) as f:
            return dict(f)
    return {r['state']: r for r in csv.DictReader(io.StringIO(buf.decode())) if r['state']}


def snapshots(folder):
    for k in FILES:
        if k.startswith('weights/'):
            f=read(k,folder)
            state=k[8:-10]
            L=int(state[5:7])
            require(tuple(f['shape'])==(8192,2*L*L),k)
            o=np.unpackbits(f['bits'],axis=1,bitorder='big').reshape(-1,2,L,L)
            require(o.shape[0]==8192 and np.all(o.sum((2,3))==7*L*L//16), k)
            yield state,o


def table(path,rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/path).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.12g') if isinstance(v,(np.floating,float)) else v
                        for k,v in r.items()})
