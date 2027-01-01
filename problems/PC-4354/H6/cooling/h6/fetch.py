"""Read-only fetch of the public pinned checker and data used here. No code execution."""
from pathlib import Path
import hashlib,json,time
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
repo='xiaohuang-6/pc-4354-h6-l5-dressed-0245'
commit='a9416299d5095362c8142459847914a8b165cf0d'
def get(url):
    for i in range(4):
        try:
            return urlopen(Request(url,headers={'User-Agent':'PC-4354-H6-research'}),timeout=55).read()
        except OSError:
            if i==3: raise
            time.sleep(1.5+i)
def fetch(entry):
    name=entry['path']
    dest=root/'upstream'/name
    assert (root/'upstream') in dest.resolve().parents
    if dest.is_file(): data=dest.read_bytes()
    else:data=get(f'https://raw.githubusercontent.com/{repo}/{commit}/{name}')
    assert len(data)==entry['size'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==entry['sha']
    if not dest.is_file():
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(data)
    print(name,len(data),flush=True)
if __name__=='__main__':
    tree=root/'tree.json'
    if not tree.exists(): tree.write_bytes(get(f'https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1'))
    doc=json.loads(tree.read_bytes())
    assert doc['sha']==commit
    items=[e for e in doc['tree'] if e['type']=='blob' and (e['path'].startswith('cert/') or e['path'] in ('LICENSE','log.md','proof.md','check_output.txt','check_dressed.py','check_field.py','angular.py'))]
    items.sort(key=lambda e: e['path'].endswith('.npz'))
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch,items))
