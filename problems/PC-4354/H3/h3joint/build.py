"""Rebuild the integer costs from an unpacked #7079 H03 directory."""
from pathlib import Path
import sys,json,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent))
from costs import costs,check,read

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main(directory,out=None):
    src=Path(directory)
    check(digest(src/'inputs.json')=='4968d82e0602e1ae1bbfcf93837ccb82e9d7895e989efd11baa29abcd1cf244d')
    check(digest(src/'lines.json')=='8ab2cbb2e6c0280c51532e68d5f240b93cc594602b7d9c6918bc42845a912f47')
    obj=json.loads((src/'inputs.json').read_bytes())
    lines=json.loads((src/'lines.json').read_bytes())
    check(len(obj['families'])==len(lines['families'])==5)
    names=[]
    for fam,g in zip(obj['families'],lines['families']):
        check(len(fam['ends'])-1==len(fam['middles'])==len(g))
        names+=fam['ends']+fam['middles']
    check(len(names)==len(set(names))==19)
    result={}
    for name in names:
        path=src/name
        check(path.parent.resolve()==(src/'cert').resolve() and path.suffix=='.npz')
        cap=costs(path)
        result[name]=[digest(path),*cap]
        if out:
            print(name,*cap,flush=True)
        else:
            print(name,'checked',flush=True)
    if out:Path(out).write_text(json.dumps(result,indent=1)+'\n',encoding='ascii')
    else:
        check(result==json.loads(Path(__file__).with_name('costs.json').read_bytes()))
        print('All 19 integer reconstructions matched.')

if __name__=='__main__':main(*sys.argv[1:])
