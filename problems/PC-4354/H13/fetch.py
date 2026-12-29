"""Optional download of the pinned #7031 input to a new file."""
from hashlib import sha256
from pathlib import Path
import sys
from urllib.request import urlopen

sys.path.insert(0,str(Path(__file__).resolve().parent))
from canonical import SOURCE

URL = ('https://raw.githubusercontent.com/wjw12/hubbard-2d-certificates/'
       'c6812cb9dd83b0c5e3c5d40c1b7a9d349813a23e/'
       'H13-energy-bounds/strips/w4_m2000.npz')


def fetch(path):
    if path.exists():
        if sha256(path.read_bytes()).hexdigest()!=SOURCE:
            raise ValueError("existing file has different contents")
    else:
        with urlopen(URL,timeout=180) as stream:
            data = stream.read(25860977)
        if len(data)!=25860976 or sha256(data).hexdigest()!=SOURCE:
            raise ValueError("download does not match the pinned strip file")
        with path.open("xb") as output:
            output.write(data)
    print("verified",path,SOURCE)


if __name__=="__main__":
    fetch(Path(sys.argv[1]) if len(sys.argv)>1 else Path("w4_m2000.npz"))
