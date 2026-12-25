"""Retrieve or verify the published Wang v5 checker and data.

This helper never imports the downloaded files. By default it only inspects
the local copy. Pass --fetch explicitly to download any missing files.
"""
import argparse
import hashlib
from pathlib import Path
import urllib.request

SOURCE = ('https://raw.githubusercontent.com/wjw12/hubbard-2d-certificates/'
          'a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/')
ROOT = Path(__file__).resolve().parent / 'public'
FILES = {
    "angular.py": "0cb99f4807689ac529e55a19daf16e032fe1d2e61419025a1062c65818756886",
    "cert/a/k_0.25_0.319_-1_0.25.npz": "fdc00442404742e8508262992fad1c10ea6b9ba6eaac49eaf2df554ec73a563c",
    "cert/a/k_0.25_0.319_0.25_0.75.npz": "39b7dcfc8fb86290d222255dabfbe2ec7b13d7667ba810231b780bdaf726c8ae",
    "cert/a/k_0.25_0.319_0.75_1.25.npz": "ea6f628779ce73216e9547a71dcf924f3d9c5950225354463d62846d21369ff7",
    "cert/a/k_0.25_0.319_1.25_1.75.npz": "55c50452db9aea7b1a7c2f1794e36fb679e769306a583f11f63798e2a39abff8",
    "cert/a/k_0.25_0.319_1.75_2.25.npz": "9300010688e65eb99335f2c7a207d57ce328252e9baf5f48f467d2e69e0fb6a7",
    "cert/a/k_0.25_0.319_2.25_3.npz": "7f1ebb8ecea6d08878cf8ad52740cf0b88b8478921d8af30124dc72a66309b3e",
    "cert/a/k_0.25_0.319_3_4.npz": "48f2aa26d954640c2ff30c10a228b20222c6536f4b7c26afe3546a9ae2b282f5",
    "cert/a/ops.json": "0491ba2de80ce34c4e476995454bc6605bd1ec4fe45ec331b6a442d557050474",
    "cert/b/k_0.25_0.319_-99_-1.npz": "bf0275b98fa14b9d9916f6525c2ea7ccb553c75e613cf97463a1064298e8497e",
    "cert/b/ops.json": "00ef3031cf0857b687b9a24d7e931d38bca71a888ea08e61b83889e71e2f3609",
    "check_dressed.py": "c95491b5a13487aa162a3a76ac2d665f74c4408b3440979dfcd9dcaaa9de5fa6"
}

def verify(fetch=False):
    for name, expected in FILES.items():
        dst = ROOT / name
        if dst.exists():
            data = dst.read_bytes()
        elif fetch:
            with urllib.request.urlopen(SOURCE + name, timeout=100) as stream:
                data = stream.read(3000000)
        else:
            raise FileNotFoundError('Missing input ' + name + '. See README.md.')
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError('SHA-256 mismatch for ' + name)
        if not dst.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open('xb') as out:
                out.write(data)
    actual = {p.relative_to(ROOT).as_posix() for p in ROOT.glob('cert/*/k_*.npz')}
    if actual != {path for path in FILES if path.endswith('.npz')}:
        raise ValueError('Unexpected certificate set')
    print('Verified all 12 Wang v5 inputs by SHA-256.')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch', action='store_true', help='download missing inputs')
    verify(parser.parse_args().fetch)
