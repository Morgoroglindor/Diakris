"""Download Bruker's Baf2Sql library (reads Bruker .d folders with an analysis.baf) into vendor/baf2sql.

The DLL (Baf2Sql 2.9, Authenticode-signed by Bruker Daltonik GmbH) is taken from the pyBaf2Sql project
(https://github.com/gtluu/pyBaf2Sql, Apache-2.0) at a fixed commit and checked against its SHA-256, with its readme and
licence files. BUILD_INSTALLER.bat runs this; run it by hand to open Bruker .d files from source:
    python tools\\fetch_baf2sql.py
"""
import hashlib
import os
import sys
import urllib.request

COMMIT = 'b9fdcca8e78693245af304a8561f5abf8e18e95c'
BASE = f'https://raw.githubusercontent.com/gtluu/pyBaf2Sql/{COMMIT}/'
FILES = {'Baf2Sql/baf2sql_c.dll': 'e916692e005e295ada0dc751064bc100216082e9fe6fa5c6c32e24986c161f73',
         'README.txt': None, 'THIRD-PARTY-LICENSE-README.txt': None, 'LICENSE': None}
if sys.platform.startswith('linux'):                    # Bruker's Linux build (no macOS build exists); pinned by the commit
    FILES = {'Baf2Sql/libbaf2sql_c.so': None, 'README.txt': None, 'THIRD-PARTY-LICENSE-README.txt': None, 'LICENSE': None}
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'vendor', 'baf2sql')


def main():
    os.makedirs(OUT, exist_ok=True)
    for src, sha in FILES.items():
        dst = os.path.join(OUT, os.path.basename(src))
        if sha and os.path.isfile(dst) and hashlib.sha256(open(dst, 'rb').read()).hexdigest() == sha:
            continue
        if not sha and os.path.isfile(dst):
            continue
        print(f'downloading {src} ...')
        data = urllib.request.urlopen(BASE + src, timeout=120).read()
        if sha and hashlib.sha256(data).hexdigest() != sha:
            sys.exit(f'{src}: checksum mismatch, not saved')
        with open(dst, 'wb') as fh:
            fh.write(data)
    print(f'Baf2Sql ready in {OUT}')


if __name__ == '__main__':
    main()
