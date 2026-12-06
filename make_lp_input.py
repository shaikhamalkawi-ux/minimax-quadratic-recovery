"""Construct a source-only archive for the unchanged LP verifier; no historical reports."""
import hashlib,json,sys,zipfile
from pathlib import Path
root=Path(__file__).resolve().parent
record=json.loads((root/'LP_INPUT_MEMBER_HASHES.json').read_text())
with zipfile.ZipFile(sys.argv[1], 'w', compression=zipfile.ZIP_DEFLATED) as z:
    for n,h in record['members'].items():
        b=(root/n).read_bytes(); assert hashlib.sha256(b).hexdigest()==h,n
        z.writestr(n,b)
    z.writestr('SHA256SUMS',''.join(f'{h}  {n}\n' for n,h in record['members'].items()))
