"""Download public source files, verify deposited hashes. Clinical CSV remains local/private."""
import hashlib,json,sys,urllib.request,zipfile
from pathlib import Path
root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
manifest=json.loads(Path(sys.argv[2]).read_text())
for f,v in manifest['epa']['files'].items():
 p=root/f
 if not p.exists():p.write_bytes(urllib.request.urlopen(v['url'],timeout=90).read())
 assert hashlib.sha256(p.read_bytes()).hexdigest()==v['sha256'],f
p=root/'diabhealth.zip'
if not p.exists():p.write_bytes(urllib.request.urlopen(manifest['diabhealth']['archive_url'],timeout=90).read())
with zipfile.ZipFile(p) as z:b=z.read(z.namelist()[0])
assert hashlib.sha256(b).hexdigest()==manifest['diabhealth']['csv_sha256']
print('verified all six EPA files and DiabHealth CSV')
