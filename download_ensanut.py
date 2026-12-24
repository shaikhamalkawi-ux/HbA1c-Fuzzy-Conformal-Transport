"""Retrieve official files via INSP's published form; fail closed on changed bytes."""
import argparse, hashlib, json, urllib.parse, urllib.request
from pathlib import Path
def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',default='cache_ensanut');a=p.parse_args()
    cache=Path(a.cache);cache.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((Path(__file__).parent/'official_manifest.json').read_text())
    for m in manifest:
        target=cache/m['filename']
        if not target.exists():
            req=urllib.request.Request(m['portal'],data=urllib.parse.urlencode({m['post_field']:''}).encode(),headers={'Referer':m['portal'],'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req,timeout=90) as r: raw=r.read()
        else: raw=target.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=m['sha256'] or len(raw)!=m['bytes']:
            raise ValueError(f"Source bytes changed: {target.name}; audit new release before use.")
        if not target.exists(): target.write_bytes(raw)
        print(target.name,len(raw),'verified')
if __name__=='__main__':main()
