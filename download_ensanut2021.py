"""Retrieve six official ENSANUT 2021 files from INSP and verify pinned bytes."""
import argparse, hashlib, json, urllib.parse, urllib.request
from pathlib import Path
def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',default='cache_ensanut2021');a=p.parse_args()
    cache=Path(a.cache);cache.mkdir(parents=True,exist_ok=True)
    ms=json.loads((Path(__file__).parent/'official_manifest_r04.json').read_text())
    for m in ms:
        if m['year']!=2021:continue
        target=cache/m['filename']
        if target.exists():raw=target.read_bytes()
        else:
            req=urllib.request.Request(m['portal'],data=urllib.parse.urlencode({m['post_field']:''}).encode(),headers={'Referer':m['portal'],'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req,timeout=90) as r:raw=r.read()
        if len(raw)!=m['bytes'] or hashlib.sha256(raw).hexdigest()!=m['sha256']:raise ValueError('Source changed: '+m['filename'])
        if not target.exists():target.write_bytes(raw)
        print(m['filename'],'verified')
if __name__=='__main__':main()
