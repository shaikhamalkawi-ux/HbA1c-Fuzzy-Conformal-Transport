"""Fetch official inputs using R05/R04 manifests; refuse changed bytes."""
import argparse, hashlib,json,time,urllib.request,urllib.parse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).parent
def retrieve(cache,items,post=False):
    cache=Path(cache);cache.mkdir(parents=True,exist_ok=True)
    def one(m):
        n=m.get('filename',m.get('file'));p=cache/n
        if not p.exists():
            url=m['portal'] if post else m['url']
            req=urllib.request.Request(url,data=urllib.parse.urlencode({m['post_field']:''}).encode() if post else None,headers={'User-Agent':'Mozilla/5.0','Referer':url})
            for i in range(3):
                try:
                    with urllib.request.urlopen(req,timeout=120) as r:b=r.read()
                    if len(b)!=m['bytes'] or hashlib.sha256(b).hexdigest()!=m['sha256']:raise ValueError('source changed: '+n)
                    p.write_bytes(b);break
                except Exception:
                    if i==2:raise
                    time.sleep(2**i)
        b=p.read_bytes()
        if len(b)!=m['bytes'] or hashlib.sha256(b).hexdigest()!=m['sha256']:raise ValueError('source changed: '+n)
        return n
    with ThreadPoolExecutor(max_workers=4) as pool:
        for n in pool.map(one,items):print(n,'verified')
def main():
    p=argparse.ArgumentParser();p.add_argument('--root',default='cache_r05');a=p.parse_args();r=Path(a.root)
    read=lambda n:json.loads((ROOT/n).read_text())
    retrieve(r/'nhanesJ',[v for v in read('source_manifest.json') if v['cycle']=='2017-18'])
    retrieve(r/'nhanesL',read('nhanesL_manifest_r05.json'))
    retrieve(r/'ensanut2018',read('official_manifest_r05.json'),True)
    retrieve(r/'ensanut2020',read('official_manifest.json'),True)
    retrieve(r/'ensanut2021',[v for v in read('official_manifest_r04.json') if v['year']==2021],True)
if __name__=='__main__':main()
