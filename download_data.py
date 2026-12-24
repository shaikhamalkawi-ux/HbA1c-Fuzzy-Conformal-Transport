"""Fetch immutable public-use NHANES transport files, record source hashes."""
from pathlib import Path
import urllib.request, hashlib, json
from concurrent.futures import ThreadPoolExecutor
CYCLES={'2013-14':('2013','H'),'2015-16':('2015','I'),'2017-18':('2017','J'),'2021-23':('2021','L')}
COMPONENTS=['DEMO','BMX','GLU','GHB','TRIGLY']
def download(cache):
    cache=Path(cache);cache.mkdir(parents=True,exist_ok=True)
    def do(task):
        cycle,year,suffix,part=task
        file=f'{part}_{suffix}.xpt'; url=f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}'
        path=cache/file
        if not path.exists():
            with urllib.request.urlopen(url,timeout=60) as r: data=r.read()
            if not data.startswith(b'HEADER RECORD'): raise ValueError(f'Not an XPORT file: {url}')
            path.write_bytes(data)
        data=path.read_bytes()
        if not data.startswith(b'HEADER RECORD'): raise ValueError(f'Invalid cached XPORT: {path}')
        return dict(cycle=cycle,file=file,url=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    tasks=[(cycle,*spec,part) for cycle,spec in CYCLES.items() for part in COMPONENTS]+[('2017-18','2017','J','FASTQX')]
    with ThreadPoolExecutor(max_workers=6) as ex: return list(ex.map(do,tasks))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cache',default='cache');p.add_argument('--manifest',default='source_manifest.json');a=p.parse_args()
    Path(a.manifest).write_text(json.dumps(download(a.cache),indent=2)+'\n')
