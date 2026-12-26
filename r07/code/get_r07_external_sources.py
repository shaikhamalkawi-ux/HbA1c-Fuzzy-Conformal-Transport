"""Download R07 external original data from publisher repositories; keep raw data private.
No target model input or output is committed; inspect SHA256 before opening.
"""
import argparse,hashlib,json
from pathlib import Path
from urllib.request import Request,urlopen
def get(url):
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=60) as f:return f.read()
def write_verified(p,b,h):
    if hashlib.sha256(b).hexdigest()!=h:raise ValueError(f'Source fingerprint changed: {p.name}')
    p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
def main(root):
    srcs=json.loads(Path(__file__).with_name('external_source_manifest.json').read_text())
    for s in srcs['eligible']:
        d=root/s['country_cohort'];d.mkdir(parents=True,exist_ok=True)
        b=get(s['download_uri'])
        p=d/s['original_filename'];write_verified(p,b,s['original_sha256'])
        if s['country_cohort']=='Dalian_China':
            import libarchive
            with libarchive.file_reader(str(p)) as ar:
                for entry in ar:
                    if entry.isfile and Path(entry.pathname).name=='S1 Dataset.xls':
                        write_verified(d/'S1 Dataset.xls',b''.join(entry.get_blocks()),s['extracted_xls_sha256']);break
                else: raise ValueError("Expected workbook not found")
        print(s['country_cohort'],p.name,'source SHA-256 verified')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--private-output-dir',type=Path,required=True);main(ap.parse_args().private_output_dir)
