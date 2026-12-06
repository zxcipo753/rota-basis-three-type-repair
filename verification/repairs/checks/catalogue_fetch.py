"""Stream the reference catalogue, authenticate it, and save only two rank slices."""
import hashlib
import json
import os
import sys
import urllib.request

url="https://zenodo.org/api/records/6825419/files/matroids09_rankLine/content"
expected="66777481824f5426a1469bafde130c82"

def fetch(directory):
    h=hashlib.md5()
    counts={8:0,9:0}
    os.makedirs(directory,exist_ok=True)
    paths={n:os.path.join(directory,f"rank{12-n}_on{n}.txt") for n in counts}
    with urllib.request.urlopen(url,timeout=50) as response,open(paths[8],"wb") as e,open(paths[9],"wb") as f:
        for i,raw in enumerate(response):
            h.update(raw);line=raw.rstrip()
            if len(line)==256 and line[-1:]==b"4":
                e.write(line+b"\n");counts[8]+=1
            elif len(line)==512 and line[-1:]==b"3":
                f.write(line+b"\n");counts[9]+=1
    assert h.hexdigest()==expected and i+1==385370
    return dict(url=url,md5=h.hexdigest(),catalogue_lines=i+1,filtered_counts=counts)

if __name__=="__main__":print(json.dumps(fetch(sys.argv[1]),indent=2))
