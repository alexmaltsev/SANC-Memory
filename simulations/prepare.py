"""Prepare fixed paired inputs. The archived source is read only."""
from pathlib import Path
import re,os,json,hashlib,numpy as np
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
S=Path('source/vectorAdd.cu').read_bytes()
H=hashlib.sha256(S).hexdigest()
assert H=='ebf5eecbe837872e9f4c1d4ab1068f4672f952ff4e31a171c2bbc06d45bd68b2'
for folder in ['checks','results','runs']:(ROOT/folder).mkdir(exist_ok=True)
s=S.decode('latin1')
slots=[m[1] for m in re.findall(r'idx \+ \((\d+) \* num_cells\)\] = (\w+);',s[:5700])]
assert len(slots)==33
x0=np.array([float(re.search(r'\bdouble\s+'+name+r'\s*=\s*([-0-9.eE+]+);',s).group(1)) for name in slots[:30]]+[.37,0.,0.])
assert slots[5]=='fCQ' and slots[9:11]==['Ca_jsr','Ca_nsr'] and slots[30:]==['gCal','Pup','ACH']
