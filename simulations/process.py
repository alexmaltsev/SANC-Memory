"""Post-processing for matched calcium loads and later stimulation. Times in ms."""
from prepare import *
import csv
def write(p,rows):
 if not rows:return
 with open(p,'w',newline='',encoding='utf8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def dump(p,data):Path(p).write_text(json.dumps(data,default=lambda x:x.item(),indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
