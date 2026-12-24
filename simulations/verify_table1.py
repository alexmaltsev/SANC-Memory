from pathlib import Path
import csv
root=Path(__file__).resolve().parent
def data(file):return list(csv.DictReader(open(root/'results'/(file+'.csv'),encoding='utf8')))
si=list(csv.reader(open(root/'Table_1.csv',encoding='utf-8-sig')))
for col,(arch,ext) in enumerate([('minimal',''),('minus3','_minus3'),('full','_full')],1):
 x=data('screen_'+arch)
 ep=[q for q in data('endpoint_checks') if q['arch']==arch]
 ad=[q for q in data('adaptive_controls') if q['arch']==arch]
 u=data('single_controls'+ext)
 def ct(rows,key,n=1):return sum(float(q[key] or 0)>=n for q in rows)
 counts=[len(x),ct(x,'eligible'),ct(x,'eligible')-ct(x,'excluded'),ct(x,'stim_AP'),ct(x,'response'),ct(ep,'post_after250',2),ct(ep,'after1s',2),ct(x,'transient'),ct(ep,'one_AP_each_cycle'),sum(float(q['control_peak_mV'])< -20 for q in ep),ct(ad,'memory'),ct(u,'junction_reset',2),ct(u,'pump_off_post',2)]
 assert counts==[int(r[col]) for r in si[1:]]
 print(arch,counts)
