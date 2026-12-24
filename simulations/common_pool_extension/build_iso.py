from pathlib import Path
p=Path
s=p('step.h').read_text()
t='dL_infinity = 1 / (1 + exp(-(x[cell_num + Vm_i] + 13.5) / 6));'
assert s.count(t)==1
# Both isoforms share time constants, inactivation and ECa. With identical initial gates,
# their conductance-weighted activation gate obeys the same linear ODE.
s=s.replace(t,t+'\n        dL_infinity=p.frac*dL_infinity+(1.-p.frac)/(1.+exp(-(x[cell_num + Vm_i]+6.6)/6.));')
p('iso.h').write_text(s)
p('iso.cpp').write_text(p('solver.cpp').read_text().replace('freq;','freq,frac;').replace('step.h','iso.h').replace('n*12','n*13'))
p('iso.cmd').write_text(p('compile.cmd').read_text().replace('solver.','iso.'))
p('isotrial.py').write_text(p('trial.py').read_text().split("if __name__")[0].replace('solver.dll','iso.dll').replace('n*12','n*13').replace("def params(r):return settings(r['arch'],float(r['kr']),float(r['ncx']))","def params(r):return np.r_[settings(r['arch'],float(r['kr']),float(r['ncx'])),r.get('frac',1)]"))
