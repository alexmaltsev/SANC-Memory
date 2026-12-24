"""Render the released plots from the numerical source data. No simulation required."""
from pathlib import Path
import os,subprocess,sys
root=Path(__file__).resolve().parent
os.chdir(root)
os.environ.setdefault('SANC_FIGURE_DIR',str(root/'figures_rebuilt'))
out=Path(os.environ['SANC_FIGURE_DIR']);out.mkdir(parents=True,exist_ok=True)
cases=[('switch_figure','Figure_8'),('common_figure','Figure_10'),('paired_figure','Figure_11')]
for script,fig in cases:
 if len(sys.argv)>1 and fig not in sys.argv[1:]:continue
 print('Drawing',fig,flush=True)
 subprocess.run([sys.executable,'-B',script+'.py'],check=True)
 for ext in ['png','tif','svg']:
  assert (out/(fig+'.'+ext)).stat().st_size>1500
print('Output in',out)
