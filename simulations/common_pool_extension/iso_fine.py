from iso_scan import *
if __name__=='__main__':
 ls=[(i/10,j,200) for i in range(11) for j in [0,5,10]]
 with ThreadPoolExecutor(4) as pool:write(D/'iso_fine.csv',list(pool.map(simple,ls)))
