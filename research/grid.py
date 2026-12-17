from itertools import product
from concurrent.futures import ThreadPoolExecutor
import subprocess
ms=[.001,.005,.01215,.025,.038,.05,.075,.1,.15,.2,.25,.3,.35,.39,.4,.42,.445614,.46,.48,.49,.495,.5]
vs=[2.8,2.95,3.05,3.15,3.25,3.35,3.45,3.55,3.6,3.65,3.7,3.75,3.8,3.85,3.9,3.94,3.97]+[-j-d for j in (1,2,3) for d in (.05,.005,.0005,.00005)]
def go(pair):return subprocess.check_output(['./survey',*map(str,pair),'1400' if pair[0]!=.5 else '4000']).decode()
if __name__=='__main__':
 with ThreadPoolExecutor(26) as e:
  for a in e.map(go,product(ms,vs)):print(a,end='',flush=True)
