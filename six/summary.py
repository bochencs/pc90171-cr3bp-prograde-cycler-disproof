import sys
from pathlib import Path
a=[line.split() for line in Path(sys.argv[1]).read_text().splitlines()]
if [int(r[0]) for r in a]!=list(range(20972,43021)) or any(len(r)!=9 for r in a):raise ArithmeticError('coverage')
print(len(a),'panels OK')
for j in (1,2,7):print('max column',j+1,max(float(r[j]) for r in a))
for r in a:
 if float(r[3])<=0<=float(r[4]):print('possible D zero',' '.join(r))
