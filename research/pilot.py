from trace import *
from pathlib import Path
m52=np.loadtxt('../boxes.txt')[1]
def get(k,n):
 w,t,s,y,c,m=m52
 if k==52:return Curve(m,(5,2),n,.113),np.array([w,c,t,s,y])
 return Curve(n=n),seed
def run(k,n,d,h):
 a,z=get(k,n)
 out=open(f'pilot{k}_{n}_{d}.txt','w')
 last=0
 for i,(p,u,s) in enumerate(a.march(z,d,h,6000,metric="z")):
  f=a.eval(p)
  print(i,s,*p,u[1],2*f[6],norm(f[:4]),*a.side(p,0)[:4],*a.side(p,1)[:4],file=out)
  if i%100==0 or last*u[1]<0:print(k,n,d,i,s,p,u[1],2*f[6],flush=True)
  if i>20 and norm(z-p)<h and d*u[1]>0:break
  last=u[1]
 print("END",k,n,d,i,s,p,u[1],norm(z-p),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]),.05)
