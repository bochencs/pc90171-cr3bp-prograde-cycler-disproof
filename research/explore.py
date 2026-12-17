from breadth import *
from diagnose import diagnostics,phys
def test(idx,n=24,sub=18,cap=.012):
 r=next(t for t in np.loadtxt('roots.txt') if t[0]==idx)
 z,o=point(r,n,sub)
 print(o.bc)
 states=[]
 for j,s,b,u,res,it in o.march(z,1,cap,1500):
  F,M=o.ev(b,True)
  x=phys(.5,o.path)
  xx=x[:,0]
  ind=np.where((xx[:-1]>0)&(xx[1:]<=0))[0]
  y,v=x[ind[0],1],x[ind[0],3]
  N=len(x)//2
  if j%4==0 or j and v*last<=0:
   print(j,*['%.7g'%t for t in (s,b[-2],u[-2],b[-1],o.P,symmetry(b),*b[n*2:n*2+4],*b[:4],*b[-6:-2],len(ind),np.linalg.svd(M[:-1],compute_uv=False)[-1],diagnostics(o,b)[0])])
  states.append(b)
  last=v
 np.save(f'e{idx}',states)
if __name__=='__main__':test(int(sys.argv[1]))
