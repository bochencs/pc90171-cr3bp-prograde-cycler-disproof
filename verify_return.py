"""Additional fixed-C return check. Run with python3 -IB verify_return.py."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_collision import (inputs,ball,init,integrate,wide_run,require,inside,
    mul,sub,neg,add,div,times,I,lower,upper)
def event(G,i,j,k,time_index):
    # Zero of coordinate i; retain coordinates j,k. Event velocity is negative.
    def coord(t):
        return tuple(add(G[t][s],div(mul(G[t][time_index],G[i][s]),neg(G[i][time_index]))) for s in (1,4))
    return coord(j),coord(k)
def det(a,b):
    return sub(mul(a[0],b[1]),mul(a[1],b[0]))
def main():
    row=inputs()[1]
    u=list(map(ball,row))
    x,m,C,t=init(False,u[5],u[:4],u[4],False)
    mid=integrate(False,x,m,C,t,False,1000,42,end=500)
    L,R=wide_run(row,mid,sections=True)
    x,y=event(L,0,1,3,2)
    z,w=event(R,1,0,2,3)
    dl,dr,b,c=det(x,y),det(z,w),det(x,z),det(w,y)
    for key,d in zip(('det L','det R','b numerator','c numerator'),(dl,dr,b,c)):
        print(key,'display only',lower(d)/I,upper(d)/I)
    D=mul(dl,dr)
    tr=add(ball(2),div(times(mul(b,c),-4),neg(D)))
    print('trace display only',lower(tr)/I,upper(tr)/I)
    require(inside(tr,'-80000','-50000'))
    print('RETURN CHECK PASSED')
if __name__=='__main__':main()
