static int stepno;
static bool critical;
void check(bool x,const char*m){if(!x)throw runtime_error(m);}
void geometry(Taylor<B>& b,const X<B>& tail,I D,I h){
 if(D.hi()<0)return;
 double m=sqrt(max(0.,D.hi()))*inc+tiny;
 I W(0,m);
 // keep both signs, even near a zero of D
 for(int part=0;part<4;part++){
  int k=4*stepno+part;
  I dt=h*I((part+.5)/4.,.125);
  iX x;
  for(int j=0;j<12;j++)x[j]=tail[j].g[0];
  for(int l=K-1;l>=0;l--)for(int j=0;j<6;j++){
   auto& t=b.list(j)->v[l];
   x[j]=x[j]*dt+t.a.g[0];
   x[j+6]=x[j+6]*dt+t.b.g[0];
  }
  for(auto c:x)check(c.mag()<64,"finite");
  for(int j=0;j<6;j++)x[j]=x[j]+x[j+6]*W;
  auto nz=[](I t){return abs(t.x)>t.r;};
  auto pos=[](I t){return t.x>t.r;};
  auto neg=[](I t){return t.x< -t.r;};
  auto a=x[0],s=x[1],c=x[2],r=x[3],p=x[4],q=x[5];
  check(pos(a)&&(a*c).mag()<2.1,"range");
  check(nz(s)||nz(r),"collision");
  check(nz(r)||nz(p),"outer-sym");
  check(k<960?(nz(s)||nz(q)):(neg(p)&&neg(r)&&neg(c)),"inner-sym");
  if(critical){ // test geometry at W=0, at upper crossing
   s=x[1]-x[7]*W;c=x[2]-x[8]*W;r=x[3]-x[9]*W;p=x[4]-x[10]*W;q=x[5]-x[11]*W;
   check(k<64?pos(q)&&pos(r):neg(c),"neck");
   check(k<460?pos(s):k<540?neg(p):k<735?neg(s):k<815?pos(p):k<960?pos(s):neg(p),"S count");
   check(k<235?pos(r):k<285?pos(q)&&pos(s)&&neg(c):k<555?neg(r):k<625?neg(q)&&neg(s)&&neg(c):k<827?pos(r):k<895?pos(q)&&pos(s)&&neg(c):neg(r),"R count");
  }
 }
}
