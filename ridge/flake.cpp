// Gravner-Griffeath 2D snow crystal (Physica D 2008), hex domain radius R, vapour held at rho on the rim.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
using namespace std;
typedef unsigned long long U;
struct Rng{U s;U n(){s+=0x9e3779b97f4a7c15ULL;U z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}double u(){return (n()>>11)*0x1p-53;}};
map<string,double> P={{"R",300},{"T",100000},{"stop",200},{"rho",.65},{"beta",1.6},{"alpha",.2},{"theta",.0245},{"kappa",.1},{"mu",.015},{"gamma",.00005},{"sigma",0},{"seed",1},{"quant",1},{"bumpat",0},{"bump",0},{"grad",0},{"weather",0},{"spell",400},{"every",0},{"once",0},{"pulse",0},{"only",0},{"mixa",0},{"mixb",0},{"from",0},{"to",0},{"day",0},{"hcells",0},{"feat",0}};
int main(int c,char**v){
 string out,hf;for(int i=1;i<c;i++){string a=v[i];size_t e=a.find('=');string k=a.substr(0,e);if(k=="out")out=a.substr(e+1);else if(k=="hf")hf=a.substr(e+1);else{if(!P.count(k)){fprintf(stderr,"bad %s\n",k.c_str());return 1;}P[k]=atof(a.c_str()+e+1);}}
 int R=P["R"],W=2*R+3,N=W*W,o=(R+1)*W+R+1; double rho=P["rho"],be=P["beta"],al=P["alpha"],th=P["theta"],ka=P["kappa"],mu=P["mu"],ga=P["gamma"],si=P["sigma"];bool q=P["quant"];
 int D[6]={W,W+1,1,-W,-W-1,-1};            // six directions in turning order; index = (i)*W + j
 vector<double>d(N,rho),d2(N,rho),b(N,0),m(N,0);vector<char>a(N,0),in(N,0);vector<int>born(N,0);vector<int>cells;vector<float>gx(N,0);
 for(int i=-R-1;i<=R+1;i++)for(int j=-R-1;j<=R+1;j++){int h=max(max(abs(i),abs(j)),abs(i-j));int x=o+i*W+j;gx[x]=(i-0.5*j)/R; if(h<R){in[x]=1;cells.push_back(x);}}
 a[o]=1;m[o]=1;d[o]=d2[o]=0;born[o]=1;
 vector<int>bd;vector<char>isb(N,0);for(int k=0;k<6;k++){bd.push_back(o+D[k]);isb[o+D[k]]=1;}
 Rng w{(U)P["weather"]*7919+13},r{(U)P["seed"]*104729+7};double g=P["grad"],amb=rho;int T=P["T"],ev=P["every"],spell=P["spell"];
 auto rim=[&](int x){return amb*(1+g*gx[x]);};
 if(g!=0)for(int x=0;x<N;x++)if(!a[x])d[x]=d2[x]=rim(x);
 auto attach=[&](int x,int t){a[x]=1;m[x]+=b[x];b[x]=0;m[x]+=d[x];d[x]=0;born[x]=t;};
 auto arms=[&](int*L){for(int k=0;k<6;k++){L[k]=0;for(int s=1;s<R;s++)if(a[o+s*D[k]])L[k]=s;}};
 int t;for(t=1;t<=T;t++){
  if(P["weather"]&&t%spell==0&&(!P["once"]||t==spell)){ // a new spell of weather: same for every arm
   double na=0.40+0.35*w.u(),f=na/amb;amb=na;be=1.25+0.9*w.u();ka=0.003*pow(40,w.u());mu=0.01+0.05*w.u(); if(P["only"]>0){int k=P["only"];if(k!=1){f=1;amb=rho;}if(k!=2)be=P["beta"];if(k!=3)ka=P["kappa"];if(k!=4)mu=P["mu"];}
   for(int x=0;x<N;x++)d[x]*=f; if(q)for(int x=0;x<N;x++)d[x]=nearbyint(d[x]*0x1p40)*0x1p-40;}
  if(P["mixa"]>0&&(t==1||t%25==0)){static int cur=0;int L[6];arms(L);int mx=*max_element(L,L+6);int want=(mx>=P["from"]&&mx<P["to"])?P["mixb"]:P["mixa"];if(want!=cur){cur=want;Rng z{(U)want*7919+13};double na=0.40+0.35*z.u(),f=na/amb;amb=na;be=1.25+0.9*z.u();ka=0.003*pow(40,z.u());mu=0.01+0.05*z.u();
    for(int x=0;x<N;x++){d[x]*=f;if(q)d[x]=nearbyint(d[x]*0x1p40)*0x1p-40;}if(ev)printf("t=%d tip %d recipe %d rho %.3f beta %.3f kappa %.4f mu %.4f\n",t,mx,want,amb,be,ka,mu);}}
  if(P["day"]>0&&(t==1||t%25==0)){static vector<double>H;static int cur=-1;if(H.empty()){FILE*f=fopen("day.txt","r");double z;while(fscanf(f,"%lf",&z)==1)H.push_back(z);fclose(f);}
    int L[6];arms(L);int h=min((int)H.size()-1,(int)(*max_element(L,L+6)/P["day"]));if(h!=cur){cur=h;double lo=*min_element(H.begin(),H.end()),hi=*max_element(H.begin(),H.end()),u=(H[h]-lo)/(hi-lo); // 0 coldest = calm recipe, 1 warmest = messy recipe
    double na=.707+u*(.668-.707),f=na/amb;amb=na;be=1.944+u*(1.486-1.944);ka=.023+u*(.052-.023);mu=.0514+u*(.0594-.0514);for(int x=0;x<N;x++){d[x]*=f;if(q)d[x]=nearbyint(d[x]*0x1p40)*0x1p-40;}}}
  if(!hf.empty()&&(t==1||t%10==0)){static vector<double>H;static int cur=-1;if(H.empty()){size_t p=0;while(p<hf.size()){size_t n=hf.find(',',p);if(n==string::npos)n=hf.size();H.push_back(atof(hf.substr(p,n-p).c_str()));p=n+1;}}
    int L[6];arms(L);sort(L,L+6);int h=min((int)H.size()-1,(int)((L[2]+L[3])/2/P["hcells"]));if(h!=cur){cur=h;double u=H[h];
    double na=.707+u*(.668-.707),f=na/amb;amb=na;be=1.944+u*(1.486-1.944);ka=.023+u*(.052-.023);mu=.0514+u*(.0594-.0514);for(int x=0;x<N;x++){d[x]*=f;if(q)d[x]=nearbyint(d[x]*0x1p40)*0x1p-40;}}}
  if(P["pulse"]>0&&t%spell==0){double na=rho*(1+((t/spell)&1?-1:1)*P["pulse"]),f=na/amb;amb=na;for(int x=0;x<N;x++){d[x]*=f;if(q)d[x]=nearbyint(d[x]*0x1p40)*0x1p-40;}}
  for(int x:cells)if(!a[x]){double s=d[x]; if(!isb[x])s+=d[x+D[0]]+d[x+D[1]]+d[x+D[2]]+d[x+D[3]]+d[x+D[4]]+d[x+D[5]];
    else for(int k=0;k<6;k++)s+=a[x+D[k]]?d[x]:d[x+D[k]]; s/=7; d2[x]=q?nearbyint(s*0x1p40)*0x1p-40:s;}
  for(int i=-R-1;i<=R+1;i++)for(int j=-R-1;j<=R+1;j++){int x=o+i*W+j;if(!in[x]){d2[x]=rim(x);} else j=max(j,min(R,i+R)-1>j&&i>=-R?min(R,i+R)-1:j);}
  swap(d,d2);
  for(int x:bd){b[x]+=(1-ka)*d[x];m[x]+=ka*d[x];d[x]=0;}
  vector<int>add;for(int x:bd){int n=0;double s=d[x];for(int k=0;k<6;k++){int y=x+D[k];if(a[y])n++;else s+=d[y];}
    if(n>=4||(n==3&&(b[x]>=1||(s<th&&b[x]>=al)))||(n<=2&&b[x]>=be))add.push_back(x);}
  if(!add.empty()){for(int x:add){attach(x,t);}
   vector<int>nb;for(int x:bd)if(!a[x])nb.push_back(x);else isb[x]=0;
   for(int x:add)for(int k=0;k<6;k++){int y=x+D[k];if(!a[y]&&!isb[y]&&in[y]){isb[y]=1;nb.push_back(y);}}bd=nb;}
  for(int x:bd){d[x]+=mu*b[x]+ga*m[x];b[x]*=1-mu;m[x]*=1-ga;if(q)d[x]=nearbyint(d[x]*0x1p40)*0x1p-40;}
  if(si>0)for(int x:cells)if(!a[x])d[x]*=(r.n()>>63)?1+si:1-si;
  if(P["bump"]>0&&t>=P["bumpat"]){int L[6];arms(L);int n=P["bump"];for(int s=1;s<=n;s++){int x=o+(L[0]+s)*D[0];attach(x,t);isb[x]=0;}
   bd.clear();fill(isb.begin(),isb.end(),0);for(int x:cells)if(!a[x])for(int k=0;k<6;k++)if(a[x+D[k]]){isb[x]=1;bd.push_back(x);break;}P["bump"]=0;}
  if(t%50==0){int L[6];arms(L);if(ev&&t%ev==0)printf("%d %d %d %d %d %d %d\n",t,L[0],L[1],L[2],L[3],L[4],L[5]);if(*max_element(L,L+6)>=P["stop"])break;}
 }
 int L[6];arms(L);long cnt=0;for(int x:cells)cnt+=a[x];
 double J[4]={1,0,0,0};for(int rot=1;rot<=3;rot++){long I=0,Un=0;for(int i=-R;i<=R;i++)for(int j=-R;j<=R;j++){if(max(max(abs(i),abs(j)),abs(i-j))>=R)continue;int p=i,u=j;for(int z=0;z<rot;z++){int np=p-u;u=p;p=np;}bool A=a[o+i*W+j],B=a[o+p*W+u];I+=A&&B;Un+=A||B;}J[rot]=(double)I/Un;}
 if(P["feat"]>0){int M=P["feat"];for(int h=1;h<=M;h++){double n=0,k=0,w=0;for(int i=-h;i<=h;i++)for(int j=-h;j<=h;j++)if(max(max(abs(i),abs(j)),abs(i-j))==h){int x=o+i*W+j;n++;if(a[x]){k++;w+=m[x];}}printf("%.5f ",k/n);if(h==M)puts("");}
  for(int h=1;h<=M;h++){double k=0,w=0;for(int i=-h;i<=h;i++)for(int j=-h;j<=h;j++)if(max(max(abs(i),abs(j)),abs(i-j))==h){int x=o+i*W+j;if(a[x]){k++;w+=m[x];}}printf("%.5f ",k?w/k:0);}puts("");}
 if(P["feat"]>0){for(int s=1;s<=(int)P["feat"];s++){double v[6];for(int k=0;k<6;k++)v[k]=m[o+s*D[k]]*a[o+s*D[k]];sort(v,v+6);printf("%.5f ",(v[1]+v[2]+v[3]+v[4])/4);}puts("");}
 printf("END t=%d cells=%ld arms %d %d %d %d %d %d  likeness60=%.4f 120=%.4f 180=%.4f\n",t,cnt,L[0],L[1],L[2],L[3],L[4],L[5],J[1],J[2],J[3]);
 if(!out.empty()){FILE*f=fopen(out.c_str(),"wb");fwrite(&R,4,1,f);for(int i=-R;i<=R;i++)for(int j=-R;j<=R;j++){int x=o+i*W+j;float z=a[x]?(float)m[x]:0;int bn=born[x];fwrite(&z,4,1,f);fwrite(&bn,4,1,f);}fclose(f);}
}
