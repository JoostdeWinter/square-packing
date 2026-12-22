
#include "groups.h"
int main(int c,char**v){int part=atoi(v[1]),of=atoi(v[2]);string w;int idx=0,done=0,lev[4]={},hi=0,sp=0,un=0;auto t0=clock();
 int n;while(cin>>w>>n){Prob p;for(int y=0;y<6;y++)for(int x=0;x<6;x++){int r=w[y]-'0',q=w.find(char('0'+x));if(x!=r){p.cell.push_back(y*6+x);p.dir[y*6+x][0]=x<r?1:-1;p.dir[y*6+x][1]=y<q?1:-1;}}
  for(int i=0,a,b,m;i<n;i++){cin>>a>>b>>m;p.mask[{a,b}]=1<<m;}int m;cin>>m;for(int i=0,a,b;i<m;i++){cin>>a>>b;p.rec[a]=b;}cin>>m;for(int i=0,a,b;i<m;i++){cin>>a>>b;p.sl[a]=b;}
  if(idx++%of!=part)continue;done++;Tab T;bool ok=false;struct L{int n;D pw;};L ls[3]={{26,2.},{48,2.},{88,2.}};
  for(int l=0;l<3&&!ok;l++){setbins(ls[l].n,ls[l].pw);prep();ok=!init(p,T)||closes(p,T);if(ok)lev[l]++;}
  if(!ok){lev[3]++;auto high=[&](const Prob&q,const Tab&S){for(int c:q.cell)for(int s:{1,-1}){Tab U=S;U.t[c].clear();for(auto&z:S.t[c])if(z.s==s&&bins[z.k].q.h>1./9)U.t[c].push_back(z);if(U.t[c].empty())continue;hi++;if(!closes(q,U,40,false))return false;}return true;};
   ok=high(p,T);if(!ok)for(int a:p.cell){for(int d:{1,-1}){int x=a%6+1,y=a/6+d;if(ok||x>5||y<0||y>5||!p.dir[y*6+x][0]||p.mask.count({a,y*6+x}))continue;bool all=true;for(int m:{1,2}){Prob q=p;q.mask[{a,y*6+x}]=m;Tab U=T;if(!closes(q,U)&&!high(q,U)){all=false;break;}}if(all){ok=true;sp++;}}if(ok)break;}
   printf("hard %s masks",w.c_str());for(auto&m:p.mask)printf(" %d",m.second-1);printf(" -> %s\n",ok?"closed":"OPEN");fflush(stdout);}
  un+=!ok;}
 printf("part %d: %d cases, closed at 26/48/88 bins %d %d %d, needing trials %d, high-slope trials %d, splits %d, OPEN %d, cpu %.0f s\n",part,done,lev[0],lev[1],lev[2],lev[3],hi,sp,un,double(clock()-t0)/CLOCKS_PER_SEC);}
