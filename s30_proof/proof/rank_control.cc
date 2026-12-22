#define main unused_main
#include "sight-rank.cc"
#undef main
void check_rank(bool ok,const char*message){if(!ok)throw runtime_error(message);}
void rank_controls(){
    auto save=mask;mask=bit(30)-1;
    Layer state;
    unsigned seed=781235;
    auto random_bound=[&](int n){
       seed=seed*1664525u+1013904223u;
       return int((seed>>2)%unsigned(n));
    };
    ll cases=0,inside=0;
    for(int rep=0;rep<180;rep++){
      for(int i=0;i<30;i++){
         int x=i/5*D+D/2,y=(i%6)*D+D/2;
         int rx=110000+random_bound(160000),ry=110000+random_bound(160000);
         auto&t=state.storage[i];state.t[i]=&t;
         t.total={x-random_bound(rx),x+random_bound(rx),y-random_bound(ry),y+random_bound(ry)};
      }
      rankcut::Interval test[N][2]{};
      for(int a:{0,1}){
         rankcut::bounds(state,a,test);
         for(int i=0;i<30;i++){
           auto b=state.t[i]->total;int l=lo(b,a),r=hi(b,a);
           auto [u,v]=test[i][a];
           for(int t:{l,r,(l+r)/2,u-1,u,u+1,v-1,v,v+1}){
             if(t<l||t>r)continue;
             int low[30],high[30];
             for(int j=0;j<30;j++){
               low[j]=i==j?t:lo(state.t[j]->total,a);
               high[j]=i==j?t:hi(state.t[j]->total,a);
             }
             sort(low,low+30);sort(high,high+30);
             bool narrow=true;
             for(int h=0;h<30;h+=5)narrow&=high[h+4]-low[h]<=rankcut::W;
             check_rank(narrow==(u<=t&&t<=v),"conditional rank interval");
             inside+=narrow;cases++;
           }
         }
      }
    }
    check_rank(inside>0&&inside<cases,"rank examples");
    cout<<"PASS "<<cases<<" rank interval checks against full sorting, "<<inside<<" narrow\n";
    mask=save;
}

int main(){rank_controls();}
