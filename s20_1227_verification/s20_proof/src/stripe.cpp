// If five tiles all have unit chords on one transverse line the board is too short.
// Hence among any five chord intervals two must be separated.
// Joint operations, without the command-line front end.
#include "joint_routines.hpp"
struct Gap{int axis=0;array<int,5> g{};long long cost=LLONG_MAX;};
struct Ranges{
    I l[2][20],r[2][20];vector<I> radius;
    Ranges(Engine& e,const vector<int>& ids){
        for(const auto& row:e.rows)radius.push_back(one_chord_radius(row,e.D));
        for(int a:{0,1})for(int i:ids){
            l[a][i]=0;r[a][i]=e.U;
            for(int k=0;k<e.B;k++)if(!e.init[k][i].empty()){
                auto b=bbox(e.init[k][i]);
                l[a][i]=max(l[a][i],(a?b.t:b.r)-radius[k]);
                r[a][i]=min(r[a][i],(a?b.b:b.l)+radius[k]);
            }
        }
    }
    Gap best(const vector<int>& ids, const Engine& e){
        Gap best;
        for(int a:{0,1})for(I pos=halfunit;pos<e.U;pos+=micron){
            vector<int> pool;
            for(int i:ids)for(int k:{0,e.B-1}){
                if(e.init[k][i].empty())continue;
                auto b=bbox(e.init[k][i]);
                if((a?b.b:b.l)<=pos && pos<=(a?b.t:b.r)){pool.push_back(i);break;}
            }
            if(pool.size()<5)continue;
            Gap g;g.axis=a;g.cost=0;copy_n(pool.begin(),5,g.g.begin());
            for(int i:g.g)for(int j:g.g)if(i!=j && l[a][i]>r[a][j]){
                I d=l[a][i]-r[a][j];
                g.cost+=200000+d+d*d/50000;
            }
            if(g.cost<best.cost)best=g;
        }
        return best;
    }
    bool impose(Engine& e,int a,int i,int j){
        if(l[a][i]<=r[a][j])return false;
        for(int b:{i,j}){
            bool ok=false;
            for(int k=0;k<e.B;k++){
                P& v=e.init[k][b];if(v.empty())continue;
                I t=b==i?-1:1;
                HP cutline{a?0:t,a?t:0,(b==i?-r[a][j]:l[a][i])-radius[k]};
                v=keep(v,cutline);ok|=!v.empty();
            }
            if(!ok)return false;
        }
        return true;
    }
};
int main(int argc,char**argv){
    if(argc!=4)throw runtime_error("marks state outdir");
    vector<int> ids(20);iota(ids.begin(),ids.end(),0);
    Engine e(argv[1]);read_pose(e,ids,argv[2]);
    Ranges range(e,ids);Gap g=range.best(ids,e);int tested=0,pending=0;if(g.cost==LLONG_MAX)g.g={0,1,2,3,4};
    cout<<g.axis;
    for(int i:g.g)cout<<" "<<i;
    cout<<" "<<g.cost<<endl;
    if(g.cost==LLONG_MAX){cout<<"PASS_THROUGH"<<endl;return 0;}
    for(int i:g.g)for(int j:g.g)if(i!=j){
        if(range.l[g.axis][i]<=range.r[g.axis][j])continue;
        Engine f=e;
        if(!range.impose(f,g.axis,i,j))continue;
        ++tested;
        bool alive=true;
        for(int rep=0;rep<2;rep++){
            int who=0,t=0;
            if(f.run(ids,13,who,t)||!edges(f,ids)||!simultaneous(f,ids)){alive=false;break;}
        }
        if(!alive)continue;
        ++pending;
        save_state(f,ids,string(argv[3])+"/"+to_string(i)+"_"+to_string(j));
    }
    cout<<"GAPS "<<tested<<" "<<pending<<endl;
    return 0;
}
