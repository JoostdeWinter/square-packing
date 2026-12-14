// A two-way cut is used to infer constraints common to both halves.
// No precision gap. Any true realization belongs to at least one half.
#include "joint_routines.hpp"
struct Pivot{
    I quality;
    int which,axis;
    I mid;
};
Pivot choose(const Engine& e,const vector<int>& ids, const set<pair<int,int>>& used){
    Pivot best{-1,0,0,0};
    for(int id:ids){
        if(used.count({id,2}))continue;
        int n=0,pos=0;
        for(int k=0;k<e.B;k++) if(!e.init[k][id].empty()){
            n++;if(k<27)pos++;
        }
        if(n<2)continue;
        int cut=27;
        if(4*min(pos,n-pos)<n){
            int left=0;
            for(int k=0;k<e.B;k++)if(!e.init[k][id].empty()&&++left==n/2){cut=k+1;break;}
        }
        if(n>best.quality)best=Pivot{n,id,2,cut};
    }
    return best;
}
bool halfstep(Engine& e,const vector<int>& ids,const Pivot& p,I sign){
    for(int k=0;k<e.B;k++){
        if((k>=p.mid)==(sign==1))e.init[k][p.which].clear();
    }
    int w=0,t=0;
    return !e.run(ids,13,w,t)&&edges(e,ids);
}
void unite(Engine& e,const Engine& f,const vector<int>& ids){
    for(int i:ids){
        P common=e.seed[i];
        if(e.seed[i].size()>=3 && f.seed[i].size()>=3){
            auto a=facets(e.seed[i]),b=facets(f.seed[i]);
            a.insert(a.end(),b.begin(),b.end());
            common=safe(a,e.U);
        }else common.clear();
        // Keep only points known on both branches. The caller restores the parent's anchors.
        e.seed[i]=move(common);
        for(int k=0;k<e.B;k++)e.init[k][i]=convex_union(e.init[k][i],f.init[k][i]);
    }
}
int main(int argc,char**argv){
    if(argc!=4)throw runtime_error("marks state out");
    vector<int> ids(20);iota(ids.begin(),ids.end(),0);
    Engine e(argv[1]);read_pose(e,ids,argv[2]);
    set<pair<int,int>> used;
    for(int round=0;round<14;round++){
        Pivot p=choose(e,ids,used);
        if(p.quality<2)break;
        used.insert({p.which,p.axis});
        Engine a=e,b=e;
        bool first=halfstep(a,ids,p,1);
        bool last=halfstep(b,ids,p,-1);
        cout<<p.which<<","<<p.axis<<","<<p.mid<<","<<first<<last<<" ";
        if(!first&&!last){cout<<"CLOSED"<<endl;return 0;}
        if(first&&last){
            unite(a,b,ids);
            for(int i:ids)a.seed[i]=convex_union(a.seed[i],e.seed[i]);
        }
        e=first?move(a):move(b);
        int who=0,t=0;
        if(!edges(e,ids)||e.run(ids,5,who,t)){
            cout<<"CLOSED"<<endl;return 0;
        }
    }
    save_state(e,ids,argv[3]);cout<<"OPEN"<<endl;
    return 0;
}
