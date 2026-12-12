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
        P v;
        for(int k=0;k<e.B;k++)merge_vertices(v,e.init[k][id]);
        auto box=bbox(v);
        for(int axis:{0,1}){
            if(used.count({id,axis}))continue;
            I lo=axis?box.b:box.l,hi=axis?box.t:box.r;
            I mid=(lo+hi)/2;
            if(mid<=lo||mid>=hi)continue;
            I rank=(hi-lo)*(min(mid,e.U-mid)+1400000)/1000000;
            if(rank>best.quality)best=Pivot{rank,id,axis,mid};
        }
    }
    return best;
}
bool halfstep(Engine& e,const vector<int>& ids,const Pivot& p,I sign){
    for(auto& bin:e.init){
        HP h{p.axis?0:sign,p.axis?sign:0,sign*p.mid};
        bin[p.which]=keep(bin[p.which],h);
    }
    int w=0,t=0;
    return !e.run(ids,9,w,t)&&edges(e,ids);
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
    for(int round=0;round<12;round++){
        Pivot p=choose(e,ids,used);
        if(p.quality<50000)break;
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
