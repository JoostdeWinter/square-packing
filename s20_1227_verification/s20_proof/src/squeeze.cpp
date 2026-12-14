// Sweep the orientation intervals of a single tile, deleting only infeasible choices.
#include "joint_routines.hpp"
vector<int> members;
long long trials=0;
bool reduce_domains(Engine& a,int limit){
    int w=0,t=0;
    ++trials;
    return !a.run(members,limit,w,t)&&edges(a,members);
}
int loadsize(const Engine& e,int i){
    int size=0;for(auto& cell:e.init)size+=!cell[i].empty();
    return size;
}
int charts(const Engine& e){
    int n=0;for(int i:members)n+=loadsize(e,i);return n;
}
bool narrow(const Engine& e){
    for(auto& row:e.rows){
        if(row.gi!=64)throw runtime_error("coarse grid needed");
        if(row.ki<3||row.ki>=58)continue;
        for(int i:members)if(!e.init[row.ki][i].empty())return false;
    }
    return true;
}
bool attempt(Engine& e,int tile,const vector<int>& bins,int limit){
    auto f=e;
    for(int k=0;k<64;++k)if(find(bins.begin(),bins.end(),k)==bins.end())f.init[k][tile].clear();
    if(!reduce_domains(f,limit)) {
        for(int k:bins)e.init[k][tile].clear();
        return false;
    }
    for(int k:bins)e.init[k][tile]=move(f.init[k][tile]);
    return true;
}
int main(int argc,char**argv){
    if(argc!=5)throw runtime_error("marks state out cycles");
    members.resize(20);iota(members.begin(),members.end(),0);
    Engine e(argv[1]);read_pose(e,members,argv[2]);
    int cycles=stoi(argv[4]);
    cout<<charts(e);
    for(int r=0;r<cycles;r++){
        vector<pair<int,int>> keys;
        for(int i:members)keys.emplace_back(-loadsize(e,i),i);
        sort(keys.begin(),keys.end());
        for(auto [unused,i]:keys){
            int before=loadsize(e,i);
            for(int sign:{1,-1}){
                vector<int> bins;
                if(sign==1){for(int k=26;k>=3;--k)if(!e.init[k][i].empty())bins.push_back(k);}
                else{for(int k=27;k<=57;++k)if(!e.init[k][i].empty())bins.push_back(k);}
                if(bins.empty())continue;
                int count=bins.size();
                if(r==1)count=(count+1)/2;
                if(r==2)count=(count+2)/3;
                if(r>=3)count=min(2,count);
                bins.resize(count);
                attempt(e,i,bins,r==0?13:18);
                if(!loadsize(e,i)){cout<<" "<<trials<<" EMPTY\n";return 0;}
            }
            if(loadsize(e,i)<before&&!reduce_domains(e,10)){cout<<" "<<trials<<" EMPTY\n";return 0;}
            if(narrow(e)){cout<<" "<<trials<<" SLOPE\n";return 0;}
        }
        if(!simultaneous(e,members)||!cluster_filter(e,members)||!reduce_domains(e,14)){
            cout<<" "<<trials<<" EMPTY\n";return 0;
        }
        cout<<" "<<charts(e);
    }
    if(narrow(e)){cout<<" "<<trials<<" SLOPE\n";return 0;}
    save_state(e,members,argv[3]);cout<<" "<<trials<<" OPEN\n";
    return 0;
}
