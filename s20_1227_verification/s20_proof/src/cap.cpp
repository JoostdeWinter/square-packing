#include "surface.hpp"
int main(int argc,char**argv){
    if(argc!=8)throw runtime_error("marks state out moves multiplier lower upper");
    vector<int> ids(20);iota(ids.begin(),ids.end(),0);
    Engine e(argv[1]);read_pose(e,ids,argv[2]);
    Movement m(argv[4],e.U);Choices c(m,m,ids,ids,e.U);
    int f=stoi(argv[5]),L=stoi(argv[6]),R=stoi(argv[7]),trials=0;
    cout<<active_count(e,ids)<<" ";
    auto step=[&](Engine& a,int n){
        if(!contract(a,ids,14))return false;
        fine(a,ids,f,64*f);
        for(int pass=0;pass<n;pass++){
            if(!contract(a,ids,14)||!local_frame(a,c,vector<int>(4,-2),3)||
               !cluster_filter(a,ids)||!contract(a,ids,10))return false;
        }
        rebin(a,ids,f);return true;
    };
    vector<pair<int,int>> keys;
    for(int i:ids){int n=0;for(int k=L;k<R;k++)n+=!e.init[k][i].empty();keys.emplace_back(-n,i);}
    sort(keys.begin(),keys.end());
    for(auto [unused,i]:keys){
        for(int h:{0,1}){
            int l=h?27:L,r=h?R:27;
            bool live=false;for(int k=l;k<r;k++)live|=!e.init[k][i].empty();
            if(!live)continue;
            ++trials;auto a=e;
            for(int k=0;k<64;k++)if(k<l||k>=r)a.init[k][i].clear();
            if(!step(a,2)){
                for(int k=l;k<r;k++)e.init[k][i].clear();
                if(!contract(e,ids,12)){cout<<trials<<" EMPTY\n";return 0;}
            }else for(int k=l;k<r;k++)e.init[k][i]=move(a.init[k][i]);
        }
    }
    if(!step(e,2)){cout<<trials<<" EMPTY\n";return 0;}
    cout<<trials<<" "<<active_count(e,ids)<<" ";
    save_state(e,ids,argv[3]);cout<<"OPEN\n";
    return 0;
}
