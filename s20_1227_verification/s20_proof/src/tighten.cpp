#include "surface.hpp"
int main(int argc,char**argv){
    if(argc!=7)throw runtime_error("marks state out moves multiplier passes");
    vector<int> ids(20);iota(ids.begin(),ids.end(),0);
    Engine e(argv[1]);read_pose(e,ids,argv[2]);
    Movement m(argv[4],e.U);
    // In local_frame, only the list of active labels is used when all owners are unknown.
    Choices c(m,m,ids,ids,e.U);
    int f=stoi(argv[5]),passes=stoi(argv[6]);
    cout<<active_count(e,ids)<<" ";
    if(!wall_bound(e,ids)){cout<<"WALL EMPTY\n";return 0;}
    fine(e,ids,f,64*f);
    for(int j=0;j<passes;j++){
        if(!contract(e,ids,14)||!local_frame(e,c,vector<int>(4,-2),3)||
            !cluster_filter(e,ids)||!contract(e,ids,10)){
            cout<<j<<" EMPTY\n";return 0;
        }
        if(small(e,ids)){cout<<j<<" SLOPE\n";return 0;}
    }
    rebin(e,ids,f);cout<<active_count(e,ids)<<" ";
    save_state(e,ids,argv[3]);cout<<"OPEN\n";
    return 0;
}
