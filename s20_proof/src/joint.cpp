#include "joint_routines.hpp"
int main(int argc,char**argv){
    if(argc!=4)throw runtime_error("marks state out");
    vector<int> ids(20);iota(ids.begin(),ids.end(),0);
    Engine e(argv[1]);read_pose(e,ids,argv[2]);
    for(int times=1;times<=5;++times){
        if(!edges(e,ids)){cout<<"CLOSED wall "<<times<<endl;return 0;}
        if(!simultaneous(e,ids)){cout<<"CLOSED joint "<<times<<endl;return 0;}
        int offender=0,it=0;
        int rc=e.run(ids,9,offender,it);
        if(rc){cout<<"CLOSED geometry "<<times<<" "<<rc<<endl;return 0;}
    }
    save_state(e,ids,argv[3]);cout<<"OPEN"<<endl;
    return 0;
}
