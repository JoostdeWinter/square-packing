#include "surface.hpp"
int main(int argc,char**argv){
    if(argc!=11)throw runtime_error("marks state out moves multiplier passes tile axis sign value");
    vector<int> ids(20);iota(ids.begin(),ids.end(),0);
    Engine e(argv[1]);read_pose(e,ids,argv[2]);
    Movement m(argv[4],e.U);Choices c(m,m,ids,ids,e.U);
    int f=stoi(argv[5]),passes=stoi(argv[6]),i=stoi(argv[7]),d=stoi(argv[8]);
    I s=stoi(argv[9]),v=stoi(argv[10]);if(i<0||i>=20||d<0||d>3||abs(s)!=1)throw runtime_error("bad cut");
    for(int k=0;k<64;k++){
        if(d<=1)e.init[k][i]=keep(e.init[k][i],HP{d?0:s,d?s:0,s*v});
        else if(d==2 && (s>0?k>=v:k<v))e.init[k][i].clear();
        else if(d==3 && (s>0? (k>=v && k<64-2*v+v/4): !(k>=v && k<64-2*v+v/4)))e.init[k][i].clear();
    }
    auto check=[&](){
        if(!contract(e,ids,20))return false;
        fine(e,ids,f,64*f);
        for(int pass=0;pass<passes;pass++){
            if(!contract(e,ids,16)||!local_frame(e,c,vector<int>(4,-2),3)||
               !cluster_filter(e,ids)||!contract(e,ids,12))return false;
        }
        rebin(e,ids,f);return true;
    };
    if(!check()){cout<<"EMPTY\n";return 0;}
    save_state(e,ids,argv[3]);cout<<"OPEN\n";
    return 0;
}
