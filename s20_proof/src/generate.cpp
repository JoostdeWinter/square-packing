#include "angle.hpp"
int main(int argc,char** argv){
    if(argc!=2)return 2;
    Engine e(argv[1]);
    for(auto& row:e.init)for(auto& p:row){
        cout<<p.size();for(auto v:p)cout<<" "<<v.x<<" "<<v.y;
        cout<<"\n";
    }
    return 0;
}
