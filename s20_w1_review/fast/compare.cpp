// Compare the full ordered axis tables from two implementations on
// deterministic convex polygons, including bins with no possible centres.
#include "../11-cases/geometry.hpp"
namespace geo {
#define Source PairedSource
#include "Source.inc"
};
#undef Source
}
using namespace geo;
template<typename A, typename B>
void same(const A& a,const B& b){
    if(a.size()!=b.size())throw runtime_error("size mismatch");
    for(size_t j=0;j<a.size();j++)
        if(!(a[j].n==b[j].n)||a[j].id!=b[j].id||a[j].lo!=b[j].lo)
            throw runtime_error("axis mismatch");
}
int main(){
    mt19937 rng(1701);
    long long refs=0,paired=0;size_t total=0;
    for(int n:{32,40,64,120,128,240,256,480,512}){
        Grid grid(n);
        Tile t(grid,0,9,2097150,2097150);
        for(int trial=0;trial<8;trial++){
            for(auto& p:t.c){
                p.clear();
                int count=rng()%19;
                for(int l=0;l<count;l++)p.push_back({Z(rng()%L),Z(rng()%L)});
                p=hull(move(p));
            }
            clock_t start=clock();
            Source a(grid,t);
            clock_t middle=clock();
            PairedSource b(grid,t);
            clock_t end=clock();
            refs+=middle-start;paired+=end-middle;
            same(a.own,b.own);same(a.other,b.other);
            total+=a.own.size()+a.other.size();
        }
    }
    cout<<"PASS "<<total<<" ordered entries, 72 test states across 9 grids\n";
    cout<<"Table construction only, CPU seconds, original "<<double(refs)/CLOCKS_PER_SEC
        <<", paired "<<double(paired)/CLOCKS_PER_SEC<<"\n";
}
