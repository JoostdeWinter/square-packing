// Positive controls with rational centers and independent rational half angles.
#include "propagate.hpp"
using namespace std;
void demand(bool v,string label){if(!v)throw runtime_error(label);}
bool covers(const P& p,Point x){
    if(p.empty())return false;
    auto b=bbox(p);
    if(!(x.x>=b.l&&x.x<=b.r&&x.y>=b.b&&x.y<=b.t))return false;
    if(p.size()<3)return p.size()==1||cross(p[0],x,p[1])==0;
    for(auto f:facets(p))if(eval(f,x)>0)return false;
    return true;
}
I rotDist(Point delta,Dir h){
    Point m=axis(h);
    return max(abs(scalar(delta,m)),abs(scalar(delta,quarter(m))));
}
int owner(const Engine& e,Point x,Dir z){
    auto d=[&](int j){return rotDist(e.seed[j].at(0)-x,z);};
    int best=0;
    for(int j=1;j<e.Z;j++)if(d(j)<d(best))best=j;
    demand(d(best)<=halfunit*z.d,"finite mark coverage");return best;
}
int main(int argc,char**argv){
    demand(argc==2,"input");
    Engine source(argv[1]);
    mt19937 rng(48137);int n=source.B;
    // 12,000 single-square placements spanning all angles, including chart boundaries.
    for(int t=0;t<12000;t++){
        int k=t%n,r=(t/2)%3==0?0:((t/2)%3==1?100:int(rng()%101));
        Dir z=cs(100*k+r,100*n);I h=ceiling(W(halfunit)*(z.c+z.s),z.d);
        auto pick=[&]()->I{return h+(rng()%(source.U-2*h+1));};
        Point x{pick(),pick()};int j=owner(source,x,z);
        demand(covers(source.init[k][j],x),"nearest domain");
        for(auto v:source.rows[k].core)demand(rotDist(v,z)<=z.d*halfunit,"inner core");
        for(auto f:source.rows[k].axes){
            W req=W(halfunit)*(abs(dot(f,axis(z)))+abs(dot(f,quarter(axis(z)))));
            demand(req<=W(z.d)*f.k,"outer support");
        }
    }
    cout<<"PASS nearest mark, core and outer supports for 12000 poses\n";
    int count=0;
    for(int rep=0;rep<12;rep++){
        auto e=source;
        int nside=rep%2?3:4;
        vector<int> chosen;vector<tuple<int,Point,Dir,int>> cases;
        for(int i=0;i<nside;i++)for(int j=0;j<nside;j++){
            auto pos=[&](int a)->I{return I((2*a+1)*e.U/(2*nside))-5000+rng()%10001;};
            Point x{pos(i),pos(j)};
            int t=rng()%(100*n);
            if(nside==4)t=(rep+i+j)%2?rng()%(n*8):100*n-1-rng()%(n*10);
            Dir z=cs(t,100*n);
            demand(W(contact_half)*(z.c+z.s)*2<=W(z.d)*(e.U/nside-10020),"positive-control fit");
            int id=owner(e,x,z);chosen.push_back(id);
            cases.push_back({id,x,z,t/100});
        }
        demand(set<int>(chosen.begin(),chosen.end()).size()==chosen.size(),"label uniqueness");
        int a=0,b=0;
        demand(!e.run(chosen,4,a,b),"false exclusion");
        for(auto [id,x,z,k]:cases){
            demand(covers(e.init[k][id],x),"pruned feasible center");
            for(auto p:e.seed[id])demand(rotDist(p-x,z)<=halfunit*z.d,"false guaranteed point");
            ++count;
        }
    }
    cout<<"PASS "<<count<<" labelled tiles in 12 strict packings\n";
    for(int trial=0;trial<500;trial++){
        auto polygon=[&](){P p;for(int j=0;j<12;j++)p.push_back({I(rng()%31),I(rng()%31)});return hull(move(p));};
        auto p=polygon(),q=polygon();
        auto f=facets(q);
        P v=noninterior_hull(p,f);
        for(I x=0;x<=30;++x)for(I y=0;y<=30;++y){
            Point r{x,y};if(!covers(p,r))continue;
            if(any_of(f.begin(),f.end(),[&](HP h){return eval(h,r)>=0;}))
                demand(covers(v,r),"lost point outside forbidden region");
        }
    }
    cout<<"PASS 500 polygon tests\n";
}

