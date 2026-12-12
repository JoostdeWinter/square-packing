#pragma once
// Apply the unit-side contact rules jointly. This executable has no enlarged-size mode.
#define main refine_command_line
#include "refine.cpp"
#undef main
static_assert(contact_half==500000);
struct EdgeSpan{I h,r;};
// On y=1 a square centered at (x,y) with h<=y<=2-h and tilt phi
// contains [x-r,x+r]. Here h=(cos(phi)+abs(sin(phi)))/2.
EdgeSpan guarantee(int k,int g){
    auto a=cs(k,g), b=cs(k+1,g);
    I cmin=micron,smax=0,cmax=0;
    for(auto z:{a,b}){
        cmin=min(cmin,fl(W(micron)*max(z.s,z.c),z.d));
        cmax=max(cmax,ceiling(W(micron)*max(z.s,z.c),z.d));
        smax=max(smax,ceiling(W(micron)*min(z.s,z.c),z.d));
    }
    if(a.c>=a.s && b.c<=b.s){cmin=707106;smax=707107;}
    I bottom=wall(k,g);
    I top=ceiling(cmax+smax,2);
    I r=min(cmin/2,fl(W(halfunit)*micron-W(smax)*(micron-bottom),cmax));
    return {top,r};
}
bool edges(Engine& e,const vector<int>& ids){
    vector<EdgeSpan> v;
    for(auto&r:e.rows)v.push_back(guarantee(r.ki,r.gi));
    for(int i:ids)for(int w=0;w<4;++w){
        I L=0,R=e.U;
        for(int k=0;k<e.B&&L<=R;++k){
            const auto& p=e.init[k][i];if(p.empty())continue;
            Bound b=bbox(p);
            I low=w<2?b.l:b.b,high=w<2?b.r:b.t;
            I maxdist=w==0?b.t:w==1?e.U-b.b:w==2?b.r:e.U-b.l;
            if(maxdist>2*micron-v[k].h){R=-1;break;}
            L=max(L,high-v[k].r);
            R=min(R,low+v[k].r);
        }
        if(L<=R){
            I y=(w%2)?e.U-micron:micron;
            P points=w<2?P{{L,y},{R,y}}:P{{y,L},{y,R}};
            e.seed[i]=convex_union(e.seed[i],points);
        }
    }
    for(int i:ids)for(int j:ids)if(j<i&&intersect_closed(e.seed[i],e.seed[j]))return false;
    return true;
}
bool simultaneous(Engine& e,const vector<int>& ids){
    contacts::Grid chart(e.rows);
    vector<int> all(e.B);
    iota(all.begin(),all.end(),0);
    vector<vector<UObstacle>> obs(e.B,vector<UObstacle>(ids.size()));
    for(int j:ids){
        vector<Walls> walls(e.B);
        contacts::forbid(chart,all,e.init,j,walls);
        for(int k=0;k<e.B;k++){
            if(walls[k].empty())continue;
            auto p=safe(walls[k],e.U);
            if(p.size()<3)continue;
            obs[k][j]={p,facets(p),bbox(p)};
        }
    }
    for(int i:ids){
        bool any=false;
        for(int k=0;k<e.B;k++){
            P& p=e.init[k][i];if(p.empty())continue;
            auto box=bbox(p);
            vector<UObstacle> others;
            for(int j:ids)if(i!=j && !obs[k][j].vertices.empty()&&bmatch(box,obs[k][j].box))
                others.push_back(obs[k][j]);
            if(!others.empty())p=union_complement(p,others);
            any|=!p.empty();
        }
        if(!any)return false;
    }
    return true;
}
void read_pose(Engine& e,const vector<int>& ids,const char* path){
    ifstream f(path);int B,Z;I U;
    if(!(f>>B>>Z>>U)||e.B!=B||B!=64||Z!=22||U!=e.U)throw runtime_error("shape");
    for(int i:ids){
        e.seed[i]=read_poly(f);
        if(!f||e.seed[i].empty())throw runtime_error("absent anchor");
        bool live=false;
        for(int k=0;k<B;k++){
            e.init[k][i]=read_poly(f);live|=!e.init[k][i].empty();
        }
        if(!f||!live)throw runtime_error("invalid domain");
    }
    string tail;if(f>>tail)throw runtime_error("trailing data");
}
