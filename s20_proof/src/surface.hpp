#pragma once
#include "joint_routines.hpp"
// A unit square with center distance h<=y<=1/2+d from a wall
// has sin(acute tilt)<=4d. Its chord at wall distance one has
// half-length >= 1/2-2d on both sides of the center projection.
bool wall_bound(Engine& e,const vector<int>& ids){
    for(int i:ids)for(int w=0;w<4;w++){
        I L=0,R=e.U;
        for(int k=0;k<e.B && L<=R;k++){
            const auto& p=e.init[k][i];if(p.empty())continue;
            Bound b=bbox(p);
            I low=w<2?b.l:b.b,high=w<2?b.r:b.t;
            I maxdist=w==0?b.t:w==1?e.U-b.b:w==2?b.r:e.U-b.l;
            EdgeSpan old=guarantee(e.rows[k].ki,e.rows[k].gi);
            if(maxdist>2*micron-old.h){R=-1;break;}
            I r=max(old.r,halfunit-2*max(I(0),maxdist-halfunit));
            L=max(L,high-r);R=min(R,low+r);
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
bool one_angle(const Row& r){
    Dir a=cs(r.ki,r.gi),b=cs(r.ki+1,r.gi);
    return 10*b.s<=b.c || 10*a.c<=a.s;
}
bool small(const Engine& e,const vector<int>& ids){
    for(int k=0;k<e.B;k++) if(!one_angle(e.rows[k]))
        for(int i:ids)if(!e.init[k][i].empty())return false;
    return true;
}
void rebin(Engine& e,const vector<int>& ids,int mult){
    vector<vector<P>> z(64,vector<P>(e.Z));
    for(int k=0;k<e.B;k++){
        if(e.rows[k].gi!=mult*64)throw runtime_error("coarsening");
        for(int i:ids)merge_vertices(z[e.rows[k].ki/mult][i],e.init[k][i]);
    }
    e.init=move(z);e.B=64;e.rows.clear();
    for(int k=0;k<64;k++){
        e.rows.push_back(sector(k,64));
        for(int i:ids)e.init[k][i]=hull(move(e.init[k][i]));
    }
}
int active_count(const Engine& e,const vector<int>& ids){
    int n=0;for(int k=0;k<e.B;k++)for(int i:ids)n+=!e.init[k][i].empty();return n;
}
bool contract(Engine& e,const vector<int>& ids,int n){
    int i,t;
    return !e.run(ids,n,i,t)&&wall_bound(e,ids);
}

