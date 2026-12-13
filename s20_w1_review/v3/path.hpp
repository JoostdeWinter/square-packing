#pragma once
#include "geometry.hpp"
namespace geo {
// Test the hypotheses of the version 2.1 path lemma on the current polygons.
// All slopes in this file are rounded UP in units of 1/B.
struct Path {
    int axis=0,level=0,sign=0,split=0;
    array<int,5> id{};
};
struct View {
    static constexpr Z B=10000;
    struct Range{Z lo=L,hi=0;};
    struct Cell{Range u,v;Z slope;};
    Range x[20],y[20];
    vector<Cell> boxes[20];
    pair<Z,Z> lines[20];
    Z tilt[20]={};
    int axis;
    static Z slope(const Sector& bin){
        if(bin.a.v.x>=bin.a.v.y && bin.b.v.x<=bin.b.v.y)return B;
        auto at=[](V v){Z u=max(v.x,v.y);return (B*min(v.x,v.y)+u-1)/u;};
        return max(at(bin.a.v),at(bin.b.v));
    }
    View(const Grid& grid,const vector<Tile>& t,int d):axis(d){
        V u{1-d,d},v{d,1-d};
        for(int i=0;i<20;i++){
            lines[i]=t[i].interval(grid,u);
            for(int k=0;k<grid.g;k++){
                auto& p=t[i].c[k];if(p.empty())continue;
                Cell z;
                for(auto point:p){
                    Z a=dot(u,point),b=dot(v,point);
                    z.u.lo=min(z.u.lo,a);z.u.hi=max(z.u.hi,a);
                    z.v.lo=min(z.v.lo,b);z.v.hi=max(z.v.hi,b);
                }
                z.slope=slope(grid.bins[k]);
                tilt[i]=max(tilt[i],z.slope);
                boxes[i].push_back(z);
                x[i].lo=min(x[i].lo,z.u.lo);x[i].hi=max(x[i].hi,z.u.hi);
                y[i].lo=min(y[i].lo,z.v.lo);y[i].hi=max(y[i].hi,z.v.hi);
            }
        }
    }
    static bool width(Z e,Z delta){
        Z a=2*B*B-3*B*e-e*e,b=B*B+e*e;
        return a>0 && W(2)*delta*b*b<=W(U)*a*B*B;
    }
    // 0 unknown, 1 forward if longitudinal, 2 forward and longitudinal.
    int edge(int i,int j)const{
        Z lo=x[j].lo-x[i].hi,hi=x[j].hi-x[i].lo;
        Z transverse=max(y[i].hi-y[j].lo,y[j].hi-y[i].lo);
        Z a=max(tilt[i],tilt[j]);
        if(B*lo<=a*transverse)return 0;
        Z b=B*transverse+a*hi;
        return (B*hi>=a*U && W(b)*b<=W(B*B+a*a)*U*U)?2:1;
    }
    bool lower(int i,int m,int sign)const{
        int depth=sign>0?m-1:4-m;
        for(auto c:boxes[i]){
            Z a=H+sign*((sign>0?c.v.lo:c.v.hi)-m*U);
            Z cost=U*c.slope*c.slope;
            if(4*B*B*a>=cost)continue;
            int count=0;
            for(int j=0;j<20;j++)if(i!=j && lines[j].first<=c.u.lo && lines[j].second>=c.u.hi){
                Z gap=sign>0?c.v.lo-y[j].hi:y[j].lo-c.v.hi;
                if(gap>=2080000)count++;
            }
            if(count<depth)return false;
        }
        return true;
    }
    // Try the perpendicular-arm sufficient condition from Paths.md.
    bool arm(int i,int m,int sign)const{
        int d=sign>0?m-1:4-m;
        if(tilt[i]>4400)return false;
        function<bool(int,int,Z,Z,Z)> go=[&](int j,int left,Z lo,Z hi,Z e){
            if(e>4400 || !width(e,hi-lo))return false;
            if(!left)return true;
            for(int k=0;k<20;k++){
                Z l=sign>0?y[j].lo-y[k].hi:y[k].lo-y[j].hi;
                Z h=sign>0?y[j].hi-y[k].lo:y[k].hi-y[j].lo;
                Z a=max(tilt[j],tilt[k]),w=max(x[j].hi-x[k].lo,x[k].hi-x[j].lo);
                Z b=B*w+a*h;
                if(B*l<=a*w || B*h<a*U || W(b)*b>W(B*B+a*a)*U*U)continue;
                Z delta=max(x[i].hi-x[k].lo,x[k].hi-x[i].lo);
                if(4*B*B*delta>U*(2*B*B-tilt[i]*tilt[i]))continue;
                if(go(k,left-1,min(lo,x[k].lo),max(hi,x[k].hi),max(e,tilt[k])))return true;
            }
            return false;
        };
        return go(i,d,x[i].lo,x[i].hi,tilt[i]);
    }
    bool offset(int i,int m,int sign)const{
        return (lower(i,m,sign)||arm(i,m,sign)) && (lower(i,m,-sign)||arm(i,m,-sign));
    }
    bool range(const Path& p,int begin,int end,int opposite)const{
        Z l=L,r=0,e=opposite<0?0:tilt[opposite];
        for(int k=begin;k<end;k++){
            int i=p.id[k];
            l=min(l,y[i].lo);r=max(r,y[i].hi);e=max(e,tilt[i]);
        }
        return width(e,r-l);
    }
    // Return a switch code. 400 is unconditional. -1 rejects the path.
    int test(const Path& p)const{
        if(axis!=p.axis)return -1;
        unsigned used=0;
        for(int i:p.id){
            if(i<0||i>=20||(used>>i&1))return -1;
            used|=1u<<i;
        }
        if(p.split==0){
            if(p.level||p.sign||!range(p,0,5,-1))return -1;
            for(int k=1;k<5;k++)if(edge(p.id[k-1],p.id[k])!=2)return -1;
            return 400;
        }
        if(p.split<1||p.split>4||p.level<1||p.level>4||(p.sign!=1&&p.sign!=-1))return -1;
        int i=p.id[p.split-1],j=p.id[p.split];
        if(!range(p,0,p.split,j)||!range(p,p.split,5,i))return -1;
        for(int k=0;k<5;k++){
            if(!offset(p.id[k],p.level,k<p.split?p.sign:-p.sign))return -1;
            if(k && k!=p.split && edge(p.id[k-1],p.id[k])!=2)return -1;
        }
        if(edge(i,j)==0)return -1;
        return edge(i,j)==2?400:20*min(i,j)+max(i,j);
    }
};
}
