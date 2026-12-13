#pragma once
#include "geometry.hpp"
namespace geo {
struct Gap {
    int axis=0;
    array<int,5> group{};
    V n()const{return {1-axis,axis};}
    vector<tuple<int,int,Z,Z>> pairs(const Grid& g,const vector<Tile>& t)const{
        vector<tuple<int,int,Z,Z>> result;
        pair<Z,Z> interval[20];
        for(int i:group)interval[i]=t[i].interval(g,n());
        for(int i:group)for(int j:group)if(i!=j && interval[i].first>interval[j].second)
            result.emplace_back(i,j,interval[i].first,interval[j].second);
        return result;
    }
    void restrictTo(const Grid& grid,vector<Tile>& t,int i,int j,Z left,Z right)const{
        V a=n(),b{-a.x,-a.y};
        for(int k=0;k<grid.g;k++){
            Z rho=grid.bins[k].rho;
            narrow(t[i].c[k],{{a,right+rho}});
            narrow(t[j].c[k],{{b,rho-left}});
        }
    }
};
}
