#pragma once
#include "gap.hpp"
using namespace geo;
Gap bestGap(const Grid& grid,const vector<Tile>& t){
    Gap best;
    Z cost=LLONG_MAX;
    for(int a:{0,1}){
        Gap h;h.axis=a;auto n=h.n();
        pair<Z,Z> iv[20];
        for(int j=0;j<20;j++)iv[j]=t[j].interval(grid,n);
        for(Z pos=H;pos<L;pos+=U){
            vector<int> pool;
            for(int j=0;j<20;j++)if(iv[j].first<=pos+6*U/10&&iv[j].second>=pos-6*U/10)pool.push_back(j);
            function<void(int,int,Z)> gen=[&](int k,int at,Z value){
                if(value>=cost)return;
                if(k==5){best=h;cost=value;return;}
                for(int l=at;l+5-k<=(int)pool.size();l++){
                    int i=pool[l];Z s=value;
                    for(int e=0;e<k;e++)for(int rev:{0,1}){
                        int j=h.group[e];
                        Z d=rev?iv[i].first-iv[j].second:iv[j].first-iv[i].second;
                        if(d>0)s+=2*U+d+d*d/(U/3);
                    }
                    h.group[k]=i;gen(k+1,l+1,s);
                }
            };
            gen(0,0,0);
        }
    }
    if(cost==LLONG_MAX)best.group={0,1,2,3,4};
    return best;
}
