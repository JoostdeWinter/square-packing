#pragma once
#include "pathsearch.hpp"
struct Suggest{int tile,axis;Z bound;};
vector<Suggest> candidates(const Grid& grid,const vector<Tile>& t){
    map<int,vector<Suggest>> first;
    vector<Suggest> cuts;
    size_t best=3;
    for(int axis=0;axis<2;axis++){
        View view(grid,t,axis);
        Path p;p.axis=axis;
        int edge[20][20];for(int i=0;i<20;i++)for(int j=0;j<20;j++)edge[i][j]=view.edge(i,j);
        function<void(int,int,int)> go=[&](int k,int used,int split){
            if(k==5){
                if(!split)return;
                p.split=split;
                int a=p.id[split-1],b=p.id[split];
                if(!view.range(p,0,split,b)||!view.range(p,split,5,a))return;
                int sc=edge[a][b]==2?400:20*min(a,b)+max(a,b);
                for(int m=1;m<=4;m++){
                    vector<Suggest> need;
                    for(int i:p.id)for(int s:{1,-1}){
                        if(view.lower(i,m,s)||view.arm(i,m,s))continue;
                        Z tilt=view.tilt[i],d=4*View::B*View::B;
                        Z cut=m*U+s*((U*tilt*tilt+d-1)/d-H);
                        need.push_back({i,1-axis,cut});
                    }
                    if(need.size()>best)continue;
                    if(sc!=400){
                        if(axis==0){
                            if(first.count(sc)==0||need.size()<first[sc].size())first[sc]=need;
                            continue;
                        }
                        if(!first.count(sc))continue;
                        for(auto x:first[sc])need.push_back(x);
                    }
                    if(need.size()<best){best=need.size();cuts=need;}
                }
                return;
            }
            for(int i=0;i<20;i++)if(!(used>>i&1)&&view.tilt[i]<6000){
                p.id[k]=i;
                int e=k?edge[p.id[k-1]][i]:2;
                if(e==2)go(k+1,used|(1<<i),split);
                if(k&&e&&!split)go(k+1,used|(1<<i),k);
            }
        };
        go(0,0,0);
    }
    return cuts;
}
