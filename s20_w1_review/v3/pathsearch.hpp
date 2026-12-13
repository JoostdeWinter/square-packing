#include "path.hpp"
using namespace geo;
string pathString(const Path& p){
    ostringstream s;s<<" "<<p.axis<<" "<<p.level<<" "<<p.sign<<" "<<p.split;
    for(int i:p.id)s<<" "<<i;
    return s.str();
}
string searchPaths(const Grid& grid,const vector<Tile>& t){
    map<int,Path> first;
    for(int axis=0;axis<2;axis++){
        View view(grid,t,axis);
        Path p;p.axis=axis;
        int edge[20][20];for(int i=0;i<20;i++)for(int j=0;j<20;j++)edge[i][j]=view.edge(i,j);
        string hit;
        function<void(int,int,int)> go=[&](int k,int used,int split){
            if(!hit.empty())return;
            if(k==5){
                p.split=split;
                for(int level=split?1:0;level<=(split?4:0);level++)
                for(int sign=split?-1:0;sign<=(split?1:0);sign+=2){
                    p.level=level;p.sign=sign;
                    int sc=view.test(p);
                    if(sc<0)continue;
                    if(sc==400){hit=" 1"+pathString(p);return;}
                    if(axis==0)first[sc]=p;
                    else if(first.count(sc)){hit=" 2"+pathString(first[sc])+pathString(p);return;}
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
        go(0,0,0);if(!hit.empty())return hit;
    }
    return "";
}
