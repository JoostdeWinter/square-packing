struct Source {
    struct Axis{V n;int id;Z lo;};
    using Four=array<Z,4>;
    vector<Axis> own,other;
    State saved;
    // The four directions are n, rot(n), -n, -rot(n).
    static Four support(const Poly& p,V n){
        Z a=LLONG_MAX,b=LLONG_MAX,c=LLONG_MIN,d=LLONG_MIN;
        for(V v:p){
            Z x=dot(v,n),y=dot(v,n.rot());
            a=min(a,x);b=min(b,y);c=max(c,x);d=max(d,y);
        }
        return {a,b,-c,-d};
    }
    Source(const Grid& grid,const Tile& t):own(8*grid.g),saved(t.c){
        vector<int> live;
        for(int j=0;j<grid.g;j++)if(!t.c[j].empty())live.push_back(j);
        other.reserve(8*live.size());
        for(int k=0;k<=grid.g;k++){
            // Right endpoint of k-1 equals left endpoint of k. The
            // minima coincide, but the two thresholds can differ.
            V n=k==grid.g?grid.bins.back().b.v:grid.bins[k].a.v;
            Four x,y,atLeft{},atRight{};
            x.fill(LLONG_MAX);y.fill(LLONG_MAX);
            for(int j:live){
                auto m=support(t.c[j],n);
                if(k>0){
                    Z r=grid.threshold[2*k-1][j];
                    for(int l=0;l<4;l++)x[l]=min(x[l],m[l]+r);
                    if(j==k-1)atLeft=m;
                }
                if(k<grid.g){
                    Z r=grid.threshold[2*k][j];
                    for(int l=0;l<4;l++)y[l]=min(y[l],m[l]+r);
                    if(j==k)atRight=m;
                }
            }
            auto emit=[&](int id,Four bound,Four value){
                V v=n;
                for(int l=0;l<4;l++,v=v.rot()){
                    own[4*id+l]={v,id,bound[l]};
                    if(!t.c[id/2].empty())other.push_back({v,id,value[l]});
                }
            };
            if(k>0)emit(2*k-1,x,atLeft);
            if(k<grid.g)emit(2*k,y,atRight);
        }
    }
