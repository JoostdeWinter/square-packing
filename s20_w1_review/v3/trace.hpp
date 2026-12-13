// Optional diagnostics, excluded from the standard checker build.
void tracePath(const geo::View& v,const geo::Path& p){
    cerr<<"Path axis "<<p.axis<<" level "<<p.level<<" sign "<<p.sign<<" split "<<p.split<<"\n";
    for(int k=0;k<5;k++){
        int i=p.id[k];
        cerr<<"tile "<<i<<" longitudinal "<<v.x[i].lo<<" "<<v.x[i].hi
            <<" transverse "<<v.y[i].lo<<" "<<v.y[i].hi<<" slope "<<v.tilt[i];
        if(p.split)for(int sign:{1,-1}){
            cerr<<(sign==1?" low ":" high ");
            bool raw=true;
            for(auto c:v.boxes[i]){
                Z offset=H+sign*((sign>0?c.v.lo:c.v.hi)-p.level*U);
                if(4*View::B*View::B*offset<U*c.slope*c.slope)raw=false;
            }
            cerr<<(raw?"direct":v.lower(i,p.level,sign)?"line":v.arm(i,p.level,sign)?"arm":"failed");
        }
        if(k)cerr<<" edge "<<v.edge(p.id[k-1],i);
        cerr<<"\n";
    }
    cerr<<"Path result "<<v.test(p)<<"\n";
}
