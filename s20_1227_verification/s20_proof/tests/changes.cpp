// Optional regression tests for the new optimizations. No proof input.
#define main unused_solver_entry
#include "../src/refine.cpp"
#undef main
void insist(bool ok){if(!ok)throw runtime_error("regression");}
P reference(P p){
    sort(p.begin(),p.end());
    p.erase(unique(p.begin(),p.end()),p.end());
    if(p.size()<3)return p;
    P low,high;
    for(auto z:p){
        while(low.size()>=2&&cross(low[low.size()-2],low.back(),z)<=0)low.pop_back();
        low.push_back(z);
        while(high.size()>=2&&cross(high[high.size()-2],high.back(),z)>=0)high.pop_back();
        high.push_back(z);
    }
    low.insert(low.end(),high.rbegin()+1,high.rend()-1);
    return low;
}
int main(){
    mt19937 gen(208415);
    for(int t=0;t<5000;t++){
        int g=64<<(t%9),k=int(gen()%g);
        LocalF f(k,g,1000000);
        P p;
        int n=(t%17==0?130:t%24+1);
        for(int i=0;i<n;++i){
            I x=gen()%5000001,y=gen()%5000001;
            p.push_back({x,t%9==0?x:y});
            if(i%5==0)p.push_back(p.back());
        }
        insist(reference(p)==hull(p));
        for(auto inv:{false,true}){
            for(auto expand:{false,true}){
                I lo=expand?-f.H:0,hi=expand?f.H:1;
                P naive;
                for(auto z:p){
                    I s=inv?-f.S:f.S;
                    Point r{fl(W(f.C)*z.x+W(s)*z.y,f.E),fl(W(f.C)*z.y-W(s)*z.x,f.E)};
                    insist(r==f.project(z,inv));
                    for(I a:{lo,hi})for(I b:{lo,hi})naive.push_back({r.x+a,r.y+b});
                }
                insist(reference(naive)==f.expanded(p,lo,hi,inv));
                if(!inv&&!expand){
                    auto a=bbox(naive),b=f.projected_box(p);
                    insist(tie(a.l,a.r,a.b,a.t)==tie(b.l,b.r,b.b,b.t));
                }
            }
        }
    }
    cout<<"PASS 5000 hulls and 20000 translated-box comparisons\n";
    // Deliberately keep the indexing fields identical while moving one wall.
    Walls w(16,HP{0,1,100});w[2]={-1,0,-10};w[3]={0,-1,-10};
    for(I i=20;i<=95;++i){
        w[4]={1,0,i};
        P expected{{10,10},{i,10},{i,100},{10,100}};
        insist(safe(w,100)==expected);
        insist(safe(w,100)==expected);
    }
    cout<<"PASS 76 same-slot changes and 76 exact repeats\n";
}

