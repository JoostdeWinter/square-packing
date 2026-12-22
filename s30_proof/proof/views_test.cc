// Integer controls for the same rotation and matching code used in the search.
// Run beside sight.h and sight.cc using g++ -std=c++17 -O1 views_test.cc -o views_test && ./views_test
#define main packing_search_entry
#include "sight.cc"
#undef main

#include <random>

namespace control {
void require(bool ok,const char* why){if(!ok)throw runtime_error(why);}
mt19937 gen(73109);

// Two integer segments meet at parameter h/(b+c). Keep this shared
// rational point through all four rotations without rounding the point.
void limits(){
    for(int t=0;t<8192;t++){
        int a=1+int(gen()%1000),b=1+int(gen()%1000),c=1+int(gen()%1000);
        int x=int(gen()%(U-1000)),y=1000+int(gen()%(U-3000));
        if(t%4==0)b=c=a;
        int h=int(gen()%(b+c+1));
        if(t==0){x=y=0;a=b=c=h=1;} // intersection (1/2,1/2)
        if(t==1){x=y=U-1;a=b=c=h=1;}
        auto p=quad::Oct::from(Poly{{x,y},{x+a,y+b}});
        auto q=quad::Oct::from(Poly{{x,y+h},{x+a,y+h-c}});
        ll w=b+c,X=w*x+ll(a)*h,Y=w*y+ll(b)*h;
        for(int r=0;r<4;r++){
            Box z=quad::tight(quad::common(p,q));
            require(p.meets(q) && w*z.x0<=X && X<=w*z.x1 &&
                    w*z.y0<=Y && Y<=w*z.y1,"lost rational intersection");
            p=p.rot();q=q.rot();
            ll next=w*U-Y;Y=X;X=next;
        }
    }
    cout<<"PASS 32768 exact rational intersection checks\n";
}

// Rotation shifts view labels, reflection reverses and complements.
void words(){
    int seen=0;
    for(int word:{0,1,3,5})for(int shift=0;shift<4;shift++)for(int rev:{0,1}){
        int code=0;
        for(int i=0;i<4;i++){
            int old=(4+shift+(rev?-i:i))%4;
            int value=(((word<<1)>>old)&1)^rev;
            code|=value<<i;
        }
        seen|=1<<code;
    }
    require(seen==65535,"missing orientation pattern");
    cout<<"PASS all 16 four-view patterns\n";
}

void rotations(){
    for(int t=0;t<4096;t++){
        int n=1+t%32;
        Poly p(n);
        for(auto& q:p)q={int(gen()%(U+1)),int(gen()%(U+1))};
        if(t%7==0)p[0]={t%2?0:U,t%3?U:0};
        auto h=quad::Oct::from(p);
        for(int r=0;r<=4;r++){
            // Evaluate the physical rotations without using the octagon map.
            array<int,4> lo,hi;
            lo.fill(3*U);hi.fill(-3*U);
            for(auto q:p){
                Pt z=r==1?Pt{U-q.y,q.x}:r==2?Pt{U-q.x,U-q.y}:r==3?Pt{q.y,U-q.x}:q;
                int v[4]={z.x,z.y,z.x+z.y,z.x-z.y};
                for(int j=0;j<4;j++){lo[j]=min(lo[j],v[j]);hi[j]=max(hi[j],v[j]);}
                require(h.meets(quad::Oct::from(Poly{z})),"lost rotated vertex");
            }
            require(lo==array<int,4>{h.x0,h.y0,h.a0,h.b0} &&
                    hi==array<int,4>{h.x1,h.y1,h.a1,h.b1},"rotation bounds");
            h=h.rot();
        }
    }
    cout<<"PASS 4096 point sets and all four quarter-turn steps\n";
}

// Every 4 by 4 graph, embedded among 26 forced pairs. Enumerate the
// 24 permutations explicitly and compare the entire retained edge set.
void exhaustive(){
    const int row[4]={0,8,17,32},col[4]={1,9,16,31};
    int left[26],right[26],nl=0,nr=0,passed=0;
    bits target=0;mask=0;
    for(int u=0;u<4;u++){mask|=bit(row[u]);target|=bit(col[u]);}
    for(int u=0;u<N;u++){
        if(!(mask&bit(u))&&nl<26){left[nl++]=u;mask|=bit(u);}
        if(!(target&bit(u))&&nr<26){right[nr++]=u;target|=bit(u);}
    }
    for(int j=0;j<26;j++)quad::memo[left[j]].pos[0]=bit(right[j]);
    for(int g=0;g<65536;g++){
        bits expected[N]{},got[N]{};
        for(int j=0;j<4;j++){
            auto& e=quad::memo[row[j]].pos[0];e=~target;
            for(int k=0;k<4;k++)if(g&(1<<(4*j+k)))e|=bit(col[k]);
        }
        bool ok=false;
        int p[4]={0,1,2,3};
        do{
            bool all=true;
            for(int j=0;j<4;j++)all&=bool(g&(1<<(4*j+p[j])));
            if(all){
                ok=true;
                for(int j=0;j<4;j++)expected[row[j]]|=bit(col[p[j]]);
            }
        }while(next_permutation(p,p+4));
        if(ok)for(int j=0;j<26;j++)expected[left[j]]=bit(right[j]);
        quad::Matching solver;
        require(solver.solve(0,target,got)==ok,"permutation existence");
        require(equal(got,got+N,expected),"permutation edges");
        passed+=ok;
    }
    require(passed==37823,"permutation count");
    cout<<"PASS 65536 embedded graphs, "<<passed<<" matchable\n";
}

// Fix one candidate pair, delete both endpoints, and try to match the
// remaining graph by breadth-first search, without any cycle test.
bool canExtend(int a,bits targets,int fixed,int partner){
    int owner[N],mate[N];
    fill_n(owner,N,-1);fill_n(mate,N,-1);
    targets&=~bit(partner);
    each(root,mask&~bit(fixed)){
        int q[N],prev[N],n=1,exit=-1;q[0]=int(root);
        bits unseen=targets;
        for(int k=0;k<n&&exit<0;k++){
            each(j,quad::memo[q[k]].pos[a]&unseen){
                unseen&=~bit(j);prev[j]=q[k];
                if(owner[j]<0){exit=int(j);break;}
                q[n++]=owner[j];
            }
        }
        if(exit<0)return false;
        while(exit>=0){
            int i=prev[exit];
            owner[exit]=i;swap(exit,mate[i]);
        }
    }
    return true;
}
void randomGraphs(){
    int tested=0,passed=0;
    array<int,N> l,r;
    iota(l.begin(),l.end(),0);r=l;
    auto permute=[](auto& v){for(int i=N-1;i>0;i--)swap(v[i],v[gen()%(i+1)]);};
    for(int t=0;t<120;t++){
        permute(l);permute(r);
        int a=t%3;
        bits w=0,got[N]{};mask=0;
        for(int i=0;i<30;i++){
            mask|=bit(l[i]);w|=bit(r[i]);
            auto& e=quad::memo[l[i]].pos[a];
            e=(t%2)?bit(r[i]):0;
            for(int j=0;j<N;j++)if(gen()%100<unsigned(2+t%40))e|=bit(j);
        }
        quad::Matching solver;
        bool ok=solver.solve(a,w,got),expected=false;
        each(i,mask){
            bits valid=0;
            each(j,quad::memo[i].pos[a]&w){
                if(canExtend(a,w,int(i),int(j)))valid|=bit(j);
                tested++;
            }
            require(valid==got[i],"forced-edge comparison");
            expected|=valid!=0;
        }
        require(ok==expected,"full matching existence");
        passed+=ok;
    }
    require(passed>0&&passed<120,"random graph coverage");
    cout<<"PASS 120 full graphs, "<<tested<<" forced-edge checks, "<<passed<<" matchable\n";
}
}
// Independent check of every deleted angular bin. Each signed component
// minus one tile side is a quadratic in t after multiplying by 1+t*t.
// Test a quadratic at both endpoints and, when needed, at its vertex.
bool positive(ll x,ll y,int k){
 ll A=-x-D,B0=2*y,C=x-D;
 ll a=cut[k],b=cut[k+1];
 auto eval=[&](ll t){return A*t*t+B0*t*G+C*G*G;};
 if(eval(a)<=0||eval(b)<=0)return false;
 return A<=0 || -B0*G<=2*A*a || -B0*G>=2*A*b || 4*A*C>B0*B0;
}
void angles(){
 init();armInit();slabs::init();signpath::init();bends::setup();
 ifstream ff("order");int ix=-1;ff>>ix;
 mask=masks().at(ix);quad::init(ix);
 int n=0,far=0;
 for(int a=0;a<3;a++)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  Pt m=mark[j],p=a==0?Pt{U-m.y,m.x}:a==1?Pt{U-m.x,U-m.y}:Pt{m.y,U-m.x};
  ll x=p.x-mark[i].x,y=p.y-mark[i].y;
  if(x*x+y*y>2LL*D*D){++far;continue;}
  control::require(quad::neighbor[a][i]&bit(j),"missing close pair");
  for(int k=0;k<B;k++)if(!(quad::valid[a][i][j]&bit(k))){
   control::require(positive(x,y,k)||positive(-x,-y,k)||positive(y,-x,k)||positive(-y,x,k),"invalid angular deletion");
   ++n;
  }
 }
 control::require(n>0&&far>0,"empty angular controls");
 cout<<"PASS "<<n<<" exact angular exclusions and "<<far<<" far pairs\n";
}

void extrema(){
 using quad::Oct;
 int sure=0,miss=0,maybe=0,reversed=0;
 auto sample=[](int width){
  int x=int(control::gen()%(U-width)),y=int(control::gen()%(U-width));
  return Oct::from(Poly{{x,y},{x+width,y},{x,y+width},{x+width,y+width}});
 };
 for(int t=0;t<16384;t++){
   int n=1+t%13,r=1+int(control::gen()%(U-1));
   auto p=sample(r);
   Oct inner{},outer{};
   int hits=0;
   for(int z=0;z<n;z++){
    auto q=sample(r);
    inner=z?quad::common(inner,q):q;
    outer=z?quad::enclose(outer,q):q;
    hits+=p.meets(q);
   }
   reversed+=inner.x0>inner.x1||inner.y0>inner.y1||inner.a0>inner.a1||inner.b0>inner.b1;
   if(!p.meets(outer)){
    control::require(!hits,"lost possible group");miss++;
   }else if(p.meets(inner)){
    control::require(hits==n,"invalid universal comparison");sure++;
   }else maybe++;
 }
 control::require(reversed&&sure&&miss&&maybe,"insufficient comparison tests");
 cout<<"PASS 16384 interval groups "<<sure<<" universal "<<miss<<" excluded "<<maybe<<" mixed "<<reversed<<" reversed\n";
}

int main(){control::rotations();angles();control::exhaustive();control::randomGraphs();control::limits();control::words();extrema();}
