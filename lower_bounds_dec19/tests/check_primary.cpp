// Build from tests with g++ -O3 -std=c++17 -march=native check_primary.cpp -o check_primary
#define main full_checker
#include "../checkers/line.cpp"
#undef main
#include <random>
int main() {
    mt19937_64 rnd(20261219);
    for(int test=0; test<20000; test++){
        Sums reference,candidate;
        Batch batch;
        for(int j=0;j<20;j++){
            I w = test%4==0 ? 10000000 : I(rnd()%2000000000+1);
            if(test%7==0 && j==10)w=4200000001LL;
            Line r{0,6000000000LL,w};
            Chord c{};
            Atom a;
            for(int i=0;i<8;i++){
                I z=I(rnd()%2000000000)-500000000;
                if(j%3==0)z+=500000000;
                if(test%5==1 && j==5 && i==2)z=-2147483648LL;
                if(test%5==2 && j==7 && i==3)z=-2147483649LL;
                if(test%5==3 && j==9 && i==4)z=5300000000LL;
                c.u[i]=z; c.v[i]=0; a.v[i]=W(z)*w;
            }
            batch.add(candidate,c,r); reference.put(a);
        }
        batch.flush(candidate);
        W goal=test%2==0?W(1000000000)*1000000000:W(1)<<70;
        assert(batch.lower(candidate,goal)==reference.lower(goal));
    }
    cout<<"PASS 20000 primary accumulation tests"<<endl;
}
