// Build from tests with g++ -O3 -std=c++17 -march=native check_second.cpp -o check_second
#define RESOLUTION 10
#define SQUAREMATH_TEST
#define main full_checker
#include "../checkers/replay.cpp"
#undef main
#include <random>
int main() {
    mt19937_64 rnd(20261220);
    for(int test=0;test<20000;test++){
        Cost computed{},exact{};
        Charges add;
        for(int j=0;j<32;j++){
            Z w=j%11==0?4100000000LL:Z(rnd()%2000000000+1);
            Piece s{0,6000000000LL,w};
            Z right[8],left[8]={};
            Big net=0;
            for(int i=0;i<8;i++){
                right[i]=Z(rnd()%4000000000)-1800000000;
                if(j==22&&i==0) right[i]=-2147483649LL;
                if(j==23&&i==0) right[i]=5100000000LL;
                net+=right[i];
            }
            if(net>0)for(int i=0;i<8;i++)exact[i]+=Big(w)*right[i];
            add.include(computed,s,right,left);
        }
        add.finish(computed);
        assert(computed==exact);
    }
    cout<<"PASS 20000 secondary accumulation tests"<<endl;
}
