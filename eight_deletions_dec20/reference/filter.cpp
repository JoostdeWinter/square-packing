// Accelerated version of Vachharajani's lower.cpp (Apache-2.0).
// Check the SAME directed integer products. Block rank envelopes only
// discard sites that would pass all 25 lower bounds. No floating filter.
#include <cstdint>
#include <algorithm>
#include <vector>
#include <cassert>
#include <cstdlib>
#include <array>
#ifdef NDEBUG
#error Assertions required
#endif
extern "C" void lower(int n, int terms, int ranks, const int32_t *field,
     const int32_t *where,const int32_t *mat,int64_t target,uint8_t *out) {
    assert(ranks==25 && terms>0 && terms<=768 && n==12019);
    std::fill_n(out,n*ranks,0);
    using I = int64_t;
    I offset[25];
    std::fill_n(offset,25,-target);
    std::vector<I> left(n),right(n);
    for(int q=0;q<terms;q++) {
        assert(0<=where[q]&&where[q]<768);
        I l=mat[q],r=mat[q+24*terms],err=0;
        for(int j=0;j<=24;j++) {
            I x=mat[q+terms*j]; offset[j]+=std::min<I>(0,x);
            err=std::max(err,(24-j)*l+j*r-24*x);
        }
        // Remaining lower estimates have integer slopes, rounded downward.
        l-=(err+23)/24; r-=(err+23)/24;
        assert(std::abs(l)<(1<<26)&&std::abs(r)<(1<<26));
        const int32_t *p=field+where[q]*n;
        for(int i=0;i<n;++i){left[i]+=int32_t(l)*I(p[i]); right[i]+=int32_t(r)*I(p[i]);}
    }
    I bound=*std::min_element(offset,offset+25);
    std::vector<int> active;
    for(int i=0;i<n;++i)
        if(std::min(left[i],right[i])+bound<0)active.push_back(i);
    if(active.empty())return;
    // Keep active sites in contiguous rows for the original dot products.
    int m=active.size();
    std::vector<int32_t> small(m*terms);
    for(int q=0;q<terms;++q){
        auto row=field+where[q]*n;
        for(int i=0;i<m;i++)small[q*m+i]=row[active[i]];
    }
    for(int j=0;j<25;j++) {
        std::fill_n(left.data(),m,offset[j]);
        for(int q=0;q<terms;q++){
            int32_t v=mat[j*terms+q];if(!v)continue;
            for(int i=0;i<m;++i)left[i]+=I(v)*small[q*m+i];
        }
        for(int i=0;i<m;i++)out[j*n+active[i]]=left[i]<0;
    }
}
