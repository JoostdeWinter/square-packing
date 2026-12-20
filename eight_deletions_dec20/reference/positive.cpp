// Derived from P. Vachharajani's r49_astra/outer_chords.cpp, Apache 2.0.
// Changes on 20 December: per-interval area cache, vectorized eight
// signed segment lengths, separate running totals for positive widths.
// Matches the original chart arithmetic, including fractional credits.
#ifdef NDEBUG
#error Keep assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;
using Point = std::pair<Integer,Integer>;
constexpr Integer grid=1<<19, precision=1<<24, slopes=1LL<<30;

Integer floor_ratio(Integer num,Integer den){assert(den>0);return num/den-(num%den<0);}
Integer ceil_ratio(Integer num,Integer den){return -floor_ratio(-num,den);}
Integer lower_root(Integer value){assert(value>=0);Integer trial=std::sqrt(double(value));while(trial*trial>value)--trial;while((trial+1)*(trial+1)<=value)++trial;return trial;}
Integer cross(Point base,Point first,Point last){return (first.first-base.first)*(last.second-base.second)-(first.second-base.second)*(last.first-base.first);}

struct Chart {
    Integer sec[2],csc[2],tan[2],cot[2],bend_one,bend_two,outer,fit,core,along,across,area_bend;
    Integer coslo,sinlo,cap,side_hi,side_lo,loss,caplimit,axis_u[2],axis_v[2],angle_error;
};
struct Region {Integer left,right,bottom,top;};

struct Reader {
    int size,edge,limit;std::vector<Integer> rails,pixels;Chart chart;Integer seen=0,undecided=0,cap_used=0,price=0;Region missed{};

    Integer pixel(int row,int col) const {return pixels[row*size+col];}
    Integer rail(int row,int col) const {return rails[row*10*size+col];}

    bool cap_paid(Integer normal_low,Integer normal_high,Integer tang_low,Integer tang_high) const {
        Integer edge=100*grid,hi=edge+chart.outer-normal_low;
        if(hi<=chart.cap)return true;
        if(hi>chart.caplimit)return false;
        Integer low=std::max(chart.cap,edge+chart.fit-normal_high);
        Integer left=chart.tan[0],right=chart.cot[1];
        Integer gain=0;
        for(int layer=0;layer*grid<low;++layer){
            Integer z=low-layer*grid;
            Integer west=tang_high-(left*z>>30),east=tang_low+(right*z>>30);
            for(int slot=floor_ratio(west,grid);slot<ceil_ratio(east,grid);++slot){
                Integer width=std::max<Integer>(0,std::min((slot+1)*grid,east)-std::max(slot*grid,west));
                gain+=width*rail(100-layer,110+(slot%10+10)%10);
            }
            for(int slot=ceil_ratio(west,grid);slot<=floor_ratio(east,grid);++slot){
                Integer inner=std::min(grid,z-std::max(ceil_ratio((tang_high-slot*grid)*slopes,left),ceil_ratio((slot*grid-tang_low)*slopes,right)));
                gain+=std::max<Integer>(0,inner)*rail(110+(slot%10+10)%10,99-layer);
            }
        }
        Integer shortage=std::max<Integer>(0,precision-pixel(9,11));
        return Wide(20)*gain*grid*slopes>=Wide(shortage)*hi*hi*chart.loss;
    }

    Integer area(Point center,int col,int row,Integer along,Integer across,Integer crop_x=0,Integer crop_y=0) const {
        Integer east=center.first-10*col*grid,north=center.second-10*row*grid;
        Integer side=10*grid,rad=along+across,cap_x=side-crop_x,cap_y=side-crop_y;
        if(east+rad<=0||east-rad>=cap_x||north+rad<=0||north-rad>=cap_y)return 0;
        if(east-rad>=0&&east+rad<=cap_x&&north-rad>=0&&north+rad<=cap_y)return 4*(along*along+across*across)/grid;
        std::array<Point,4> verts={Point{east-along+across,north-along-across},Point{east+along+across,north+across-along},Point{east+along-across,north+across+along},Point{east-along-across,north+along-across}};
        Point points[24],hull[48];int count=0;
        for(auto pos:verts)if(0<=pos.first&&pos.first<=cap_x&&0<=pos.second&&pos.second<=cap_y)points[count++]=pos;
        for(int axis=0;axis<2;++axis){
            Integer normal=axis?east:north,tangent=axis?north:east;
            for(Integer boundary:{Integer(0),axis?cap_x:cap_y}){
                Integer off=boundary-normal;if(axis)off=-off;
                Integer norm=along*along+across*across;
                Integer low=std::max(Integer(0),tangent+std::max(ceil_ratio(-norm-across*off,along),ceil_ratio(-norm+along*off,across)));
                Integer high=std::min(axis?cap_y:cap_x,tangent+std::min(floor_ratio(norm-across*off,along),floor_ratio(norm+along*off,across)));
                if(low<=high){points[count++]=axis?Point{boundary,low}:Point{low,boundary};points[count++]=axis?Point{boundary,high}:Point{high,boundary};}
            }
        }
        if(count<3)return 0;
        std::sort(points,points+count);count=std::unique(points,points+count)-points;if(count<3)return 0;
        int used=0;for(int index=0;index<count;++index){while(used>=2&&cross(hull[used-2],hull[used-1],points[index])<=0)--used;hull[used++]=points[index];}
        int baseline=used;for(int index=count-2;index>=0;--index){while(used>baseline&&cross(hull[used-2],hull[used-1],points[index])<=0)--used;hull[used++]=points[index];}
        Integer twice=0;for(int index=1;index+1<used;++index)twice+=cross(hull[0],hull[index],hull[index+1]);assert(twice>=0&&twice<=2*side*side);
        return twice/(2*grid);
    }

    struct Hit {int32_t x,y,value;uint32_t epoch;};
    Hit cache[32768]{};
    uint32_t version=0;
    Integer cached(Point pt,int col,int row,int end) {
        Integer x=pt.first-10*grid*col,y=pt.second-10*grid*row;
        assert(std::abs(x)<32*grid && std::abs(y)<32*grid);
        auto u=uint64_t(x)*11995408973635179863ULL+uint64_t(y)*10150724397891781847ULL;
        auto& e=cache[(u>>49)^unsigned(end)];
        // Pack the endpoint bit into the version, not just into the hash.
        uint32_t key=version*2+end;
        if(e.epoch==key&&e.x==x&&e.y==y)return e.value;
        Integer ans=area(pt,col,row,chart.axis_u[end],chart.axis_v[end]);
        assert(ans>=0&&ans<=100*grid);
        e={int32_t(x),int32_t(y),int32_t(ans),key};
        return ans;
    }

    bool pays(Region box){
        ++seen;if(box.right<chart.fit||box.top<chart.fit||std::min(box.left,box.bottom)>=chart.core)return true;
        box.left=std::max(box.left,chart.fit);box.bottom=std::max(box.bottom,chart.fit);
        Integer dx=box.left-100*grid,dy=box.bottom-100*grid;
        if(std::min(dx,dy)>=0&&(std::max(dx,dy)>=chart.outer||dx*chart.coslo+dy*chart.sinlo>=5*grid*slopes)){
            if(cap_paid(box.bottom,box.top,box.left-chart.side_hi,box.right-chart.side_lo)&&cap_paid(box.left,box.right,-box.top-chart.side_hi,-box.bottom-chart.side_lo)){++cap_used;return true;}
        }
        std::array<Point,4> positions={Point{box.left,box.bottom},Point{box.right,box.bottom},Point{box.left,box.top},Point{box.right,box.top}};
        Integer totals[8]={};Integer width=box.right-box.left,height=box.top-box.bottom;
        std::array<std::array<Integer,8>,150> flexible;int flex=0;
        int col_low=std::max<Integer>(0,floor_ratio(box.left-chart.outer,10*grid)),col_high=std::min<Integer>(size-1,floor_ratio(box.right+chart.outer,10*grid));
        int row_low=std::max<Integer>(0,floor_ratio(box.bottom-chart.outer,10*grid)),row_high=std::min<Integer>(size-1,floor_ratio(box.top+chart.outer,10*grid));
        Integer base=precision*1000;for(int row=row_low;row<=row_high;++row)for(int col=col_low;col<=col_high;++col)base=std::min(base,pixel(row,col));
        for(auto &val:totals)val=100*grid*base;
        Integer area_error=ceil_ratio(chart.area_bend*(width*width+height*height),grid);
        for(int row=row_low;row<=row_high;++row)for(int col=col_low;col<=col_high;++col){
            Integer extra=pixel(row,col)-base;if(extra==0)continue;
#ifdef SIMPLE
            Integer lower=area(positions[0],col,row,chart.along,chart.across,width,height);for(auto &value:totals)value+=lower*extra;
#else
            for(int end=0;end<2;++end){Integer values[4],root[4],apex=0;bool positive=true;
                for(int idx=0;idx<4;++idx){values[idx]=cached(positions[idx],col,row,end);root[idx]=lower_root(values[idx]*grid);apex+=root[idx];positive&=values[idx]>0;}
                apex/=4;Integer bm[4],bm_loss=0;
                for(int idx=0;idx<4;++idx){bm[idx]=floor_ratio(2*apex*root[idx]-apex*apex,grid);bm_loss=std::max(bm_loss,values[idx]-bm[idx]);}
                Integer sum=0;for(int idx=0;idx<4;++idx){values[idx]=(positive&&bm_loss<=area_error)?bm[idx]:values[idx]-area_error;sum+=values[idx];}
                for(int idx=0;idx<4;++idx)totals[4*end+idx]+=((sum>0?values[idx]:0)-chart.angle_error)*extra;
            }
#endif
        }
        typedef int32_t V __attribute__((vector_size(32)));
        typedef int64_t W __attribute__((vector_size(64)));
        W accumulated{};
        for(int axis=0;axis<2;++axis){
            auto normal_low=axis?box.left:box.bottom,normal_high=axis?box.right:box.top;
            auto minrow=std::max<Integer>(0,ceil_ratio(normal_low-chart.outer,grid)),maxrow=std::min<Integer>(10*size,floor_ratio(normal_high+chart.outer,grid));
            for(int row=minrow;row<=maxrow;++row){
                V lows{},highs{};Integer left=1000*grid,right=-1000*grid;
                for(int idx=0;idx<8;++idx){auto pos=positions[idx%4];int end=idx/4;Integer tangent=axis?pos.second:pos.first;Integer off=row*grid-(axis?pos.first:pos.second);if(axis)off=-off;
                    assert(std::abs(off)<9*grid);
#ifdef SIMPLE
                    Integer along=chart.along,across=chart.across,norm=along*along+across*across;
                    highs[idx]=tangent+std::min(floor_ratio(norm-across*off,along),floor_ratio(norm+along*off,across));
                    lows[idx]=tangent+std::max(ceil_ratio(-norm-across*off,along),ceil_ratio(-norm+along*off,across));
#else
                    Integer small=(off*chart.tan[end])>>30,large=(off*chart.cot[end])>>30;
                    highs[idx]=tangent+std::min(chart.sec[end]-small-chart.bend_one,chart.csc[end]+large-chart.bend_two)-2;
                    lows[idx]=tangent+std::max(-chart.sec[end]-small+chart.bend_one,-chart.csc[end]+large+chart.bend_two)+2;
#endif
                    left=std::min(left,Integer(lows[idx]));right=std::max(right,Integer(highs[idx]));
                }
                int first=std::max<Integer>(0,floor_ratio(left,grid)),last=std::min<Integer>(10*size-1,floor_ratio(right,grid));
                for(int col=first;col<=last;++col){Integer weight=rail(row,col);if(weight==0)continue;
                    const int32_t l=col*grid,r=l+grid;
                    V gain=(highs<r?highs:V{}+r)-(lows>l?lows:V{}+l);
                    int32_t mn=gain[0],mx=mn;
                    for(int i=1;i<8;i++){mn=std::min(mn,gain[i]);mx=std::max(mx,gain[i]);}
                    if(mx<=0)continue;
                    W value=__builtin_convertvector(gain,W)*(10*weight);
                    if(mn>=0) {accumulated+=value;continue;}
                    Integer sum=0;
                    for(int i=0;i<8;i++)sum+=gain[i];
                    if(sum>0)accumulated+=value;
                    if(flex<150){
                        if(sum>0)value=-value;
                        for(int i=0;i<8;i++)flexible[flex][i]=value[i];
                        ++flex;
                    }
                }
            }
        }
        for(int i=0;i<8;i++)totals[i]+=accumulated[i];
        price=*std::min_element(totals,totals+8);Integer target=100*grid*precision;if(price>=target)return true;
        for(int idx=0;idx<8;++idx){Integer best=totals[idx];for(int off=0;off<flex;++off)best+=std::max<Integer>(0,flexible[off][idx]);if(best<target)return false;}
        double scores[8]={},norm[8]={},choice[150]={};for(int idx=0;idx<8;++idx){scores[idx]=double(totals[idx]-target);for(int off=0;off<flex;++off)norm[idx]+=double(flexible[off][idx])*double(flexible[off][idx]);}
        for(int sweep=0;sweep<16;++sweep){int idx=std::min_element(scores,scores+8)-scores;if(scores[idx]>=0.0)break;if(norm[idx]==0.0)return false;
            double adjust=1.3*(2048.0-scores[idx])/norm[idx];for(int off=0;off<flex;++off){double val=std::clamp(choice[off]+adjust*double(flexible[off][idx]),0.0,1.0);if(val==choice[off])continue;double delta=val-choice[off];choice[off]=val;for(int pos=0;pos<8;++pos)scores[pos]+=delta*double(flexible[off][pos]);}}
        if(*std::min_element(scores,scores+8)<-2048)return false;
        constexpr Integer den=1<<24;for(int idx=0;idx<8;++idx){Wide exact=Wide(totals[idx])*den;for(int off=0;off<flex;++off){Integer units=Integer(choice[off]*den);assert(units>=0&&units<=den);exact+=Wide(flexible[off][idx])*units;}if(exact<Wide(target)*den)return false;}
        price=target;return true;
    }

    bool visit(Region box,int depth){
        if(pays(box))return true;
        if(depth==limit){++undecided;missed=box;return false;}
        Integer midx=(box.left+box.right)/2,midy=(box.bottom+box.top)/2;
        return visit({box.left,midx,box.bottom,midy},depth+1)&&visit({midx,box.right,box.bottom,midy},depth+1)&&visit({box.left,midx,midy,box.top},depth+1)&&visit({midx,box.right,midy,box.top},depth+1);
    }
};

int main(int argc,char**argv){
    assert(argc==3||argc==4);Reader reader;std::ifstream board(argv[1]),tasks(argv[2]);int bound;board>>reader.size>>bound;assert(reader.size==23&&bound==10);
    reader.rails.resize((10*reader.size+1)*10*reader.size);reader.pixels.resize(reader.size*reader.size);
    for(auto& val:reader.rails){board>>val;assert(0<=val&&val<=4*precision);}for(auto& val:reader.pixels){board>>val;assert(0<=val&&val<=4*precision);}assert(board);
    int label,count;while(tasks>>label>>count>>reader.limit){assert(count>0&&reader.limit>=0&&reader.limit<17);auto& chart=reader.chart;assert(++reader.version<1000000);
        for(int end=0;end<2;++end)tasks>>chart.sec[end]>>chart.csc[end]>>chart.tan[end]>>chart.cot[end];
        tasks>>chart.bend_one>>chart.bend_two>>chart.outer>>chart.fit>>chart.core>>chart.along>>chart.across>>chart.area_bend>>chart.coslo>>chart.sinlo>>chart.cap>>chart.side_hi>>chart.side_lo>>chart.loss>>chart.caplimit>>chart.axis_u[0]>>chart.axis_v[0]>>chart.axis_u[1]>>chart.axis_v[1]>>chart.angle_error;assert(tasks&&chart.outer<8*grid&&chart.cot[0]<17*slopes);
        int holes=0;reader.seen=reader.undecided=reader.cap_used=0;for(int index=0;index<count;++index){if(argc==4){Region box{};tasks>>box.left>>box.right>>box.bottom>>box.top;assert(tasks);reader.price=100*grid*precision;bool paid=reader.pays(box);std::cout<<"PRICE "<<label<<' '<<reader.price<<' '<<paid<<'\n';continue;}int east,north;tasks>>east>>north;assert(tasks&&east>=0&&north>=0&&east<5*reader.size&&north<5*reader.size);if(!reader.visit({east*grid,(east+1)*grid,north*grid,(north+1)*grid},0)){++holes;std::cout<<"OPEN "<<label<<' '<<east<<' '<<north<<'\n';auto miss=reader.missed;std::cout<<"BOX "<<label<<' '<<miss.left<<' '<<miss.right<<' '<<miss.bottom<<' '<<miss.top<<'\n';}}
        std::cout<<"CAP "<<label<<' '<<reader.cap_used<<'\n';
        std::cout<<"END "<<label<<' '<<count<<' '<<holes<<' '<<reader.seen<<'\n'<<std::flush;
    }
    assert(tasks.eof());
}
