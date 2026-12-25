#define main main_unused
#include "search.cpp"
#undef main
int main(int c,char**a){L=atof(a[1]);double LL=L;g.seed(atol(a[4])*7+1);D T=atof(a[3]);vector<D> X;FILE*h=fopen(a[2],"r");D x;while(fscanf(h,"%lf",&x)==1)X.push_back(x);fclose(h);D mx=0;for(size_t i=0;i<X.size();i+=3)for(int k=0;k<2;k++)mx=max(mx,X[i+k]+(fabs(cos(X[i+2]))+fabs(sin(X[i+2])))/2);L=mx;int n=X.size()/3;auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-t0).count();};D E=soft(X,n,LL,T,el,T);h=fopen(a[5],"w");for(int i=0;i<n;i++)fprintf(h,"%.17g %.17g %.17g\n",X[3*i],X[3*i+1],X[3*i+2]);fclose(h);printf("%s n %d L %.8f energy %.3e\n",a[5],n,LL,E);}
