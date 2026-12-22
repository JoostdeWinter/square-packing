namespace lookahead {
// Trials only choose an axis and centre. Their deductions are discarded.
struct Candidate{int width,owner,axis,mid;};
void pick(Layer&par,int&best,int&kind,int&v){
 auto &tmp=space[92];const ll oldEmpty=emptyN,oldBands=bands;
 Candidate choices[2*N];int n=0;
 each(i,mask){
    auto b=par.t[i]->total;
    for(int ax:{0,1}){
       int l=lo(b,ax),r=hi(b,ax);
       if(r-l>1000)choices[n++]={r-l,int(i),ax,(l+r)/2};
    }
 }
 int top=min(n,6);
 partial_sort(choices,choices+top,choices+n,[](const Candidate&a,const Candidate&b){
   if(a.width!=b.width)return a.width>b.width;
   if(a.owner!=b.owner)return a.owner<b.owner;
   return a.axis<b.axis;
 });
 ll highest=-1;
 for(int k=0;k<top;k++){
   auto x=choices[k];
   ll loss[2]{};
   for(int s=0;s<2;s++){
      tmp.start(par.t);tmp.cut({x.owner,x.axis*2,x.mid},s);
      if(!tmp.t[x.owner]->live||reduce(tmp,bit(x.owner),1)){
         loss[s]=250000;continue;
      }
      each(i,tmp.changed){
         auto&a=*par.t[i];auto&b=*tmp.t[i];
         int ka=__builtin_popcountll(a.live),kb=__builtin_popcountll(b.live);
         loss[s]+=10000*(ka-kb)/ka;
         for(int ax:{0,1}){
           int w=hi(a.total,ax)-lo(a.total,ax),z=hi(b.total,ax)-lo(b.total,ax);
           loss[s]+=10000LL*max(0,w-z)/(w+6000);
         }
      }
   }
   ll score=5*min(loss[0],loss[1])+max(loss[0],loss[1]);
   if(score>highest){best=x.owner;kind=x.axis*2;v=x.mid;highest=score;}
   if(loss[0]==250000&&loss[1]==250000)break;
 }
 // Only the two actual branches are counted in the proof.
 emptyN=oldEmpty;bands=oldBands;
}
}
