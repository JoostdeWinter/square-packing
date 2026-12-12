// Batch the same test for all mask pairs. The two orientations of a mask are
// independent inputs. Their auxiliary-site reduction can be done once each.
struct InputMask {
    vector<int> picked;
    Engine raw, ready;
    bool possible;
    InputMask(const Engine& proto, const string& folder, Mask m, bool turn)
            : raw(proto), ready(proto) {
        Profile p(folder+"/"+to_string(m),turn);
        if(p.shut || p.m!=m || p.U!=proto.U || p.B!=proto.B || p.Z!=proto.Z)
            throw runtime_error("invalid profile");
        picked=p.O;
        if(picked.size()!=N)throw runtime_error("wrong mask cardinality");
        raw.seed=move(p.h); raw.init=move(p.c);
        ready=raw;
        possible=apply_resources(ready,picked);
    }
};
template<class F> void parallel_for(size_t count, int jobs, F f){
    atomic_size_t front(0);
    vector<future<void>> tasks;
    for(int t=0;t<jobs;t++)tasks.push_back(async(launch::async,[&](){
        for(;;){
            size_t i=front.fetch_add(1);
            if(i>=count)return;
            f(i);
        }
    }));
    for(auto& task:tasks)task.get();
}
int batch(const Engine& proto,const string& folder,const Movement& p,const Movement& q,int jobs){
    if(jobs<=0)throw runtime_error("invalid job count");
    map<pair<Mask,bool>,size_t> loc;
    vector<pair<Mask,bool>> setup;
    vector<pair<size_t,size_t>> requested;
    auto get=[&](Mask key,bool turn){
        auto found=loc.emplace(make_pair(key,turn),setup.size());
        if(found.second)setup.emplace_back(key,turn);
        return found.first->second;
    };
    Mask a,b;
    while(cin>>a>>b){
        auto i=get(a,false),j=get(b,true);
        requested.emplace_back(i,j);
    }
    vector<unique_ptr<InputMask>> masks(setup.size());
    parallel_for(masks.size(),jobs,[&](size_t i){
        auto [key,turn]=setup[i];
        masks[i]=make_unique<InputMask>(proto,folder,key,turn);
    });
    vector<string> answers(requested.size());
    atomic_size_t finished(0);
    parallel_for(requested.size(),jobs,[&](size_t pos){
        auto [i,j]=requested[pos];
        const InputMask &red=*masks[i],&blue=*masks[j];
        vector<vector<int>> rows;
        if(red.possible && blue.possible)
            enumerate_matchings(red.ready,blue.ready,red.picked,blue.picked,1,5,rows,true);
        ostringstream stream;
        stream<<setup[i].first<<" "<<setup[j].first<<" "<<rows.size();
        for(const auto& row:rows){
            // A fixed bijection is tested from the original profile, not
            // from either of the contracted domains used for enumeration.
            Engine x=red.raw;
            for(int t=0;t<N;t++){
                int u=red.picked[t],v=row[t];
                x.seed[u]=convex_union(x.seed[u],blue.raw.seed[v]);
                for(int k=0;k<x.B;k++)x.init[k][u]=intersect_outer(x.init[k][u],blue.raw.init[k][v]);
                stream<<" "<<v;
            }
            Choices choice(p,q,red.picked,row,x.U);
            int reason=0;
            bool ok=propagate(x,choice,vector<int>(4,-2),3,18,reason);
            if(ok!=(reason==0))throw runtime_error("bad branch status");
            stream<<" "<<reason;
        }
        answers[pos]=stream.str();
        size_t done=finished.fetch_add(1)+1;
        if(done%500==0)cerr<<"Checked "<<done<<" of "<<requested.size()<<" pairs\n";
    });
    for(const string& msg:answers)cout<<msg<<'\n';
    return 0;
}
