// Check all mixed supports on the verified factor; no search on logical labels.
#include "base.hpp"
#include <omp.h>
#include <map>
#include <numeric>
#include <queue>
using namespace std;
namespace {
constexpr int W=31;
using Vec=array<Mask,7>;
int weight(const Vec& S){int w=0;for(Mask b:S)w+=count(b);return w;}
void flip(Vec &v,const Vec &s){for(int i=0;i<7;i++)v[i]^=s[i];}
struct Side{
    int fibers,outputs;
    vector<Vec> image;
    vector<int> at[7][P];
    array<Mask,P> neighbors[7]{};
    bool endpoint[7]{};
    int dist[7][P];
    int floors[128]{};
    void prepare(const Offsets& A,bool small){
        fibers=small?3:7;outputs=10-fibers;
        image.resize(fibers*P);
        for(int q=0;q<fibers*P;q++)for(int a=0;a<outputs;a++){
            auto &m=image[q][a];
            for(int d:(small?A[q/P][a]:A[a][q/P])){
                int t=(q%P+P+(small?d:-d))%P;
                m^=bit(t);at[a][t].push_back(q);
            }
            if(count(m)==1)endpoint[a]=true;
            else{
                int t=first(m),u=first(m^bit(t));
                neighbors[a][t]|=bit(u);neighbors[a][u]|=bit(t);
            }
        }
        for(int a=0;a<outputs;a++){
            queue<int> Q;Q.push(0);fill_n(dist[a],P,W+1);dist[a][0]=0;
            while(!Q.empty()){
                int t=Q.front();Q.pop();
                for(Mask x=neighbors[a][t];x;x&=x-1){
                    int j=first(x);
                    if(dist[a][j]>dist[a][t]+1){dist[a][j]=dist[a][t]+1;Q.push(j);}
                }
            }
        }
    }
    int cover(int e,Mask x) const {
        int n=count(x);
        if(!n)return 0;
        if(n%2&&!endpoint[e])return W+1;
        if(n>=8){
            int isolated=0;
            for(Mask u=x;u;u&=u-1)isolated+=!(neighbors[e][first(u)]&x);
            return (n+isolated+1)/2;
        }
        int i=first(x);x^=bit(i);
        int lower=endpoint[e]?1+cover(e,x):W+1;
        for(Mask u=x;u;u&=u-1){
            int j=first(u),d=dist[e][j-i];
            if(!endpoint[e]||d<2)lower=min(lower,d+cover(e,x^bit(j)));
        }
        return lower;
    }
    // A shortest nonempty solution on any restricted set of outputs
    // contains no proper closed subset. Fix one of its occupied bits.
    bool grow(Vec &v,int active,Vec blocked,int room)const{
        int e=-1;
        for(int i=0;i<outputs;i++)if((active>>i&1)&&v[i]){
            if(cover(i,v[i])>room)return false;
            e=i;
        }
        if(e<0)return true;
        for(int q:at[e][first(v[e])]){
            if(blocked[q/P]&bit(q%P))continue;
            blocked[q/P]|=bit(q%P);
            flip(v,image[q]);
            bool found=grow(v,active,blocked,room-1);
            flip(v,image[q]);
            if(found)return true;
        }
        return false;
    }
    int lightest(int active,int cap)const {
        for(int w=1;w<=cap;w++)for(int f=0;f<fibers;f++){
            Vec v=image[f*P],blocked{};
            fill_n(blocked.begin(),f,all);blocked[f]=1;
            if(grow(v,active,blocked,w-1))return w;
        }
        return cap+1;
    }
};
Side U,V;
void start(const Offsets&A){
    U.prepare(A,false);V.prepare(A,true);
    for(Side *s:{&U,&V}){
        int total=1<<s->outputs;
        s->floors[0]=1;
        #pragma omp parallel for schedule(dynamic)
        for(int z=1;z<total;z++){
            if(count(z)<=2)s->floors[z]=s->lightest(z,s==&U?8:10);
            else s->floors[z]=W+1;
        }
        for(int z=1;z<total;z++)if(count(z)<=2)
            cout<<z<<":"<<s->floors[z]<<" ";
        cout<<endl;
    }
}
}
#ifdef FLOOR
int main(){start(read_factor("run/factor.txt"));}
#endif

namespace {
const Side& side(int k){return k<7?U:V;}
int fixedCells(int k,int fixed){return k<7?fixed>>7:fixed&127;}
int other(int k,int a){return k<7?7+a:a;}
int indexOf(int k){return k<7?k:k-7;}

// Solve a prescribed V slice using elimination on all prescribed cells.
// The first three cells are enough by the verified triple bound.
struct Inverse{
    struct Entry{Vec s{},v{};};
    Entry basis[273];
    vector<Vec> ker;
    int cells;
    int reduce(Vec& a,Vec& b)const{
        for(int k=0;k<7;k++)if(cells>>k&1)while(a[k]){
            int j=first(a[k]);
            auto& e=basis[3*j+count((bit(k)-1)&cells)];
            if(!e.s[k])return 3*j+count((bit(k)-1)&cells);
            flip(a,e.s);flip(b,e.v);
        }
        return -1;
    }
    void init(int mask){
        cells=mask;
        for(int q=0;q<273;q++){
            Vec s=V.image[q],u{};u[q/P]=bit(q%P);
            int j=reduce(s,u);
            if(j==-1)ker.push_back(u);
            else basis[j]={s,u};
        }
        check(ker.size()<=5,"V triple rank");
    }
};
Inverse maps[128];
}

namespace {
// An upper test on possible weights <=3 for each pair of specified outputs.
// Translate the first position of a nonempty slice to time 0. The lookup
// anchor may be any occupied output; store all possible anchors.
struct Catalogue{
    static constexpr int log=22;
    vector<unsigned char> f;
    unsigned address(Mask x,Mask y,int r,int parity)const{
        x=rotate(x,r);y=rotate(y,r);
        Half k=Half(x^(x>>51)^y^(y>>37));
        k+=Half(x>>19)*0x945ff3a7ULL+Half(y)*0x963489df275b6957ULL;
        k+=Half(parity)*0x51c2287bce446a99ULL;
        k=(k^(k>>27))*0xd6e8feb86659fd93ULL;
        return k>>(64-log);
    }
    void record(Mask x,Mask y,int weight,int par){
        auto mark=[&](int r){
            f[address(x,y,r,8)]|=1<<weight;
            if(par>=0)f[address(x,y,r,par)]|=1<<weight;
        };
        Mask v=x?x:y;
        if(!v)mark(0);
        for(;v;v&=v-1)mark(P-first(v));
    }
    int possible(Mask x,Mask y,int par)const{
        Mask v=x?x:y;
        return f[address(x,y,v?P-first(v):0,par)];
    }
    void init(const Side& d,int a,int b){
        auto parity=[&](int q){return q<273?1<<(q/P):0;};
        bool small=&d==&V;
        f.resize(1<<log);
        for(int q=0;q<d.fibers*P;q+=P){
            Mask x=d.image[q][a],y=d.image[q][b];
            record(x,y,1,small?-1:parity(q));
            for(int i=q+1;i<d.fibers*P;i++){
                Mask u=x^d.image[i][a],v=y^d.image[i][b];
                int p=parity(q)^parity(i);
                record(u,v,2,small?-1:p);
                for(int j=i+1;j<d.fibers*P;j++)
                    record(u^d.image[j][a],v^d.image[j][b],3,small?-1:(p^parity(j)));
            }
        }
    }
};
Catalogue table[2][7][7];
int shortWeights(int k,int active,const Vec& want,int parity){
    int choices=14;
    for(int i=0;i<side(k).outputs;i++)if(active>>i&1)
        for(int j=i;j<side(k).outputs&&choices;j++)if(active>>j&1)
            choices&=table[k>=7][i][j].possible(want[i],want[j],parity);
    return choices;
}
bool lastFour(int k){return k>=3&&k<7;}
int parityNeed(const Vec& w){
    int p=0;for(int i=0;i<3;i++)p|=(count(w[i])%2)<<i;
    return p;
}
struct State{
    int fixed=0,budget=W;
    int least[10]{};
    Vec required[10]{};
    int sum()const{
        int n=0;
        for(int k=0;k<10;k++)if(!(fixed>>k&1))n+=least[k];
        return n;
    }
    void tighten(int k){
        int mask=fixedCells(k,fixed),m=least[k];
        bool empty=true;
        for(int j=0;j<side(k).outputs;j++)if((mask>>j&1)&&required[k][j]){
            empty=false;
            m=max(m,side(k).cover(j,required[k][j]));
        }
        if(empty)m=max(m,side(k).floors[mask]);
        if(m<=3 && mask){
            int opts=shortWeights(k,mask,required[k],lastFour(k)?0:8);
            while(m<4&&!(opts>>m&1))m++;
        }
        least[k]=m;
    }
};
struct Search {
    int hit[3][7][P]{};
    Half visited=0, words=0;
    static int bias(const State& a,int k){
        return 2*(k<7)-2*count(fixedCells(k,a.fixed));
    }
    // Transpose each selected position and measure overlap against the
    // opposite check table. No other selected bits can lower an overlap.
    bool update(int k,const Vec& v,int sign){
        bool ok=true;
        for(int i=0;i<side(k).fibers;i++)for(Mask z=v[i];z;z&=z-1){
            int q=indexOf(k)*P+first(z);
            for(int a=0;a<side(k).outputs;a++){
                int r=k<7?a:i,j=k<7?i:a;
                int limit=64*(j<3?18:19)+13;
#ifdef PLANTED
                if(7*r+j==PLANTED)continue;  // treat this check orbit as deleted
#endif
                for(Mask x=side(k).image[q][a];x;x&=x-1){
                    int& h=hit[r][j][first(x)];
                    h+=sign*(64+(k<7));
                    if(2*h>limit)ok=false;
                }
            }
        }
        return ok;
    }
    void take(const State& a,int k,const Vec& slice,const Vec& sig,int n,bool byScore){
        if(n<a.least[k]||n>a.budget)return;
        if(lastFour(k)&&parityNeed(slice))return;
        int cells=fixedCells(k,a.fixed);
        for(int i=0;i<side(k).outputs;i++)
            if((cells>>i&1)&&sig[i]!=a.required[k][i])return;
        State b=a;b.fixed|=1<<k;b.budget-=n;
        if(byScore)for(int j=0;j<10;j++)if(!(b.fixed>>j&1))
            b.least[j]=max(b.least[j],n+bias(a,k)-bias(a,j)+(j<k));
        if(b.sum()>b.budget)return;
        for(int i=0;i<side(k).outputs;i++)if(!(cells>>i&1)){
            int j=other(k,i);
            b.required[j][indexOf(k)]=sig[i];b.tighten(j);
            if(b.sum()>b.budget)return;
        }
        if(update(k,slice,1))walk(b);
        update(k,slice,-1);
    }
    void enumerate(const State& a,int k,int cap,Vec& word,Vec& syn,
                   Vec excluded,int n){
        words++;
        const auto& d=side(k);
        int cells=fixedCells(k,a.fixed),rest=cap-n;
        Vec delta{};
        int cell=-1,vertex=0;
        for(int i=0;i<d.outputs;i++)if(cells>>i&1){
            Mask rem=delta[i]=syn[i]^a.required[k][i];
            if(!rem)continue;
            if((count(rem)+1)/2>rest || d.cover(i,rem)>rest)return;
            if(cell<0){cell=i;vertex=first(rem);}
        }
        int par=lastFour(k)?parityNeed(word):8;
        if(par!=8&&count(par)>rest)return;
        if(cell<0){
            take(a,k,word,syn,n,true);
            if(rest<d.floors[cells])return;
        }else if(rest<=3){
            int possible=shortWeights(k,cells,delta,par);
            int lo=max(1,a.least[k]-n);
            if(lo>rest || !(possible&((2<<rest)-(1<<lo))))return;
        }
        auto next=[&](int q){
            Mask b=bit(q%P);int f=q/P;
            if(excluded[f]&b)return;
            word[f]^=b;excluded[f]|=b;flip(syn,d.image[q]);
            enumerate(a,k,cap,word,syn,excluded,n+1);
            flip(syn,d.image[q]);word[f]^=b;
        };
        if(cell>=0)for(int q:d.at[cell][vertex])next(q);
        else for(int q=0;q<d.fibers*P;q++)next(q);
    }
    void completeV(const State& a,int k){
        int cells=fixedCells(k,a.fixed);
        while(count(cells)>3)cells&=cells-1;
        const auto& inv=maps[cells];
        Vec syn=a.required[k],x{};
        if(inv.reduce(syn,x)!=-1)return;
        for(size_t j=0;j<(size_t(1)<<inv.ker.size());j++){
            if(j)flip(x,inv.ker[std::countr_zero(j)]);
            int n=weight(x);
            if(!n||n>a.budget)continue;
            Vec y{};
            for(int i=0;i<3;i++)for(Mask u=x[i];u;u&=u-1)
                flip(y,V.image[i*P+first(u)]);
            take(a,k,x,y,n,false);
        }
    }
    static int cap(const State& s,int k){
        int n=s.least[k];
        for(;n<=s.budget;n++){
            int total=n;
            for(int j=0;j<10;j++)if(j!=k&&!(s.fixed>>j&1))
                total+=max(s.least[j],n+bias(s,k)-bias(s,j)+(j<k));
            if(total>s.budget)break;
        }
        return n-1;
    }
    void walk(const State& s){
        visited++;
        if(s.fixed==1023){
#ifdef PLANTED
            std::cerr<<"Found surviving closed support of weight "<<W-s.budget<<std::endl;
            std::_Exit(23);  // workers are still reading the global tables
#else
            check(false,"mixed closure survived");
#endif
        }
        if(count(s.fixed&127)>=3)
            for(int k=7;k<10;k++)if(!(s.fixed>>k&1)){
                completeV(s,k);
                return;
            }
        for(int k=0;k<10;k++)if(!(s.fixed>>k&1)){
            int limit=cap(s,k);
            if(limit<s.least[k])continue;
            Vec x{},y{};
            enumerate(s,k,limit,x,y,{},0);
        }
    }
};
struct Job {int active,k,limit,q,p;};
State initial(int active){
    State s;
    s.fixed=1023^active;
    for(int i=0;i<10;i++)if(active>>i&1){
        s.least[i]=1;
        s.tighten(i);
    }
    return s;
}
void setup(){
    start(read_factor("run/factor.txt"));
    for(int m=1;m<128;m++)if(count(m)==3)maps[m].init(m);
    #pragma omp parallel for schedule(dynamic)
    for(int t=0;t<2*49;t++){
        int i=(t/7)%7,j=t%7,d=t/49;
        if(i<=j&&j<(d?7:3))table[d][i][j].init(d?V:U,i,j);
    }
}
}

#ifndef FLOOR
int main(){
    setup();
    vector<Job> search;
    int patterns=0;
    for(int mask=1;mask<1024;mask++)if(mask>>7&&(mask&127)){
        State a=initial(mask);
        if(a.sum()>W)continue;
        patterns++;
        check(count(mask&127)>=5 && count(mask>>7)>=2,"unexpected active set");
        for(int k=0;k<10;k++)if(mask>>k&1){
            int limit=Search::cap(a,k);
            if(limit<a.least[k])continue;
            const Side& d=side(k);
            for(int q=0;q<d.fibers*P;q+=P){
                if(fixedCells(k,a.fixed)||limit==1){
                    search.push_back({mask,k,limit,q,-1});
                }else{
                    search.push_back({mask,k,1,q,-1});
                    for(int p=q+1;p<d.fibers*P;p++)
                        search.push_back({mask,k,limit,q,p});
                }
            }
        }
    }
    cout<<patterns<<" active patterns; "<<search.size()<<" root choices"<<endl;
    Half nodes=0,local=0;
    #pragma omp parallel reduction(+:nodes,local)
    {
        Search e;
        #pragma omp for schedule(dynamic)
        for(Job j:search){
            auto [mask,k,b,q,p]=j;
            Vec word{},syn{},excluded{};
            for(int i=0;i<=max(p,q);i++)excluded[i/P]|=bit(i%P);
            for(int t:{q,p})if(t>=0){
                word[t/P]|=bit(t%P);flip(syn,side(k).image[t]);
            }
            e.enumerate(initial(mask),k,b,word,syn,excluded,1+(p>=0));
        }
        nodes+=e.visited;local+=e.words;
    }
#ifdef PLANTED
    check(false,"deleted orbit not detected");
#else
    cout<<nodes<<" slice states, "<<local<<" list visits: no mixed minimum through "<<W<<endl;
#endif
}
#endif
