#pragma once
#include "lifting.hpp"

// Enumerate several prescribed fibers modulo the unconstrained ones.
// profile >0: exact weight. profile 0: free. profile <0: even weights
// from 0 to the absolute value. Position lists use disjoint ordered pairs.
struct Sparse : Lifts {
    using Profile=std::array<int,3>;
    struct Node { Half h; int next; unsigned code; };
    std::vector<int> head;
    std::vector<Node> buckets;
    int bucket(Half h)const{return (h^(h>>32))&(head.size()-1);}
    void store(Half h,unsigned x,unsigned y){
        int i=bucket(h);
        buckets.push_back({h,head[i],(x<<12)|y});
        head[i]=int(buckets.size())-1;
    }
    // Index 0 is the empty pair; the others are in order of last bit.
    void use(Word& w,int i,int j)const{
        if(j)toggle(w,pairs[i][j-1]);
    }
    template<class Func>
    bool subsets(int i,int m,Func fn){
        const auto& p=pairs[i];
        check(p.size()<=4095,"pair indices");
        if(m<0 && !fn(0,0,0,0))return false;
        for(size_t a=0;a<p.size();a++){
            if((m<0||m==2)&&!fn(p[a].h,a+1,0,0))return false;
            if(m==2||m==-2)continue;
            for(size_t b=0;b<a&&p[b].b<p[a].a;b++){
                Half h=p[a].h^p[b].h;
                if(m!=6){
                    if(!fn(h,a+1,b+1,0))return false;
                }else for(size_t c=0;c<b&&p[c].b<p[b].a;c++)
                    if(!fn(h^p[c].h,a+1,b+1,c+1))return false;
            }
        }
        return true;
    }
    template<class Fn>
    bool duo(int i,int j,Fn fn){
        if(!fn(0,0,0))return false;
        const auto &a=pairs[i],&b=pairs[j];
        for(unsigned p=0;p<a.size();p++){
            if(!fn(a[p].h,p+1,0))return false;
            for(unsigned q=0;q<b.size();q++)
                if(!fn(a[p].h^b[q].h,p+1,q+1))return false;
        }
        for(unsigned q=0;q<b.size();q++)if(!fn(b[q].h,0,q+1))return false;
        return true;
    }
    // When a weight profile restricts all three fibers, one is exact
    // and the other two are both bounded by two. Otherwise one is free.
    bool match(const Word& d,Profile profile,int cap,Half budget=0){
        int mask=0,single=-1,unrestricted=-1;
        for(int j=0;j<3;j++){
            if(profile[j])mask|=1<<j;
            else unrestricted=j;
            if(profile[j]>0)single=j;
        }
        quotient(d,mask);
        if(dim>cap)return false;
        for(int i=0;i<3;i++)if(mask>>i&1)combinations(i);
        int a,b,c,e;
        bool twoLeft=false,twoRight=false;
        if(unrestricted<0){
            check(single>=0,"missing exact fiber");
            a=b=single;c=(single+1)%3;e=(single+2)%3;
            check(profile[c]==-2&&profile[e]==-2,"pair bounds");
            if(profile[single]==6){
                std::swap(a,c);std::swap(b,e);twoLeft=true;
            }else twoRight=true;
        }else{
            a=(unrestricted+1)%3;c=(unrestricted+2)%3;
            check(profile[a]&&profile[c],"two restrictions required");
            if(profile[a]==6||(profile[c]!=6&&pos[a].size()>pos[c].size()))
                std::swap(a,c);
            b=a;e=c;
        }
        check(profile[a]!=6,"table too wide");
        int n=(std::abs(profile[a])==2&&!twoLeft)?4096:(1<<18);
        head.assign(n,-1);buckets.clear();
        if(twoLeft){
            duo(a,b,[&](Half x,int j,int k){store(x,j,k);return true;});
        }else subsets(a,profile[a],[&](Half x,int j,int k,int){store(x,j,k);return true;});
        Half tries=0;
        auto meet=[&](Half key,int p,int q,int l){
            for(int t=head[bucket(key)];t>=0;t=buckets[t].next){
                auto hit=buckets[t];if(hit.h!=key)continue;
                if(budget&&++tries>budget)return false;
                Word x{};
                use(x,a,hit.code>>12);use(x,b,hit.code&4095);
                use(x,c,p);use(x,e,q);use(x,c,l);
                if(!heavy(x))return false;
            }
            return true;
        };
        if(twoRight)
            return duo(c,e,[&](Half key,int p,int q){return meet(key,p,q,0);});
        return subsets(c,profile[c],meet);
    }
    // Rank of residual constraints on the selected fibers, less
    // twice the remaining freedom. This is only a work estimate.
    int estimate(const Word& d,int mask){
        quotient(d,mask);
        int free=dim,n=0;
        for(int f=0;f<3;f++)if(mask>>f&1){
            n+=count(d[f]);add(f,d[f]);
        }
        return n-dim-free;
    }
};
