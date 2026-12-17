#pragma once
#include "base.hpp"
#include <omp.h>
#include <string>
#include <numeric>
#include <limits>
#include <map>
#include <set>
#include <tuple>

// Coordinates of a slice, and its three outputs.
using Word=std::array<Mask,7>;
using Syn=std::array<Mask,3>;
using List=std::vector<Mask>;
inline Offsets A;
inline Syn columns[7][P];

inline void prepare(){
    A=read_factor("run/factor.txt");
    for(int j=0;j<7;j++)for(int t=0;t<P;t++)for(int k=0;k<3;k++)
        for(int a:A[k][j])columns[j][t][k]|=bit((t+P-a)%P);
}
template<size_t N>
inline void plusEq(std::array<Mask,N>& a,const std::array<Mask,N>& b){
    for(size_t j=0;j<N;j++)a[j]^=b[j];
}
inline int wt(const Word& u){
    int n=0;
    for(auto v:u)n+=count(v);
    return n;
}
inline bool light(const Word& u){
    int n=0;
    for(auto v:u)if((n+=count(v))>31)return false;
    return n>0;
}
inline Syn syndrome(const Word& w){
    Syn h{};
    for(int j=0;j<7;j++)for(Mask v=w[j];v;v&=v-1)
        plusEq(h,columns[j][first(v)]);
    return h;
}
// A 1 in erased denotes a forbidden output time.
inline Word domain(int r,Mask erased){
    Word d{};
    for(int j=0;j<7;j++){
        Mask removed=0;
        for(int a:A[r][j])removed|=rotate(erased,a);
        d[j]=all^removed;
    }
    return d;
}
inline Word intersect(Word a,const Word& b){
    for(int i=0;i<7;i++)a[i]&=b[i];
    return a;
}

// If an output time has a single remaining incident site, its bit is zero.
inline bool peel(Word& d){
    for(;;){
        bool finished=true;
        for(int r=2;r>=0;r--){
            Mask any=0,twice=0;
            for(int j=0;j<7;j++)for(int s:A[r][j]){
                Mask v=rotate(d[j],P-s);
                twice|=any&v;
                any|=v;
            }
            if(!any)return false; // every column has an incidence in each output
            if(any==twice)continue;
            finished=false;
            for(int j=0;j<7;j++)for(int s:A[r][j])
                d[j]&=~rotate(any^twice,s);
        }
        if(finished)return true;
    }
}

// Incremental column elimination. Reduce at the first nonzero coordinate,
// carrying a preimage throughout. Each dependent column adds a kernel
// generator with that column as its last (in insertion order) nonzero bit.
struct Kernel {
    Syn piv[3][P];
    Word orig[3][P],basis[7*P];
    unsigned stamp[3][P]{},epoch=0;
    int dim=0;
    void clear(){check(++epoch!=0,"elimination count");dim=0;}
    void insert(int f,int t){
        Syn x=columns[f][t];Word w{};w[f]=bit(t);
        for(int r=0;r<3;r++)while(x[r]){
            int b=first(x[r]);
            if(stamp[r][b]!=epoch){
                stamp[r][b]=epoch;
                piv[r][b]=x;
                orig[r][b]=w;
                return;
            }
            plusEq(x,piv[r][b]);plusEq(w,orig[r][b]);
        }
        basis[dim++]=w;
    }
    void add(int f,Mask mask){
        for(;mask;mask&=mask-1)insert(f,first(mask));
    }
    void build(const Word& d){
        clear();
        for(int j=0;j<7;j++)add(j,d[j]);
    }
    bool tiny(int limit)const{
        if(dim>limit)return false;
        Word w{};
        for(unsigned i=1;i<(1u<<dim);i++){
            plusEq(w,basis[std::countr_zero(i)]);
            if(light(w))return false;
        }
        return true;
    }
};

inline Mask canonical(Mask x){
    Mask best=x;
    for(int t=1;t<P;t++)best=std::min(best,rotate(x,t));
    return best;
}
inline void dedup(List& v){
    std::sort(v.begin(),v.end());
    v.erase(std::unique(v.begin(),v.end()),v.end());
}
inline void save(const std::string& file,const List& v){
    std::ofstream f("run/"+file,std::ios::binary);
    if(!v.empty())f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(Mask));
    f.close();check(bool(f),"write");
}
inline List load(const std::string& file){
    std::ifstream f("run/"+file,std::ios::binary|std::ios::ate);
    auto size=std::streamoff(f.tellg());
    check(size>=0&&size%16==0,"mask file size");
    List v(size/16);
    f.seekg(0);
    if(size)f.read(reinterpret_cast<char*>(v.data()),size);
    check(bool(f),"read");
    for(Mask h:v)check(h&&h<=all,"bad selector mask");
    return v;
}
