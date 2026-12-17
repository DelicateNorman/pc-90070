#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <utility>
#include <vector>

using Mask=__uint128_t;
using Half=uint64_t;
constexpr int P=91;
constexpr Mask all=(Mask(1)<<P)-1;
inline int count(Mask a){return std::popcount(Half(a))+std::popcount(Half(a>>64));}
inline int first(Mask a){
    return Half(a)?std::countr_zero(Half(a)):64+std::countr_zero(Half(a>>64));
}
inline Mask bit(int i){return Mask(1)<<i;}
inline Mask rotate(Mask a,int k){return ((a<<k)&all)|(a>>(P-k));}
inline void check(bool ok,const char *why){
    if(!ok){std::cerr<<why<<"\n";std::abort();}
}
using Offsets=std::array<std::array<std::vector<int>,7>,3>;
inline Offsets read_factor(const char* file){
    std::ifstream in(file);
    Offsets A;
    for(int a=0;a<3;a++)for(int i=0;i<7;i++){
        int k=-1;in>>k;
        check(k==2-(a==i),"factor shape");
        for(int j=0;j<k;j++){
            int v=-1;in>>v;check(0<=v&&v<P,"factor entry");
            A[a][i].push_back(v);
        }
    }
    std::string extra;
    check(!(in>>extra),"trailing input");
    return A;
}
