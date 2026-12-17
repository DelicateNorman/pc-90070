#pragma once
#include "pure.hpp"

// Columns of free fibers have already been inserted into the kernel
// builder. Project a new column to its quotient, and keep the matching
// correction on the free fibers. Equal tags are necessary for two
// groups to cancel modulo the free columns. Use of a compressed
// linear tag can only introduce extra trials.
struct Lifts:Kernel {
    Half tag[273];
    Word repr[273];
    std::vector<int> pos[3];
    void variable(int f,int t){
        int q=f*P+t;
        Syn x=columns[f][t];
        Word v{};v[f]=bit(t);
        Half y=0;
        for(int r=0;r<3;r++)while(x[r]){
            int j=first(x[r]);
            if(stamp[r][j]==epoch){
                plusEq(x,piv[r][j]);plusEq(v,orig[r][j]);
            }else{
                x[r]^=bit(j);
                Half a=1+r*P+j;
                a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
                a=(a^(a>>27))*0x94d049bb133111ebULL;
                y^=a^(a>>31);
            }
        }
        tag[q]=y;repr[q]=v;pos[f].push_back(q);
    }
    // mask specifies which of the first three fibers are enumerated.
    void quotient(const Word& d,int mask){
        clear();
        for(int f=0;f<7;f++)if(!(mask>>f&1))add(f,d[f]);
        for(int f=0;f<3;f++)if(mask>>f&1){
            pos[f].clear();
            for(Mask t=d[f];t;t&=t-1)variable(f,first(t));
        }
    }
    struct Two {Half h;int a,b;};
    using Pairs=std::vector<Two>;
    Pairs pairs[3];
    void combinations(int f){
        Pairs& a=pairs[f];a.clear();
        for(int i:pos[f])for(int j:pos[f]){
            if(j==i)break;
            a.push_back({tag[j]^tag[i],j,i});
        }
    }
    void toggle(Word& w,const Two& a)const{
        plusEq(w,repr[a.a]);plusEq(w,repr[a.b]);
    }
    // Account for ALL lifts. A hash collision is permitted to retain a case.
    bool heavy(Word w)const{
        check(dim<=20,"affine lift cap");
        if(light(w))return false;
        for(unsigned i=1;i<(1u<<dim);i++){
            plusEq(w,basis[std::countr_zero(i)]);
            if(light(w))return false;
        }
        return true;
    }
    bool single(int r,int size,const Word& d){
        quotient(d,1<<r);
        if(dim>(size==2?10:5))return false;
        if(size==2){
            for(int i:pos[r])for(int j:pos[r]){
                if(j==i)break;
                if(tag[i]!=tag[j])continue;
                Word w=repr[i];plusEq(w,repr[j]);
                if(!heavy(w))return false;
            }
        }else{
            check(size==4,"fiber weight");
            combinations(r);
            auto &p=pairs[r];
            std::sort(p.begin(),p.end(),[](const auto& a,const auto& b){return a.h<b.h;});
            for(size_t i=0;i<p.size();i++)for(size_t j=i+1;j<p.size()&&p[i].h==p[j].h;j++){
                if(p[i].b>=p[j].a&&p[j].b>=p[i].a)continue;
                Word w{};toggle(w,p[i]);toggle(w,p[j]);
                if(!heavy(w))return false;
            }
        }
        return true;
    }
};
