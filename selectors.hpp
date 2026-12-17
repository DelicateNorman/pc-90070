#pragma once
#include "pure.hpp"

// Five cyclic subspaces. These polynomial factors correspond to the
// 4,7,1,2,0 choices of Hu and Zhang's code12 mask generator.
struct Selectors {
    List part[5],gen;
    int k;
    static Mask divide(unsigned h){
        Mask a=bit(P)|1,g=0;
        int i=std::bit_width(h)-1;
        for(int j=P;j>=i;j--)if(a&bit(j)){
            a^=Mask(h)<<(j-i);g|=bit(j-i);
        }
        check(a==0,"remainder");
        return g;
    }
    explicit Selectors(int length){
        k=0;
        unsigned hs[]={
          (1<<12)|(1<<9)|(1<<8)|(1<<7)|(1<<6)|(1<<4)|1,
          (1<<12)|(1<<11)|(1<<9)|(1<<6)|(1<<5)|(1<<4)|(1<<3)|2|1,
          11,13,3};
        for(unsigned h:hs){
            Mask seed=divide(h);
            for(int i=0;i<std::bit_width(h)-1;i++){
                part[k].push_back(rotate(seed,i));gen.push_back(rotate(seed,i));
            }
            k++;
            if(int(gen.size())==length)break;
        }
        check(int(gen.size())==length,"selector dimension");
        // The low bits give an injective key on this direct sum.
        check(length==27||length==31,"key width");
        Mask b[P]{};
        for(Mask a:gen){
            while(a&&first(a)<length&&b[first(a)])a^=b[first(a)];
            check(a&&first(a)<length,"dependent low keys");
            b[first(a)]=a;
        }
        for(auto h:gen){
            Mask a=rotate(h,1);
            while(a&&first(a)<length)a^=b[first(a)];
            check(!a,"lost a translate");
        }
    }
    List cover()const{
        List S;
        for(int i=0;i<k;i++){
            List block{0};
            for(Mask v:part[i]){
                size_t n=block.size();
                for(size_t j=0;j<n;j++)block.push_back(block[j]^v);
            }
            std::sort(block.begin(),block.end());
            for(Mask v:part[i])
                check(std::binary_search(block.begin(),block.end(),rotate(v,1)),"part not cyclic");
            List reps;
            for(Mask h:block)if(h&&canonical(h)==h)reps.push_back(h);
            List next;
            next.reserve(S.size()*block.size()+reps.size());
            for(Mask h:block)for(Mask x:S)next.push_back(x^h);
            next.insert(next.end(),reps.begin(),reps.end());
            S.swap(next);
        }
        return S;
    }
    List inside(Mask h)const{
        List L{0};
        Mask row[P]{};
        for(Mask x:gen){
            while(x&~h){
                int j=first(x&~h);
                if(!row[j]){row[j]=x;break;}
                x^=row[j];
            }
            if((x&~h)==0){
                size_t m=L.size();
                for(size_t i=0;i<m;i++)L.push_back(x^L[i]);
            }
        }
        std::sort(L.begin(),L.end());
        return L;
    }
};
