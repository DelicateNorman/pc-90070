#pragma once
#include "pure.hpp"

// Prove that a shortened kernel has no nonzero word of weight <=31
// using disjoint sets of coordinates on which projection is bijective.
// Return false (defer) if our computational budget is insufficient.
struct Packing {
    static constexpr int limit=84, maxSets=12;
    struct Row {
        Half a[6];
        void add(const Row &b){
            for(int i=0;i<6;i++)a[i]^=b.a[i];
        }
        bool possible()const{
            int w=0;
            for(auto y:a)w+=std::popcount(y);
            return w<=31;
        }
    };
    Row mat[limit], sets[maxSets][limit];
    int k;
    void compress(const Kernel& K){
        Word active{};
        for(int i=0;i<k;i++)for(int j=0;j<7;j++)active[j]|=K.basis[i][j];
        int size=wt(active);
        check(size<=384,"packed length");
        int pos[7][P];
        for(int j=0;j<7;j++)for(Mask t=active[j];t;t&=t-1)
            pos[j][first(t)]=--size;
        for(int i=0;i<k;i++){
            mat[i]={};
            for(int j=0;j<7;j++)for(Mask t=K.basis[i][j];t;t&=t-1){
                int z=pos[j][first(t)];
                mat[i].a[z/64]|=Half(1)<<(z%64);
            }
        }
    }
    // Return one representation in systematic form; erase exactly
    // the pivot columns from the set of available positions.
    bool basis(std::array<int,384>& order,int &start,Row* out){
        int taken=0,cols[limit];
        for(int j=start;j<int(order.size())&&taken<k;j++){
            int x=order[j],b=x/64;
            Half u=Half(1)<<(x%64);
            int pivot=taken;
            while(pivot<k&&!(mat[pivot].a[b]&u))pivot++;
            if(pivot==k)continue;
            std::swap(mat[taken],mat[pivot]);
            for(int i=0;i<k;i++)
                if(i!=taken&&(mat[i].a[b]&u))mat[i].add(mat[taken]);
            cols[taken++]=x;
            std::swap(order[start++],order[j]);
        }
        if(taken<k)return false;
        for(int j=0;j<k;j++){
            out[j]=mat[j];
            for(int i=0;i<k;i++){
                int x=cols[i];
                check(((out[j].a[x/64]>>(x%64))&1)==(j==i),"not systematic");
            }
        }
        return true;
    }
    // A packed sum is rejected as heavy immediately if 128 bits
    // already contain more than 31 ones.
    template<int L>
    bool heavy(const Row* rows,Row v,int stop)const{
        for(int i=0;i<stop;i++){
            if constexpr(L==1){
                if(std::popcount(v.a[0]^rows[i].a[0])+
                   std::popcount(v.a[1]^rows[i].a[1])>31)continue;
            }
            Row w=v;w.add(rows[i]);
            if(w.possible())return false;
            if constexpr(L>1)if(!heavy<L-1>(rows,w,i))return false;
        }
        return true;
    }
    bool exclude(const Kernel& K,int cap=64,int need=5){
        k=K.dim;
        if(k<=16)return K.tiny(16);
        if(k>cap||k>limit)return false;
        compress(K);
        std::array<int,384> order;
        std::iota(order.begin(),order.end(),0);
        // Fixed ordering, only affects running time.
        unsigned state=71100;
        for(unsigned i=order.size();i>1;--i){
            state^=state<<13;state^=state>>17;state^=state<<5;
            std::swap(order[i-1],order[state%i]);
        }
        int h=0,pos=0;
        while(h<maxSets&&basis(order,pos,sets[h]))h++;
        if(h<need)return false;
        int sum=0;
        for(int i=0;i<h;i++){
            int d=(32+i)/h-1;
            sum+=d+1;
            bool ok=false;
            switch(d){
                case 1:ok=heavy<1>(sets[i],{},k);break;
                case 2:ok=heavy<2>(sets[i],{},k);break;
                case 3:ok=heavy<3>(sets[i],{},k);break;
                case 4:ok=heavy<4>(sets[i],{},k);break;
                case 5:ok=heavy<5>(sets[i],{},k);break;
                case 6:ok=heavy<6>(sets[i],{},k);break;
                case 7:ok=heavy<7>(sets[i],{},k);break;
                default:return false;
            }
            if(!ok)return false;
        }
        check(sum==32,"budget not covered");
        return true;
    }
};
