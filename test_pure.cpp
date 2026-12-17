// Controls use private in-memory test data.
#include "sparse.hpp"
#include "packing.hpp"
int main(){
    prepare();
    Kernel k;
    Sparse s;
    // Peeling uses the offsets. Two identical binomial fibers retain
    // a two-site word; a lone site cannot remain.
    auto saved=A;
    for(auto &row:A)row[4]=row[3];
    Word both{};both[3]=both[4]=bit(90);
    check(peel(both)&&wt(both)==2,"lost pair during peeling");
    both[4]=0;
    check(!peel(both),"missed singleton");
    A=saved;
    // The linear-algebra routines consume binary columns directly.
    for(int m:{2,4,6}){
        Word d{};d[1]=bit(m)-1;
        k.build(d);
        check(k.dim==0,"unexpected local relation");
        auto old=columns[1][m-1];
        Syn sum{};
        for(int j=0;j<m-1;j++)plusEq(sum,columns[1][j]);
        columns[1][m-1]=sum;
        k.build(d);
        check(k.dim==1 && !k.tiny(17),"missed kernel relation");
        if(m!=6)check(!s.single(1,m,d),"missed single-fiber relation");
        check(!s.match(d,{-2,m,-2},16),"missed triple-fiber relation");
        check(!s.match(d,{-4,m,0},16),"missed double-fiber relation");
        columns[1][m-1]=old;
    }
    auto old=columns[2][1];
    columns[2][1]=columns[0][0];
    plusEq(columns[2][1],columns[0][1]);
    plusEq(columns[2][1],columns[2][0]);
    Word d{};d[0]=d[2]=3;
    check(!s.match(d,{2,-2,-2},16),"missed two-fiber relation");
    check(!s.match(d,{-4,0,-4},16),"missed cross relation");
    columns[2][1]=old;
    // Eighteen degree <=2 truth tables, length 128. Before puncture
    // their minimum is 32. Removing the value at 127 shortens x0*x1.
    Packing p;
    for(int cut=0;cut<=1;cut++){
        k.clear();
        for(int m=0;m<128&&k.dim<18;m++)if(count(m)<=2){
            Word w{};
            for(int i=0;i<128-cut;i++)if((i&m)==m)w[i/P]|=bit(i%P);
            k.basis[k.dim++]=w;
        }
        check(k.tiny(18)==!cut,"enumeration at 31/32");
        check(p.exclude(k,64,4)==!cut,"packing at 31/32");
    }
    std::cout<<"Detected planted factor relations and distinguished 31 from 32"<<std::endl;
}
