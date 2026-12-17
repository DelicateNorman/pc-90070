#include "packing.hpp"
#include <string>

int main(int argc,char**argv){
    check(argc==6,"pack row input output cap groups");
    prepare();
    int r=std::stoi(argv[1]),cap=std::stoi(argv[4]),need=std::stoi(argv[5]);
    check(0<=r&&r<3,"row");
    List bank=load(argv[2]),left;
    #pragma omp parallel
    {
        Kernel k;
        Packing p;
        List pending;
        #pragma omp for schedule(dynamic,4)
        for(Mask h:bank){
            auto u=domain(r,h);
            if(!peel(u))continue;
            k.build(u);
            if(!p.exclude(k,cap,need))pending.push_back(h);
        }
        #pragma omp critical
        left.insert(left.end(),pending.begin(),pending.end());
    }
    dedup(left);save(argv[3],left);
    std::cout<<argv[2]<<": "<<bank.size()<<" -> "<<left.size()<<std::endl;
}
