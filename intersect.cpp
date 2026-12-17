#include "packing.hpp"
#include <string>

// Independently exhaust the intersections of the remaining families.
// Keep even duplicate relative rotations (e.g., from period-seven masks).
int main(int argc,char **argv){
    prepare();
    check(argc==3,"intersect first second");
    int r=std::stoi(argv[1]),s=std::stoi(argv[2]);
    check((r==1&&(s==0||s==2))||(r==0&&s==2),"row pair");
    List a;
    if(!r)a=load("m4a.bin");
    else{
        for(const auto& f:{"tail4b.bin","exactly6.bin","need8.bin"}){
            List v=load(f);a.insert(a.end(),v.begin(),v.end());
        }
        dedup(a);
    }
    List b=load(s?"m4c.bin":"m4a.bin");
    std::vector<Word> right;
    for(Mask h:b){
        Word v=domain(s,h);
        peel(v);
        for(int t=0;t<P;t++){
            Word u{};
            for(int j=0;j<7;j++)u[j]=rotate(v[j],t);
            right.push_back(u);
        }
    }
    Half tested=0,nontrivial=0,packed=0;
    int maximum=0;
    #pragma omp parallel reduction(+:tested,nontrivial,packed) reduction(max:maximum)
    {
        Kernel k;Packing p;
        #pragma omp for schedule(dynamic)
        for(Mask x:a){
            Word l=domain(r,x);
            peel(l);
            for(auto& z:right){
                tested++;
                Word d=intersect(l,z);
                if(!peel(d))continue;
                k.build(d);
                if(!k.dim)continue;
                nontrivial++;
                maximum=std::max(maximum,k.dim);
                packed+=k.dim>16;
                check(p.exclude(k,84,4),"unresolved intersection");
            }
        }
    }
    check(tested==a.size()*b.size()*P,"incomplete product");
    std::cout<<r<<","<<s<<" "<<a.size()<<" x "<<b.size()<<" x 91: "<<tested
             <<" intersections; positive dimension "<<nontrivial
             <<"; packed "<<packed<<"; max dimension "<<maximum<<std::endl;
}
