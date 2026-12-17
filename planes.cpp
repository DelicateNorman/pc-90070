#include "selectors.hpp"
#include <string>
using Key=uint32_t;
constexpr Key lowMask=(1u<<31)-1;
Key key(Mask x){return x&lowMask;}

// Choose a first selector from the earliest of 64 batches represented
// in the plane. Test the remaining two in low-key order. Every batch
// contains whole cyclic orbits.
int main(int argc,char**argv){
    check(argc==2,"planes row");
    prepare();
    int r=std::stoi(argv[1]);
    check(0<=r&&r<3,"row");
    std::string index=argv[1];
    List bank=load("planes"+index+".bin");
    size_t batch=(bank.size()+63)/64;
    List orbit,answers;
    std::vector<Half> member(1u<<25);
    std::vector<Key> keys;
    Half tests=0;
    check(!bank.empty(),"empty selector batch");
    Selectors selectors(31);
    for(int g=63;g>=0;g--){
        size_t start=batch*g,stop=std::min(bank.size(),start+batch);
        if(start>=stop)continue;
        for(size_t i=start;i<stop;i++){
            Mask x=bank[i];
            for(int j=0;j<P;j++){
                Mask v=rotate(x,j);
                if(j&&v==x)break;
                Key h=key(v);
                check(h!=0,"zero selector");
                Half b=Half(1)<<(h%64);
                if(member[h/64]&b)continue;
                member[h/64]|=b;
                orbit.push_back(v);
            }
        }
        std::sort(orbit.begin(),orbit.end(),[](Mask u,Mask v){return key(u)<key(v);});
        keys.resize(orbit.size());
        for(size_t j=0;j<keys.size();j++)keys[j]=key(orbit[j]);
        #pragma omp parallel reduction(+:tests)
        {
            Kernel solver;
            List local;
            #pragma omp for schedule(dynamic)
            for(size_t i=start;i<stop;i++){
                Mask x=bank[i];
                Key a=key(x);
                for(size_t j=0;j<keys.size();j++){
                    Key y=keys[j],z=y^a;
                    if(y>=z||!(member[z/64]>>(z%64)&1))continue;
                    tests++;
                    Mask h=x|orbit[j];
                    Word d=domain(r,h);
                    if(!peel(d))continue;
                    solver.build(d);
                    if(!solver.tiny(11))local.push_back(canonical(h));
                }
            }
            #pragma omp critical
            answers.insert(answers.end(),local.begin(),local.end());
        }
    }
    dedup(answers);
    save("leftplane"+index+".bin",answers);
    std::cout<<"row "<<r<<" translated "<<keys.size()<<" candidates "<<tests
             <<" remaining "<<answers.size()<<std::endl;
}
