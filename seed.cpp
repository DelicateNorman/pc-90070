#include "selectors.hpp"
#include <string>

int main(){
    prepare();
    for(int n:{27,31}){
        List v=Selectors(n).cover();
        const bool pure=n==27;
        Mask ignore=0;
        for(int i=0;i<P;i+=7)ignore|=bit(i);
        size_t m=v.size()*(pure?7:3);
        List deferred[3];
        int nonempty=0;
        #pragma omp parallel reduction(+:nonempty)
        {
            Kernel k;
            List part[3];
            #pragma omp for schedule(dynamic,256)
            for(size_t i=0;i<m;i++){
                int r=pure?0:int(i%3);
                Mask h=pure?(rotate(v[i/7],i%7)&~ignore):v[i/3];
                Word u=domain(r,h);
                if(pure)u[0]=u[1]=u[2]=0;
                if(!peel(u))continue;
                k.build(u);
                if(pure&&k.dim){
                    check(k.dim==1&&wt(k.basis[0])==99,"exception at 27");
                    nonempty++;
                }
                if(!k.tiny(17))part[r].push_back(h);
            }
            #pragma omp critical
            for(int r=0;r<3;r++)deferred[r].insert(deferred[r].end(),part[r].begin(),part[r].end());
        }
        std::cout<<n<<" generators: "<<m<<" tests"<<std::endl;
        if(pure){
            check(m==10324447&&nonempty==1&&deferred[0].empty(),"zero monomial case");
        }else for(int r=0;r<3;r++){
            auto &h=deferred[r];std::sort(h.begin(),h.end());
            save("bad"+std::to_string(r)+".bin",h);
            std::cout<<"row "<<r<<": deferred "<<h.size()<<std::endl;
        }
    }
}
