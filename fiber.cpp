#include "lifting.hpp"
int main(int argc,char** argv){
    check(argc==5,"fiber row weight input output");
    int r=std::stoi(argv[1]),m=std::stoi(argv[2]);
    check(0<=r&&r<3&&(m==2||m==4),"parameters");
    prepare();
    List v=load(argv[3]),out;
    #pragma omp parallel
    {
        Lifts solver;
        List local;
        #pragma omp for schedule(dynamic,16)
        for(Mask h:v){
            Word d=domain(r,h);
            if(peel(d)&&!solver.single(r,m,d))local.push_back(h);
        }
        #pragma omp critical
        out.insert(out.end(),local.begin(),local.end());
    }
    dedup(out);save(argv[4],out);
    std::cout<<"row "<<r<<" m="<<m<<" "<<v.size()<<" -> "<<out.size()<<std::endl;
}
