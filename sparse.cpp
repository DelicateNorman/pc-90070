#include "sparse.hpp"
#include <string>

// Generic sparse projections and terminal checks. The terminal phases
// abort unless the entire specified set passes.
using Profile=Sparse::Profile;
int choose(Sparse& s,const Word& u,int m,Profile& w){
    int best=-1000;
    for(int skip=0;skip<3;skip++){
        if(m==5&&skip!=1)continue;
        if(m==6&&skip==1)continue;
        int gain=s.estimate(u,7^(1<<skip));
        if(gain>best){
            best=gain;w={-4,m==5?0:m,-4};w[skip]=0;
        }
    }
    return best;
}
bool verify(Sparse& s,int mode,int r,Word u){
    if(!peel(u))return true;
    Profile w{-2,-2,-2};
    if(mode==2){
        w[r]=2;
        return s.estimate(u,7)>=20&&s.match(u,w,10);
    }
    if(mode==4||mode==5||mode==6){
        check(r==1,"second row");
        if(choose(s,u,mode,w)<16)return false;
        return s.match(u,w,10,mode==6?10000000:5000000);
    }
    if(mode==14||mode==16||mode==18){
        w[r]=(mode==18?0:mode-10);
        return s.match(u,w,16);
    }
    check(false,"sparse mode");
    return false;
}
void finish(){
    List hard[3];
    for(int r=0;r<3;r++)hard[r]=load("cap"+std::to_string(r)+".bin");
    Half allcases=0;
    for(int r=0;r<3;r++){
        Profile w{-2,-2,-2};w[r]=2;
        #pragma omp parallel reduction(+:allcases)
        {
            Sparse s;
            #pragma omp for schedule(dynamic)
            for(Mask h:hard[r]){
                Word u=domain(r,h);
                for(int j=0;j<3;j++)if(r!=j)u[j]=0;
                check(!peel(u)||s.match(u,w,16),"one active fiber");
                allcases++;
            }
            for(int j=r+1;j<3;j++){
                #pragma omp for schedule(dynamic)
                for(size_t i=0;i<hard[r].size()*hard[j].size();i++){
                    Word a=domain(r,hard[r][i/hard[j].size()]);
                    for(int t=0;t<P;t++){
                        Word u=intersect(a,domain(j,rotate(hard[j][i%hard[j].size()],t)));
                        check(!peel(u)||s.match(u,w,16),"two active fibers");
                        allcases++;
                    }
                }
            }
        }
    }
    std::cout<<"small-fiber tail: "<<allcases<<" cases passed"<<std::endl;
}
int main(int argc,char**argv){
    prepare();
    if(argc==1){finish();return 0;}
    check(argc==5,"sparse mode row input output");
    int m=std::stoi(argv[1]),r=std::stoi(argv[2]);
    check(r>=0&&r<3,"row");
    List input=load(argv[3]),deferred;
    #pragma omp parallel
    {
        Sparse s;
        List local;
        #pragma omp for schedule(dynamic)
        for(Mask h:input)
            if(!verify(s,m,r,domain(r,h)))local.push_back(h);
        #pragma omp critical
        deferred.insert(deferred.end(),local.begin(),local.end());
    }
    dedup(deferred);
    std::cout<<argv[3]<<" mode "<<m<<": "<<input.size()<<" -> "<<deferred.size()<<std::endl;
    if(m>=10)check(deferred.empty(),"unfinished sparse check");
    else save(argv[4],deferred);
}
