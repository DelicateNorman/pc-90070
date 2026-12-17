// Intersect supports of pending selector spaces to certify larger erasures.
#include "selectors.hpp"
#include <unordered_set>

namespace {
struct Hash {
    size_t operator()(Mask x)const{
        Half a=Half(x)^Half(x>>48);
        return a*0x9e3779b93c6ef37bULL;
    }
};
using Key=std::array<Mask,2>; // low and high nonzero elements
using Links=std::map<Key,List>;

// Each d-space is represented by the lexicographically first basis,
// chosen successively outside the previous span. At d=2 this list of
// spaces is used to build 3-spaces, at d=3 to build 4-spaces.
struct Faces {
    Links extensions;
    int dim;
    Half spaces=0;
    Mask vectors[8]{};
    void attach(int normal){
        // The elements are indexed by their coefficients in the basis.
        // The kernel of normal is a shared codimension-one subspace.
        List sub;
        Mask outside=vectors[normal&-normal];
        for(int i=1;i<(1<<dim);i++)if(std::popcount(unsigned(i&normal))%2==0)
            sub.push_back(vectors[i]);
        Key best{all,all};
        List lifts;
        for(int j=0;j<P;j++){
            Key k{all,0};
            Mask y=rotate(outside,j),z=y;
            for(Mask x:sub){
                Mask t=rotate(x,j);
                k[0]=std::min(k[0],t);
                k[1]=std::max(k[1],t);
                z=std::min(z,y^t);
            }
            if(k<best){lifts.clear();best=k;}
            if(k==best)lifts.push_back(z);
        }
        auto &v=extensions[best];
        v.insert(v.end(),lifts.begin(),lifts.end());
    }
    void enumerate(const List& L,Mask goal,int start,int depth,Mask covered){
        if(depth==dim){
            if(covered!=goal)return;
            spaces++;
            for(int j=1;j<(1<<dim);j++)attach(j);
            return;
        }
        check(depth>=0&&depth<=2,"invalid extension depth");
        int n=1<<depth;
        for(int i=start;i<int(L.size());i++){
            Mask u=L[i];
            bool least=true;
            for(int j=0;j<n;j++){
                Mask v=u^vectors[j];
                if(v<u){least=false;break;}
                vectors[n+j]=v;
            }
            if(least)enumerate(L,goal,i+1,depth+1,covered|u);
        }
    }
};
using Members=std::unordered_set<Mask,Hash>;
bool valid(const Members& allowed,Key line,Mask a,Mask b){
    Mask x=line[0],y=line[1];
    Mask common=x|y;
    // Three hyperplanes contain the entire common space. Two of
    // them are the parents. The third adjoins the sum of the lifts.
    if(!allowed.contains(common|(a^b)))return false;
    // A nonzero restriction of the normal to the common space.
    // Its kernel there is 0 (line) or one of the three lines (plane).
    for(Mask w:{x,y,x^y}){
        if(x==y&&w)continue;
        if(x!=y&&!w)continue;
        Mask t=w==x?y:x;
        for(Mask u:{a,a^t})for(Mask v:{b,b^t})
            if(!allowed.contains(w|u|v))return false;
    }
    return true;
}
}

int main(int argc,char** argv){
    check(argc==4,"extend parent-dimension input output");
    int d=std::stoi(argv[1]);
    check(d==2||d==3,"dimension");
    Selectors code(31);
    List input=load(argv[2]),output;
    Faces faces;faces.dim=d;
    Members allowed;
    allowed.reserve(input.size()*P);
    for(Mask h:input){
        for(int j=0;j<P;j++)allowed.insert(rotate(h,j));
        List vectors=code.inside(h);
        auto before=faces.spaces;
        faces.enumerate(vectors,h,1,0,0);
        check(faces.spaces>before,"no parent space on union");
    }
    std::vector<Key> keys;
    for(auto &[k,v]:faces.extensions){dedup(v);keys.push_back(k);}
    const Links& links=faces.extensions;
    Half tested=0,accepted=0;
    #pragma omp parallel reduction(+:tested,accepted)
    {
        List local;
        #pragma omp for schedule(dynamic)
        for(Key k:keys){
            const auto& L=links.at(k);
            for(size_t i=0;i<L.size();i++)for(size_t j=0;j<i;j++){
                tested++;
                if(!valid(allowed,k,L[i],L[j]))continue;
                accepted++;
                local.push_back(canonical(k[0]|k[1]|L[i]|L[j]));
            }
        }
        #pragma omp critical
        output.insert(output.end(),local.begin(),local.end());
    }
    dedup(output);
    save(argv[3],output);
    std::cout<<"parents "<<faces.spaces<<" common "<<keys.size()
             <<" pairs "<<tested<<" compatible "<<accepted<<" unions "<<output.size()<<std::endl;
}
