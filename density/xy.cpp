// Standalone finite-density XY sampler for beta=1/200 and mu=log(4).
// Uses floating point approximations to the probabilities in the proof.
// Direction order +x,-x,+y,-y,+t,-t. A positive label points outwards.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>
using std::array;
using std::vector;
using Edge=std::pair<int,int>;
constexpr double s=33./1600, A=s*s*s*s/(1-s), u=1./160000;
constexpr double pi=3.14159265358979323846;
constexpr array<double,6> rho={.05,.05,.05,.05,.1,.025};

struct Sampler {
    int L,V;
    std::mt19937_64 engine;
    double uniform(){ return (engine()>>11)*0x1p-53; }
    int geometric(double r){int k=0; while(uniform()<r) ++k; return k;}
    // Accept a single edge of multiplicity m with probability q_m/a^m.
    bool thin(int m) {
        assert(m>0);
        int k;
        do {
            k=geometric(u);
            double f=1;
            for(int j=2;j<=k;++j) f/=double(j)*j;
            if(uniform()<f) break;
        } while(true);
        if(m+k==1) return true;
        double f=1;
        for(int j=1;j<=m;++j) f/=k+j;
        return uniform()<f;
    }
    vector<array<int,6>> nb,labels;
    vector<char> removed,free_vertex,visited;
    vector<int> sign,charge;
    vector<double> angle;
    array<double,6> plus,neg,first;
    std::uint64_t proposed=0,closed=0,open=0,field_trials=0;
    Sampler(int l,std::uint64_t seed):L(l),V(L*L*L),engine(seed),
            nb(V),labels(V),removed(V),free_vertex(V),visited(V),
            sign(V),charge(V),angle(V) {
        assert(L>=4);
        for(int i=0;i<V;++i) {
            for(int d=0,h=1;d<6;d+=2,h*=L) {
                int x=(i/h)%L;
                nb[i][d]=i+h*(x==L-1 ? 1-L:1);
                nb[i][d+1]=i+h*(x==0 ? L-1:-1);
            }
        }
        double suffix=1;
        for(int d=5;d>=0;--d){
            plus[d]=rho[d]/(1-rho[d]);
            neg[d]=rho[d^1]/(1-rho[d^1]);
            first[d]=(plus[d]+neg[d])*suffix;
            suffix*=1+plus[d]+neg[d];
        }
        assert(suffix<2);
    }
    // Given a multiset of directed edges, choose a single deterministic
    // Euler tour from root. Input is known to come from a closed walk.
    static vector<int> canonical(vector<Edge> edges,int root) {
        vector<int> out,stack={root};
        while(!stack.empty()) {
            int x=stack.back();
            auto it=std::lower_bound(edges.begin(),edges.end(),Edge{x,-1});
            if(it==edges.end() || it->first!=x) {
                out.push_back(x); stack.pop_back();
            } else {
                stack.push_back(it->second); edges.erase(it);
            }
        }
        assert(edges.empty());
        std::reverse(out.begin(),out.end());
        return out;
    }
    // Return empty (vacuum at root), or the vertex set of the component.
    // Temporarily remove vertices for recursive partition-ratio tests.
    vector<int> choose(int root) {
        assert(!removed[root]);
        while(uniform()<A/(1+A)) {
            ++proposed;
            int m=4+geometric(s);
            vector<Edge> edges;
            vector<int> path={root};
            bool valid=true;
            for(int j=0;j<m;++j) {
                int r=int(uniform()*33);
                int d=(r<16 ? r/4 : (r<32 ? 4:5));
                int x=path.back(), y=nb[x][d];
                if(removed[y]) {valid=false;break;}
                edges.emplace_back(x,y); path.push_back(y);
            }
            if(!valid || path.back()!=root) continue;
            std::sort(edges.begin(),edges.end());
            for(int j=0;j<m;) {
                Edge e=edges[j];
                if(std::binary_search(edges.begin(),edges.end(),Edge{e.second,e.first})){
                    valid=false;break;
                }
                int count=1;
                while(j+count<m && edges[j+count]==e) ++count;
                if(!thin(count)){valid=false;break;}
                j+=count;
            }
            if(!valid || canonical(edges,root)!=path) continue;
            vector<int> vertices={root};
            removed[root]=true;
            for(int x:path) if(!removed[x]) {
                if(!choose(x).empty()){valid=false;break;}
                removed[x]=true; vertices.push_back(x);
            }
            for(int x:vertices) removed[x]=false;
            if(valid) return vertices;
        }
        return {};
    }
    void draw_closed() {
        std::fill(removed.begin(),removed.end(),false);
        std::fill(free_vertex.begin(),free_vertex.end(),false);
        for(int i=0;i<V;++i) if(!removed[i]) {
            auto C=choose(i);
            if(C.empty()) {removed[i]=true;free_vertex[i]=true;}
            else {++closed; for(int x:C) removed[x]=true;}
        }
    }
    // Select the first nonzero half-edge, then the suffix independently.
    void draw_label(int i){
        labels[i].fill(0);
        if(!free_vertex[i]) return;
        double r=uniform();
        int d=0;
        while(d<6 && r>=first[d]) {r-=first[d];++d;}
        if(d==6) return;
        int start=d;
        for(;d<6;++d) {
            double f=uniform()*(plus[d]+neg[d]+(d!=start));
            if(f<plus[d]) labels[i][d]=1+geometric(rho[d]);
            else if(f<plus[d]+neg[d]) labels[i][d]=-1-geometric(rho[d^1]);
        }
    }
    void base_angle(int i) {
        sign[i]=uniform()<.5 ? 1:-1;
        angle[i]=2*pi*uniform();
    }
    // Regenerate only charged vertices using rejection.
    void tilt(const vector<int>& charged) {
        for(;;) {
            ++field_trials;
            double phase=0,amp=1;
            for(int i:charged){
                base_angle(i);
                int n=charge[i];
                double a=std::pow(1./3,std::abs(n));
                double h=2*a/(1-a*a*a*a);
                if(sign[i]*n>0) h*=-a*a;
                amp*=h;
                phase+=n*angle[i];
            }
            assert(2*std::abs(amp)<1);
            if(uniform()<.5+amp*std::cos(phase)) return;
        }
    }
    // rb[t] = count of temporal ratios whose conditional expectation is 1.
    // t=0 for z_(i+t)/z_i, t=1 for the reciprocal.
    array<int,2> draw_open() {
        array<int,2> rb={0,0};
        for(int i=0;i<V;++i) {
            draw_label(i); base_angle(i); visited[i]=false;
        }
        vector<int> C,charged;
        for(int i=0;i<V;++i) if(!visited[i]) {
            C.clear(); charged.clear();
            C.push_back(i); visited[i]=true;
            bool valid=true;
            for(std::size_t j=0;j<C.size();++j) {
                int x=C[j];
                int div=0;
                for(int d=0;d<6;++d) {
                    int n=labels[x][d];
                    if(!n) continue;
                    div+=n;
                    int y=nb[x][d];
                    if(labels[y][d^1]!=-n) valid=false;
                    else if(!visited[y]) {C.push_back(y);visited[y]=true;}
                }
                charge[x]=div;
                if(div) charged.push_back(x);
            }
            if(!valid || charged.empty()) continue;
            assert(charged.size()>=2);
            for(int x:C) for(int n:labels[x]) if(n>0 && !thin(n)) valid=false;
            if(!valid) continue;
            ++open;
            tilt(charged);
            if(charged.size()==2) {
                int x=charged[0],y=charged[1];
                if(charge[x]<0) std::swap(x,y);
                if(charge[x]==1) {
                    if(nb[x][4]==y) ++rb[0];
                    if(nb[x][5]==y) ++rb[1];
                }
            }
        }
        return rb;
    }
    void run(int id) {
        auto begin=std::clock();
        proposed=closed=open=field_trials=0;
        draw_closed();
        auto rb=draw_open();
        array<double,2> re={},im={},sq={};
        for(int i=0;i<V;++i){
            int j=nb[i][4];
            double c=std::cos(angle[j]-angle[i]),t=std::sin(angle[j]-angle[i]);
            double r=sign[i]==sign[j] ? 1 : (sign[j]==1 ? 9 : 1./9);
            re[0]+=r*c; im[0]+=r*t; sq[0]+=r*r;
            re[1]+=c/r; im[1]-=t/r; sq[1]+=1/(r*r);
        }
        double elapsed=(std::clock()-begin)/double(CLOCKS_PER_SEC);
        std::cout<<L<<','<<id<<','<<elapsed<<','<<proposed<<','<<closed<<','<<open<<','<<field_trials;
        for(int t=0;t<2;++t)
            std::cout<<','<<rb[t]<<','<<re[t]/V<<','<<im[t]/V<<','<<sq[t]/V;
        std::cout<<'\n';
    }
};
int main(int argc,char **argv) {
    if(argc!=4) throw std::runtime_error("Usage: xy L replicates seed");
    int L=std::stoi(argv[1]),count=std::stoi(argv[2]);
    if(L<4 || L>512 || count<1) throw std::runtime_error("Require 4<=L<=512, replicates>=1");
    Sampler sampler(L,std::stoull(argv[3]));
    std::cout<<std::setprecision(14)
        <<"L,id,cpu,proposals,closed,open,trials,rb0,re0,im0,sq0,rb1,re1,im1,sq1\n";
    for(int k=0;k<count;++k) sampler.run(k);
}
