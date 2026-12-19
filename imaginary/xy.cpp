// Imaginary-coupling cubic XY. Use C++17. See proof.md for the exact real-arithmetic sampler.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using C = std::complex<double>;
constexpr double tau = 6.283185307179586476925286766559;
constexpr double kappa = 0.125;
constexpr double a = 9*kappa*kappa;

struct Grid {
    int L,V;
    std::vector<std::array<int,6>> nb;
    std::vector<int> even,odd;
    explicit Grid(int size):L(size),V(L*L*L),nb(V) {
        if (L<4 || L%2) throw std::invalid_argument("even L >= 4");
        for (int i=0;i<V;++i) {
            int sum=0, u=1;
            for (int j=0;j<3;++j,u*=L) {
                const int x=i/u%L;
                sum+=x;
                nb[i][2*j]=i+u*(x==L-1 ? 1-L : 1);
                nb[i][2*j+1]=i+u*(x==0 ? L-1 : -1);
            }
            (sum%2 ? odd : even).push_back(i);
        }
    }
};

struct Draw {
    const Grid& g;
    std::mt19937_64 rng;
    std::unordered_map<std::uint64_t,double> cache;
    std::vector<double> coeff{1.};
    std::vector<C> z;
    long long nodes=0, trials=0, events=0, angles=0;
    int depth=0;
    Draw(const Grid& grid,std::uint64_t seed):g(grid),rng(seed),z(g.V) {}
    double unif(){return std::generate_canonical<double,53>(rng);}
    int pick(int n){return std::uniform_int_distribution<int>(0,n-1)(rng);}
    double ck(int k) {
        while (int(coeff.size())<k) {
            int n=int(coeff.size());
            double b=0;
            for (int i=0;i<n;++i) b+=coeff[i]*coeff[n-1-i];
            coeff.push_back(b/(n+1));
        }
        return coeff[k-1];
    }
    double at(int site,std::uint64_t back) {
        const auto id=back*g.V+site;
        const auto it=cache.find(id);
        if(it!=cache.end()) return it->second;
        ++nodes;
        depth=std::max(depth,int(back));
        for (;;) {
            ++trials;
            double v=tau*unif();
            int ne=std::poisson_distribution<int>((10./3)*a+2*a*a/(1-a))(rng);
            bool ok=true;
            for (int j=0;j<ne && ok;++j) {
                ++events;
                const int center=g.nb[site][pick(6)];
                const auto &nb=g.nb[center];
                double phase=0;
                if (unif()*((10./3)*a+2*a*a/(1-a))<(10./3)*a) {
                    int w;
                    do {w=nb[pick(6)];} while (w==site);
                    phase=v-at(w,back+(w>site));
                } else {
                    int k=2;
                    while (unif()<a) ++k;
                    std::vector<int> word(2*k);
                    const int fixed=pick(2*k);
                    int mult=0, net=0;
                    for (int l=0;l<2*k;++l) {
                        word[l]=l==fixed ? site : nb[pick(6)];
                        if (word[l]==site) {++mult; net+=l<k?1:-1;}
                    }
                    if (!net || unif()*mult>=2*ck(k)) continue;
                    for (int l=0;l<2*k;++l) {
                        const int w=word[l];
                        phase+=(l<k?1:-1)*(w==site ? v : at(w,back+(w>site)));
                    }
                }
                if (2*unif()<1+std::cos(phase)) ok=false;
            }
            if (ok) {cache.emplace(id,v);return v;}
        }
    }
    // Conditional lift. Branch + at radius 3, branch - at radius 1/3.
    C lift(C field) {
        double t=kappa*std::abs(field);
        double alpha=std::arg(field);
        bool plus=pick(2)==1;
        double den=std::cyl_bessel_j(0,t);
        for (;;) {
            ++angles;
            double phi=tau*unif();
            double h=1, p=3.;
            // The omitted density tail from n=13 is < 2e-20.
            for(int n=1;n<=12;++n,p*=3) {
                double s=(n%2 ? -1. : 1.);
                h+=4*std::cyl_bessel_j(n,t)*std::cos(n*(tau/4-phi))/(den*(p+s/p));
            }
            if (!(h>0 && h<2)) throw std::runtime_error("density");
            if (2*unif()<h) return std::polar(plus?3.:1./3.,alpha+phi+(plus?0:tau/2));
        }
    }
    void sample() {
        cache.clear();
        for(int x:g.even) z[x]=std::polar(1.,at(x,0));
        for(int y:g.odd) {
            C h=0;
            for(int x:g.nb[y]) h+=z[x];
            z[y]=lift(h);
        }
    }
};

struct Stats {
    C sum{};
    double square=0;
    void add(C z) {sum+=z;square+=std::norm(z);}
    void print(int n) const {
        C m=sum/double(n);
        double v=(square-n*std::norm(m))/(n-1);
        std::cout<<','<<m.real()<<','<<m.imag()<<','<<v<<','<<std::sqrt(v/n);
    }
};

C bond(C a,C b) {return .5*(a/b+b/a);}

void experiment(int L,int n) {
    auto start=std::chrono::steady_clock::now();
    Grid g(L);
    Draw q(g,931710+L);
    Stats e,s,avg;
    for(int t=0;t<n;++t) {
        q.sample();
        e.add(bond(q.z[0],q.z[1]));
        s.add(bond(q.z[0],q.z[1+L]));
        C a0=0;
        for(int x:g.even) for(int y:g.nb[x]) a0+=bond(q.z[x],q.z[y]);
        avg.add(a0/(3.*g.V));
    }
    double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    double u=double(n)*g.V;
    std::cout<<L<<','<<g.V<<','<<n<<','<<sec<<','<<sec*1e6/u<<','<<q.nodes/u<<','<<q.trials/u
             <<','<<q.events/u<<','<<q.angles/u<<','<<q.depth;
    e.print(n);s.print(n);avg.print(n);std::cout<<std::endl;
}

int main() {
    std::cout<<std::setprecision(11)<<"L,V,draws,seconds,us_site,nodes_site,trials_site,events_site,angles_site,max_back";
    for(auto name:{"bond","diagonal","average"}) for(auto moment:{"re","im","var","se"})
        std::cout<<','<<name<<'_'<<moment;
    std::cout<<std::endl;
    for(auto p:std::vector<std::pair<int,int>>{{4,16000},{8,2048},{12,600},{16,300},{24,100},{32,60},{48,24},{64,12}})
        experiment(p.first,p.second);
    return 0;
}
