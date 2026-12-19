#define main spinmain
#include "../imaginary/xy.cpp"
#undef main
struct Est {
    double wt=0,m=0,q=0,b=0,d=0;
    void put(double w,double x){wt+=w;m+=w*x;q+=w*w*x*x;b+=w*w*x;d+=w*w;}
    double mean() const {return m/wt;}
    double err() const {return std::sqrt((q-2*b*mean()+d*mean()*mean())/(wt*wt));}
};
void collect(Draw& h,Est* e,bool weighted){
    double a0=0,b0=0,c=0,d0=0,w=1.;
    for(int y:h.g.odd){
        C f{};for(int x:h.g.nb[y])f+=h.z[x];
        double s=std::norm(f)/6.;
        a0+=s; b0+=s*s;
        double t=kappa*std::abs(f),j0=std::cyl_bessel_j(0,t);
        c+=std::cyl_bessel_j(1,t)*std::abs(f)/j0/6;
        if(weighted) w*=j0;
        int i=h.g.nb[y][0],j=h.g.nb[y][2];
        d0+=std::real(h.z[i]*std::conj(h.z[j]));
    }
    int k=0;
    for(double x:{a0,b0,c,d0})e[k++].put(w,x*2./h.g.V);
}
int main() {
   Grid g(4); Draw h(g,2718281),r(g,123456);
   Est a[4],b[4];
   for(int i=0;i<200000;i++){
        h.cache.clear();for(int x:g.even)h.z[x]=std::polar(1.,h.at(x,0)); collect(h,a,false);
        for(int x:g.even)r.z[x]=std::polar(1.,tau*r.unif());collect(r,b,true);
   }
   std::cout<<std::setprecision(9);
   for(int i=0;i<4;i++)std::cout<<"spin "<<i<<" "<<a[i].mean()<<" +/- "<<a[i].err()<<" vs "<<b[i].mean()<<" +/- "<<b[i].err()<<" z="<<(a[i].mean()-b[i].mean())/std::hypot(a[i].err(),b[i].err())<<"\n";
}
