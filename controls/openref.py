from pathlib import Path
src = Path('../density/xy.cpp').read_text().split('int main(')[0]
src=src.replace('struct Sampler {', 'static unsigned char marked[32768];\nstruct Sampler {')
src=src.replace('++open;', '''++open;
    if(C.size()==2||C.size()==3){
      for(int x:C) if(charge[x]>0) {
         int y=nb[x][4];
         if(C.size()==2 && labels[x][4]==charge[x] && charge[x]<=2) marked[x]=charge[x];
         if(C.size()==3 && charge[x]==1 && labels[x][4]==1 && labels[y][4]==1) marked[x]=3;
      }
    }''')
src+=r"""
int main(){
   Sampler g(32,271828182);
   double sum[5]={},sq[5]={};int N=2048;
   for(int t=0;t<N;++t){
      std::fill(std::begin(marked), std::end(marked),0);g.draw_closed();g.draw_open();
      double f[5]={};
      for(int i=0;i<g.V;++i) if(marked[i]){
          ++f[marked[i]-1];
          if(marked[i]==1 && marked[g.nb[i][0]]==1)++f[3];
          if(marked[i]==1 && marked[g.nb[i][4]]==1)++f[4];
      }
      for(int k=0;k<5;++k){double y=f[k]/g.V;sum[k]+=y;sq[k]+=y*y;}
   }
   const double x=.005;
   double q=4*std::cyl_bessel_i(1,x)/std::cyl_bessel_i(0,x),r=16*std::cyl_bessel_i(2,x)/std::cyl_bessel_i(0,x);
   double target[5]={q,r,q*q,q*q,0};
   std::cout<<std::setprecision(9);
   for(int k=0;k<5;++k){
      double y=sum[k]/N,se=std::sqrt((sq[k]/N-y*y)/(N-1));
      std::cout<<"positive "<<k<<" "<<y<<" +/- "<<se<<" ref-upper "<<target[k]<<" z="<<(se>0?(y-target[k])/se:0.)<<'\n';
   }
   std::cout<<"closed count "<<g.closed<<'\n';
}
"""
print(src)
