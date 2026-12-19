"""Stress-test the closed sampler on a 2 by 4 ladder.
The open sampler is neither invoked nor claimed at this test coupling.
Use python3 ladder.py <output_directory> from the directory containing xy.cpp.
"""
import math
from pathlib import Path
import subprocess, sys
from statistics import mean
out=Path(sys.argv[1])
out.mkdir(exist_ok=True)
src=Path("xy.cpp").read_text().split("int main(")[0]
def replace(a,b):
    global src
    assert src.count(a)==1
    src=src.replace(a,b)
replace('s=33./1600','s=.5')
replace('u=1./160000','u=1./64')
replace('int r=int(uniform()*33);','int r=int(uniform()*4);')
replace('int d=(r<16 ? r/4 : (r<32 ? 4:5));','int d=(r<2 ? r:r+2);')
replace('if(!choose(x).empty()){valid=false;break;}',
        'if(!choose(x).empty()){++conflicts;valid=false;break;}')
replace('std::uint64_t proposed=0','std::uint64_t conflicts=0, proposed=0')
src+=r"""
int main() {
    Sampler g(4,46112009);
    int occupied=0,vacuum=0,N=2000000;
    for(int i=0;i<N;++i) {
        std::fill(g.removed.begin(),g.removed.end(),true);
        for(int x=0;x<2;++x) for(int t=0;t<4;++t) g.removed[x+16*t]=false;
        bool empty=true;
        for(int x=0;x<64;++x) if(!g.removed[x]) {
            auto C=g.choose(x);
            if(!C.empty()) {
                if(x==0) ++occupied;
                empty=false;
                for(int y:C) g.removed[y]=true;
            } else g.removed[x]=true;
        }
        if(empty) ++vacuum;
    }
    std::cout<<N<<" "<<occupied<<" "<<vacuum<<" "<<g.conflicts<<"\n";
}
"""
(out/'ladder.cpp').write_text(src)
subprocess.run(['g++','-O3','-std=c++17',str(out/'ladder.cpp'),'-o',str(out/'ladder')],check=True)
line=subprocess.check_output([str((out/'ladder').resolve())],text=True)
N,occupied,vacuum,conflicts=map(int,line.split())
print('N, occupied, vacuum, recursive conflicts',N,occupied,vacuum,conflicts)
def transfer(B):
    def I(m):
        return math.fsum(0.125**(2*k+m) / (math.factorial(k)*math.factorial(k+m))
                         for k in range(20))
    I0=I(0)
    q={i:I(abs(i))/I0 for i in range(-B,B+1)}
    def mul(a,b):
        bt=list(zip(*b))
        return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in a]
    Z=[]; W=[]
    for K in range(-2*B,2*B+1):
        T=[[q[j]*q.get(K-j,0)*q.get(i-j,0) for j in q] for i in q]
        T2=mul(T,T)
        T3=mul(T2,T)
        T4=mul(T2,T2)
        Z.extend(T4[i][i] for i in range(len(T)))
        W.append(T[B][B]*T3[B][B])
    return 1-math.fsum(W)/math.fsum(Z),1/math.fsum(Z)
for B in (5,8):
    ref=transfer(B)
    print('current cutoff',B,'reference',ref)
for name,value,p in zip(('occupied','vacuum'),(occupied,vacuum),ref):
    se=(p*(1-p)/N)**.5
    print(name,value/N,'reference s.e.',se,'z',(value/N-p)/se)
