// PC-91630. A finite cover and integer separation tests for C_27.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <initializer_list>

using I = std::int64_t;
constexpr int N=14, M=9, L=2, D=9*M*12*L*(1<<12);
constexpr I Q=1LL<<28, S=1LL<<20, K=37;
constexpr int J[5][3]={{0,9,-1},{1,10,8},{2,7,11},{3,12,6},{4,13,5}};
int weight(int j){return j ? 2:1;}
int size(int b){return b ? 3:2;}
void require(bool yes){ if(!yes){std::fprintf(stderr,"certificate check failed\n");std::exit(2);} }
I ceildiv(I a,I b){return (a+b-1)/b;}
struct Z{I r,i;};
I norm_up(I x,I y){
    require(-6*Q<=x && x<=6*Q && -6*Q<=y && y<=6*Q);
    I s=x*x+y*y;
    // A floating square root is just a hint. Verify the exact bracket.
    double hint=std::sqrt(double(s));
    require(0<=hint && hint<2999999999.);
    I t=I(hint)+1;
    if((t-1)*(t-1)>s) --t;
    if(t*t<=s) ++t;
    require(t>=1 && t<=3000000000LL && (t-1)*(t-1)<=s && t*t>s);
    return t;
}
// Return Q*cos(2*pi*t/d) within 16 units. Reduce to [-pi/4,pi/4].
I cosine(int t,int d){
    t=(t%d+d)%d;
    int k=(8*t+d)/(2*d);
    I x=1686629713LL*(4*t-k*d)/(4*d);
    I c=Q,s=0,u=Q;
    for(int l=1;l<=14;l++){
        u=(u*x)/(Q*l);
        if(l%4==1)s+=u;
        if(l%4==2)c-=u;
        if(l%4==3)s-=u;
        if(l%4==0)c+=u;
    }
    I a[4]={c,-s,-c,s};
    return a[k%4];
}
I mat[N][N];
struct Cell{
    int a[3];           // center in units of 1/D turns
    int step;           // interval half width, 0 for hexagon, signed for triangle
    I rho;              // upper bound for weighted squared angular radius, times S
};
struct Block{
    Cell c;
    Z e[3][N],sum[N];
};
void build(Block &o,int b,Cell c){
    o.c=c;
    for(int k=0;k<N;k++) o.sum[k]={0,0};
    for(int i=0;i<size(b);i++){
        I x=cosine(c.a[i],D), y=cosine(D/4-c.a[i],D);
        for(int k=0;k<N;k++){
            I f=mat[k][J[b][i]];
            Z v={x*f/Q,y*f/Q};
            o.e[i][k]=v;
            o.sum[k].r+=v.r;
            o.sum[k].i+=v.i;
        }
    }
}
// Test the center direction first, then six projected updates.
// The direction at index j has local coordinates (a_j,b_block) at its center.
using Node=const Block*[5];
I counts[80],survive[80],hits[20],maxdepth=0;
constexpr int ITS=6;
bool separate(const Node &o,const Z *p,I radius){
    I h=0;
    for(int k=0;k<N;k++){
        I r=norm_up(p[k].r,p[k].i)+14*32;
        h+=weight(k)*(2*K*r+std::abs(r-Q));
    }
    if((54*S-radius)*(Q/S)*K>h){hits[0]++;return true;}
    I a[N],b[5]={};
    for(int j=0;j<N;j++)a[j]=S;
    Z y[N];
    for(int k=0;k<N;k++)y[k]=p[k];
    for(int it=1;it<=ITS;it++){
        // Propose a direction by back-transforming normalized Fourier entries.
        // Its quality affects speed only. All cuts use the integer inequality.
        I re[N],im[N];
        for(int k=0;k<N;k++){
            I scale=(it==1 ? Q/S : Q);
            I x=y[k].r/scale,v=y[k].i/scale;
            I n=norm_up(x,v);
            re[k]=x*weight(k)*S/n;
            im[k]=v*weight(k)*S/n;
            y[k]={0,0};
        }
        I center=0, loss=0, err=0;
        for(int g=0;g<5;g++){
            const Block &w=*o[g];
            I img=0;
            for(int l=0;l<size(g);l++){
                int j=J[g][l];
                I real=0;
                for(int k=0;k<N;k++){
                    const Z &v=w.e[l][k];
                    real+=v.r*re[k]+v.i*im[k];
                    img+=v.r*im[k]-v.i*re[k];
                }
                a[j]=std::max(-8*S,std::min(8*S,a[j]+S-real/(Q*weight(j))));
            }
            b[g]=std::max(-8*S,std::min(8*S,b[g]-img/(Q*(g ? 6:3))));
            I mx=0;
            for(int l=0;l<size(g);l++){
                int j=J[g][l];
                I r=a[j],s=b[g];
                center+=weight(j)*r;
                err+=32*(std::abs(r)+std::abs(s));
                mx=std::max(mx,norm_up(r,s));
                for(int k=0;k<N;k++){
                    const Z &v=w.e[l][k];
                    y[k].r+=v.r*r-v.i*s;
                    y[k].i+=v.r*s+v.i*r;
                }
            }
            loss+=w.c.rho*mx;
        }
        h=0;
        for(int k=0;k<N;k++){
            I r=norm_up(y[k].r/Q,y[k].i/Q)+2+ceildiv(err,Q);
            h+=weight(k)*(2*K*r+std::abs(r-S));
        }
        if((2*center-ceildiv(loss,S))*K>h){hits[it]++;return true;}
    }
    return false;
}
// Split an interval into halves, a hexagon into six sectors, or an
// equilateral triangle into four congruent triangles at its edge midpoints.
// Restore the parent's block pointer after each subtree.
void visit(Node &o,const Z *p,I radius,int depth){
    require(depth<50);
    require(counts[depth]<1000000000);
    counts[depth]++;
    maxdepth=std::max(maxdepth,I(depth));
    if(separate(o,p,radius))return;
    survive[depth]++;
    int g=0;
    for(int b=1;b<5;b++) if(o[b]->c.rho>o[g]->c.rho)g=b;
    const Block *old=o[g];
    Cell c=old->c;
    Block next;
    Z base[N];
    for(int k=0;k<N;k++)base[k]={p[k].r-old->sum[k].r,p[k].i-old->sum[k].i};
    auto child=[&](Cell t){
        build(next,g,t);
        o[g]=&next;
        Z q[N];
        for(int k=0;k<N;k++)q[k]={base[k].r+next.sum[k].r,base[k].i+next.sum[k].i};
        visit(o,q,radius-c.rho+t.rho,depth+1);
    };
    if(g==0){
        require(c.step>1 && c.step%2==0);
        for(int s:{-1,1}){
            int h=c.step/2, v=c.a[1]+s*h;
            child({{-2*v,v,0},h,ceildiv(c.rho,4)});
        }
    }else if(!c.step){
        // Sector vertices relative to the center are 0, V_i and -V_j.
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(i!=j){
            Cell t=c;
            int h=D/(3*M);
            t.a[i]+=h;t.a[j]-=h;
            t.step=((j-i+3)%3==1 ? -h:h);
            t.rho=ceildiv(c.rho,3);
            child(t);
        }
    }else{
        // The signed offsets are step times the cyclic differences e_i-e_(i+1).
        require(c.step%2==0);
        int h=c.step/2;
        for(int i=0;i<4;i++){
            Cell t=c;
            if(i<3){t.a[i]+=h;t.a[(i+1)%3]-=h;}
            t.step=i<3 ? h:-h;
            t.rho=ceildiv(c.rho,4);
            child(t);
        }
    }
    o[g]=old;
}
Block root[5][M*M];
// Encode (x,y,-x-y) by M*x+y. The unit blocks use the cyclic
// order (u,10u,19u) up to reflection, for u in {1,2,4}.
int rotate3(int n){return n%M*M+(2*M-n/M-n%M)%M;}
int small(int n){return std::min(n,std::min(rotate3(n),rotate3(rotate3(n))));}
// The rational constant 3948/100 rounds (2*pi)^2 upwards.
void run(){
    I r0=ceildiv(S*6*3948,100*12*L*12*L);
    I r1=ceildiv(S*4*3948,100*3*M*M);
    for(int n=0;n<L;n++){
        int h=D/(12*L),v=(2*n+1)*h;
        build(root[0][n],0,{{-2*v,v,0},h,r0});
    }
    for(int g=1;g<5;g++)for(int n=0;n<M*M;n++){
        int x=n/M*(D/M), y=n%M*(D/M);
        build(root[g][n],g,{{x,y,-x-y},0,r1});
    }
    Node o;
    for(int n1=0;n1<M*M;n1++)if(small(n1)==n1)
    for(int n2=0;n2<M*M;n2++)if(small(n2)>=n1)
    for(int n4=0;n4<M*M;n4++)if(small(n4)>=n1)
    for(int n0=0;n0<L;n0++){
        o[0]=&root[0][n0];o[1]=&root[1][n1];o[2]=&root[2][n2];o[4]=&root[4][n4];
        Z z[N];
        for(int k=0;k<N;k++){
            z[k]={0,0};
            for(int g:{0,1,2,4}){
                z[k].r+=o[g]->sum[k].r; z[k].i+=o[g]->sum[k].i;
            }
        }
        for(int n3=0;n3<M*M;n3++){
            o[3]=&root[3][n3];
            Z p[N];
            for(int k=0;k<N;k++)p[k]={z[k].r+o[3]->sum[k].r,z[k].i+o[3]->sum[k].i};
            visit(o,p,r0+4*r1,0);
        }
    }
}

// All turns in the upper witness have denominator U.
constexpr int U=100000000;
const int witness[N]={
    -33468174,-4087245,-3807522,9792976,40436015,-66768599,-22423833,
    46113326,-22456929,16734087,26544174,-42305804,12630857,26332584
};
bool upper(const int *a){
    if((a[0]+2*a[9])%U)return false;
    for(int j=1;j<=4;j++)if((a[j]+a[j+9]+a[9-j])%U)return false;
    for(int k=0;k<N;k++){
        I x=0,y=0;
        for(int j=0;j<N;j++){
            x+=mat[k][j]*cosine(a[j],U)/Q;
            y+=mat[k][j]*cosine(U/4-a[j],U)/Q;
        }
        require(-6*Q<=x && x<=6*Q && -6*Q<=y && y<=6*Q);
        I e=14*32;
        if(std::abs(x*x+y*y-Q*Q)+12*Q*e+e*e>=3*Q*Q/88)return false;
    }
    return true;
}
// C9 control. Count powers of a primitive cube root in each autocorrelation.
bool nine(const int *a){
    for(int j=0;j<9;j++){
        if(a[j]!=a[(9-j)%9] || (a[j]+a[(j+3)%9]+a[(j+6)%9])%3)return false;
    }
    for(int s=1;s<9;s++){
        int c[3]={};
        for(int j=0;j<9;j++)c[(3+a[j]-a[(j+s)%9])%3]++;
        for(int v:c)if(v!=3)return false;
    }
    return true;
}
void controls(){
    int z[N]={},a9[]={0,2,1,0,0,0,0,1,2};
    require(nine(a9) && !nine(z));
    std::puts("C9: flat cube-root control accepted, constant vector rejected");
    // A flat chirp is outside the constrained torus. A pointwise Fourier
    // separation test, on its own, must still refuse to exclude this point.
    Node o;
    Z p[N]={};
    Block t[5];
    for(int b=0;b<5;b++){
        Cell c={{0,0,0},0,0};
        for(int l=0;l<size(b);l++){
            int j=J[b][l];
            c.a[l]=(j*j%27)*(D/27);
        }
        build(t[b],b,c);o[b]=&t[b];
        for(int k=0;k<N;k++){p[k].r+=o[b]->sum[k].r;p[k].i+=o[b]->sum[k].i;}
    }
    require(!separate(o,p,0));
    std::puts("C27: separator correctly leaves a flat unconstrained chirp uncut");
    require(upper(witness) && !upper(z));
    int altered[N];
    std::copy(witness,witness+N,altered);
    altered[2]++;
    require(!upper(altered));
    std::puts("C27: upper witness accepted, constant and altered vectors rejected");
}
int main(){
    for(int k=0;k<N;k++)for(int j=0;j<N;j++)
        mat[k][j]=cosine(k*j,27)*51660427*weight(j)/Q;
    controls();
    run();
    std::puts("depth visited split");
    I total=0,splits=0,leaves=0;
    for(int k=0;k<=maxdepth;k++){
        std::printf("%d %lld %lld\n",k,(long long)counts[k],(long long)survive[k]);
        total+=counts[k];splits+=survive[k];
    }
    for(int k=0;k<=ITS;k++)leaves+=hits[k];
    require(counts[0]==10873926 && total==splits+leaves && survive[maxdepth]==0);
    std::printf("nodes %lld, excluded leaves %lld, unresolved 0\n",
        (long long)total,(long long)leaves);
    std::puts("PASS: 1/999 < infimum < 1/792");
}
