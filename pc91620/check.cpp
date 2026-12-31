// PC-91620. Compile as standard C++11, binary64, no fast math.
// See proof.md for the Taylor arithmetic, domain, and two tail criteria.
#ifdef __FAST_MATH__
#error Fast math is not supported
#endif
#include <iostream>
#include <cmath>
#include <algorithm>
#include <limits>
#include <cfenv>
#include <cstdlib>
#include <string>
using namespace std;

inline double mag(double x) {return std::abs(x);}
const double eps=1.e-13, dust=1.e-270;
inline double pad(double x) {return x*(1+eps)+dust;}
struct T {
    // Constant, linear, quadratic coefficients and a uniform error
    double a,b,c,d,bb,bc,bd,cc,cd,dd,r;
    T(double x=0):a(x),b(0),c(0),d(0),bb(0),bc(0),bd(0),cc(0),cd(0),dd(0),r(0){}
    double lin()const{return mag(b)+mag(c)+mag(d);}
    double quad()const{return mag(bb)+mag(bc)+mag(bd)+mag(cc)+mag(cd)+mag(dd);}
    double rad()const{return lin()+quad()+r;}
    double norm()const{return mag(a)+rad();}
    double hi()const{return a+rad()+eps*norm()+dust;}
    double lo()const{return a-rad()-eps*norm()-dust;}
};
T operator-(const T &x){
    T z(-x.a); z.b=-x.b;z.c=-x.c;z.d=-x.d;
    z.bb=-x.bb;z.bc=-x.bc;z.bd=-x.bd;z.cc=-x.cc;z.cd=-x.cd;z.dd=-x.dd;z.r=x.r;
    return z;
}
T operator+(const T &x,const T &y){
    T z(x.a+y.a);z.b=x.b+y.b;z.c=x.c+y.c;z.d=x.d+y.d;
    z.bb=x.bb+y.bb;z.bc=x.bc+y.bc;z.bd=x.bd+y.bd;
    z.cc=x.cc+y.cc;z.cd=x.cd+y.cd;z.dd=x.dd+y.dd;
    z.r=pad(x.r+y.r+eps*(x.norm()+y.norm()));
    return z;
}
T operator-(const T &x,const T &y){return x+(-y);}
T operator*(const T &x,const T &y){
    T z(x.a*y.a);
    z.b=x.a*y.b+x.b*y.a;z.c=x.a*y.c+x.c*y.a;z.d=x.a*y.d+x.d*y.a;
    z.bb=x.a*y.bb+x.bb*y.a+x.b*y.b;
    z.bc=x.a*y.bc+x.bc*y.a+x.b*y.c+x.c*y.b;
    z.bd=x.a*y.bd+x.bd*y.a+x.b*y.d+x.d*y.b;
    z.cc=x.a*y.cc+x.cc*y.a+x.c*y.c;
    z.cd=x.a*y.cd+x.cd*y.a+x.c*y.d+x.d*y.c;
    z.dd=x.a*y.dd+x.dd*y.a+x.d*y.d;
    z.r=pad(x.r*y.norm()+x.norm()*y.r+x.quad()*(y.lin()+y.quad())
            +x.lin()*y.quad()+eps*(x.norm()*y.norm()));
    return z;
}
T operator*(const T &x,double y){
    T z(x.a*y);z.b=x.b*y;z.c=x.c*y;z.d=x.d*y;
    z.bb=x.bb*y;z.bc=x.bc*y;z.bd=x.bd*y;z.cc=x.cc*y;z.cd=x.cd*y;z.dd=x.dd*y;
    z.r=pad(mag(y)*(x.r+eps*x.norm()));return z;
}
T operator*(double y,const T &x){return x*y;}
T operator/(const T &x,int n){
    T z=x*(1./n);z.r=pad(z.r+eps*x.norm());return z;
}
struct Split{};
// Certify the rounded polynomial candidate by its residual.
T inv(T x){
    if(!(x.lo()>0))throw Split();
    T y(1/x.a), w=T(1)-x*y;
    T z=y*(1+w+w*w); z.r=0;
    z.r=pad((1-x*z).norm()/x.lo());return z;
}
T operator/(const T &x,const T &y){return x*inv(y);}
T rt(T x){
    if(!(x.lo()>0))throw Split();
    T y(sqrt(x.a)),w=x*inv(y*y)-1;
    T z=y*(1+w*.5-w*w*.125);z.r=0;
    if(!(z.lo()>0))throw Split();
    z.r=pad((x-z*z).norm()/z.lo());return z;
}
T cube(T x){return x*x*x;}
// Wing-normalized chart, t = w^2. da and db are determinants divided by alpha.
struct Shape{
    T n,g,d,f,c,da,db,m,scaled;
    void calc(T x,T w,bool full){
        T t=w*w,k=rt(3),r=rt(1+x*x),b=k+t*(x+r-k),h=rt(1+b*b),s=b-x;
        T rr=inv(cube(r)),hh=inv(cube(h)),R=rr/(r*r),H=hh/(h*h);
        T M=2*b*s*s*(h*h+2*h+4)*(b+k)*cube(r)/(8*cube(h)*(h+2)*(r*r+r*s+s*s));
        n=2*x*s*s*(rr-.125)/(1-cube(s)*hh);
        T V=n*hh+.25,alpha=(1-t)/((1-t)*V+M*t*rr);
        T N=n/cube(s),J=2*b*(.125-hh)/s,K=-3*(1+b*x)/(r*r);
        T X=(2*b*b-1)*H,Z=-3*b*H;
        T A11=2*(2*x*x-1)*R+2*N+V,A12=-2*N+n*(X+x*Z);
        T A21=-2*J-V*K,A22=2*X-2*V+2*J-n*hh;
        T B11=2*b*(rr-.125)/s-A11,B12=-2*x*(rr-.125)/s-A12;
        T B21=-J-A21,B22=2*x*(.125-hh)/s-A22;
        da=3*A11-K*A12+alpha*(A11*A22-A12*A21);
        db=3*B22+K*B12+alpha*(B11*B22-B12*B21);
        scaled=t*M;
        if(!full)return;
        T F=M/(1-t);
        m=t*F;
        T L=b*b+m*(x*x/n+s*s*.5),B=inv(n)+h*h*.5+m*(r*r/(2*n)+s*s*.25);
        T W=(2*b*rr-2*x*hh)/s-.25;
        g=alpha*W;
        T y=b+m*s*.5,z=x-n*s*.5;
        d=1.5+1.5*g-6*alpha*(y*y*R+m*z*z*H/n)/L;
        f=1.5-6*alpha*B*(m*x*x*R+n*b*b*H)/L;
        c=6*alpha*w*rt(F*B)*(x*y*R-b*z*H)/L;
        if(d.a<0){d=-d;f=-f;}
    }
};

struct Mat {T v[8][8]; T* operator[](int i){return v[i];}};
// U2 and the resonant velocity entries of U4. Checked independently by audit.py.
void start(Mat &U,Mat &B,T a,T d,T f,T c,T u){
    T C=c*c,A=a*a,D=d*d,F=f*f;
    T P=(3*A-3*a-C-D)/12, L=-c*(d+f)/12, W=(2.25-C-F)/12;
    T X=-d*(2*a-3)/6,Y=-c*(2*a-3)/12;
    U[0][0]=X;U[0][1]=U[1][0]=Y;
    U[0][2]=U[2][0]=P; U[1][3]=U[3][1]=W;
    U[0][3]=U[3][0]=U[1][2]=U[2][1]=L;
    U[0][4]=U[4][0]=X; U[0][5]=U[5][0]=-Y; U[1][4]=U[4][1]=3*Y;
    U[2][4]=U[4][2]=2*P;U[3][5]=U[5][3]=2*W;
    U[2][5]=U[5][2]=U[3][4]=U[4][3]=2*L;
    B[0][0]=(d*(-10*A*a-26*A+34*a*C+18*a*D+66*a-25*C-14*D-36+u*(72-48*a))+C*f*(16*a-11))/36;
    B[0][1]=B[1][0]=c*(-80*A*a+182*A+36*a*C+40*a*D+36*a*d*f+32*a*F-165*a-2*C-8*D-2*d*f+4*F-9+u*(144-96*a))/144;
    B[1][1]=(C*((8*a+40)*d+(8*a+92)*f)+52*f*F-117*f)/144;
}
T contract(Mat &U,T a,T d,T f,T c){
    T z;
    for(int j=0;j<=2;j+=2)z=z+d*U[j][j]+2*c*U[j][j+1]+f*U[j+1][j+1];
    return z+2*a*U[0][2]+3*U[1][3];
}
// Congruence by diag(S,S,S,S). Only E and C have a structural zero block.
bool cone(Mat &X,double s,bool zero){
    for(int i=0;i<8;i+=2)for(int j=0;j<=i;j+=2){
        if(zero && i<4)continue;
        T a=X[i][j],b=X[i][j+1],c=X[i+1][j],d=X[i+1][j+1];
        if(!((a-s*(b+c)+s*s*d).hi()<0 && (s*a+b-s*s*c-s*d).hi()<0
          && (s*a+c-s*s*b-s*d).hi()<0 && (s*s*a+s*(b+c)+d).hi()<0))return false;
    }
    return true;
}
// Bound the positive part of the trace tail at a finite pole.
double pos(Mat &X,int a,int b){
    double z=0;
    for(int i=a;i<a+4;i++)for(int j=b;j<b+4;j++){
        double t=X[i][j].hi();
        if(!isfinite(t))throw Split();
        z=max(z,t);
    }
    return z;
}
bool tail(Mat &U,Mat &E,Mat &C,int n,double h,double row,double tr){
    if(!(h>=.25 && h<.5 && row>0 && tr<0))return false;
    double k=pad(row/(1-2*h)),q=pad((1-h)/(1-2*h));
    if(!(5*k<n-1))return false;
    double A=max(pos(E,0,4),pos(C,0,4)*q)+k*pos(U,0,0);
    double B=max(pos(E,4,4),pos(C,4,4)*q)+2*k*pos(U,0,4);
    double K=pad((pad(A)+pad(B)/(n-3))/(1-4*k/(n-1)));
    return pad(8*row*K/(n-1)) < -tr;
}
// Return the stopping order, negated for the positive-part bound. Zero means split.
int certify(Shape &v,T h,int last){
    T a=1.5+v.g*.5,c=v.c,d=v.d,f=v.f,u=h*(1-h);
    double s=.125;
    if(!((a-1.5).lo()>0 && (d-.25*c+.015625*f).lo()>0 &&
       (.125*(d-f)+.984375*c).lo()>0 && (.015625*d+.25*c+f).lo()>0))return 0;
    bool positive=d.lo()>0 && c.lo()>0 && f.lo()>0;
    double row=max((a+d+c).hi(),(1.5+f+c).hi());
    Mat U,B,E,C;
    start(U,B,a,d,f,c,u);
    T trace=contract(U,a,d,f,c),scale=1-h;
    const int z[]={2,2,-2,-2};
    for(int n=3;n<=last;n++){
        // R is the nonzero half of the forcing S U_(n-1).
        Mat R;
        for(int i=0;i<4;i++)for(int j=0;j<8;j++){
            int k=i^2;
            R[i][j]=(i%2?1.5:a)*U[i][j]+(i%2?f:d)*U[k][j]+c*U[k^1][j];
        }
        for(int i=4;i<8;i++)for(int j=0;j<=i;j++){
            T y=R[i-4][j];
            if(j>=4)y=y+R[j-4][i];
            T q=(1-h)*C[i][j]+y;
            C[i][j]=C[j][i]=q;
            E[i][j]=E[j][i]=h*E[i][j]+q;
        }
        // Solve for the velocity, mixed, then position blocks.
        for(int i=0;i<4;i++)for(int j=0;j<=i;j++){
            int k=n-z[i]-z[j];
            U[i+4][j+4]=U[j+4][i+4]=k?E[i+4][j+4]/k:B[i][j];
        }
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            U[i][j+4]=U[j+4][i]=(E[i][j+4]+U[i+4][j+4])/(n-z[j]);
        for(int i=0;i<4;i++)for(int j=0;j<=i;j++)
            U[i][j]=U[j][i]=(U[i+4][j]+U[i][j+4])/n;
        // trace = (1-h)^n times the partial trace contraction at the pole.
        trace=trace*(1-h)+contract(U,a,d,f,c);scale=scale*(1-h);
        if(n>=8 && (trace+scale).hi()<0 && cone(U,s,false) && cone(C,s,true) && cone(E,s,true))return n;
        if(positive && n%10==0 && tail(U,E,C,n,h.hi(),row,(trace+scale).hi()))return -n;
    }
    return 0;
}

bool trace_only=false;
long long hyper=0,nt=0;
// The search may miss witnesses. Acceptance uses only strict Taylor bounds.
bool compare(Shape &p){
    // z=i/128, y=j/128. 9362/16384 < 4/7.
    T a=T(5)/14+p.g*.5,b=T(5)/14;
    if(!(p.c.lo()>-.3 && p.f.hi()<1))return false;
    for(int i=0;i<=96;i++){
        for(int dir=1;dir>=-1;dir-=2){
            double z=dir*i/128.;
            if(!(mag(p.f.a+z)<.36 && a.a>mag(p.d.a-z)))continue;
            int j=int(min(96.,max(0.,p.c.a*128+.5)));
            while(i*i+j*j>9362)j--;
            T f=p.f+z,d=p.d-z,c=p.c-j/128.;
            if((b-f).lo()>0 && (b+f).lo()>0 && ((a+d)*(b+f)-c*c).lo()>0 && ((a-d)*(b-f)-c*c).lo()>0) return true;
        }
    }
    return false;
}
long long boxes=0,skip=0,odd=0,proven=0;
int maxorder=0;
// Strict disjointness from every target mass band. scaled = (1-t)m.
bool outside(T n,T scaled,T delta){
    return ((9*scaled-delta).lo()>0 || (24*scaled-delta).hi()<0)
        && (100*n-27).lo()>0
        && ((64*n-23).hi()<0 || (10*n-7).lo()>0)
        && ((8*n-9).hi()<0 || (3*n-4).lo()>0);
}
void explore(double l,double r,double u,double v,double h0,double h1,int depth){
    boxes++;
    T x((l+r)/2),w((u+v)/2),h((h0+h1)/2);
    x.b=(r-l)/2;w.c=(v-u)/2;h.d=(h1-h0)/2;
    bool need=false;
    Shape p;
    try{
        p.calc(x,w,false);
        if(!trace_only && outside(p.n,p.scaled,1-w*w)){skip++;return;}
        if(!trace_only && ((p.da.hi()<0 && p.db.lo()>0)||(p.db.hi()<0 && p.da.lo()>0))){odd++;return;}
        if(x.b<.009 && w.c<.032 && h.d<=.032){
            p.calc(x,w,true);
            if(!trace_only && compare(p)){hyper++;return;}
            need=true;
            int n=certify(p,h,160);
            if(n){if(n<0){nt++;n=-n;}proven++;maxorder=max(maxorder,n);return;}
        }
    }catch(Split&){}
    if(depth>=36 || boxes>2000000){
        cerr<<"unresolved "<<l<<" "<<r<<" "<<u<<" "<<v<<" "<<h0<<" "<<h1<<" n "<<p.n.a<<" m "<<p.m.a<<" det "<<p.da.a<<" "<<p.db.a<<" cases "<<boxes<<endl;
        exit(1);
    }
    double a=x.b*4,b=w.c,c=h.d*1.25;
    if(a>=b && (a>=c || (!need && a>.032))){
        explore(l,x.a,u,v,h0,h1,depth+1); explore(x.a,r,u,v,h0,h1,depth+1);
    }else if(b>=c || (!need && b>.032)){
        explore(l,r,u,w.a,h0,h1,depth+1); explore(l,r,w.a,v,h0,h1,depth+1);
    }else{
        explore(l,r,u,v,h0,h.a,depth+1); explore(l,r,u,v,h.a,h1,depth+1);
    }
}
// For audit.py only. Values at the degree-four interpolation nodes.
void dump_start(){
    for(int a=0;a<=4;a++)for(int d=0;d<=4-a;d++)
    for(int f=0;f<=4-a-d;f++)for(int c=0;c<=4-a-d-f;c++)
    for(int u=0;u<=4-a-d-f-c;u++){
        Mat U,B;
        start(U,B,a,d,f,c,u);
        cout<<a<<" "<<d<<" "<<f<<" "<<c<<" "<<u;
        for(int i=0;i<8;i++)for(int j=0;j<8;j++)cout<<" "<<llround(144*U[i][j].a);
        for(int i=0;i<2;i++)for(int j=0;j<2;j++)cout<<" "<<llround(144*B[i][j].a);
        cout<<"\n";
    }
}

int main(int argc,char**argv){
    static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53,
                  "IEEE binary64 required");
    if(fegetround()!=FE_TONEAREST)return 2;
    if(argc==2 && string(argv[1])=="--startup"){dump_start();return 0;}
    if(argc!=1)return 2;
    feclearexcept(FE_ALL_EXCEPT);
    // Negative controls. A positive entry cannot pass the sign test.
    Mat bad;
    bad[0][0]=1;
    if(cone(bad,.125,false) || tail(bad,bad,bad,100,.5,2,-1))return 3;
    cout<<"PASS negative controls: positive entry and singular tail bound rejected\n";
    // A test crossing the excluded boundary must survive the domain filter.
    T n(.7); n.b=.001;
    if(outside(n,T(1),T(0)))return 3;
    cout<<"PASS negative control: box crossing 7/10 retained\n";
    for(int j=0;j<12;j++)
        explore(.25+j/16.,.25+(j+1)/16.,0,1,.2578125,.5,0);
    long long leaves=skip+odd+hyper+proven;
    if(boxes!=2*leaves-12 || !nt || !hyper || !odd || proven<=nt)return 4;
    cout<<"roots=12 nodes="<<boxes<<" leaves="<<leaves<<" outside="<<skip
        <<" odd="<<odd<<" comparison="<<hyper<<" sign_tail="<<proven-nt
        <<" bounded_tail="<<nt<<" max_order="<<maxorder<<" unresolved=0\n";
    trace_only=true;
    proven=nt=boxes=maxorder=0;
    explore(.3125,.375,0,.4375,.2578125,.5,0);
    explore(.8125,.921875,0,.375,.2578125,.5,0);
    if(boxes!=2*proven-2)return 4;
    cout<<"trace rectangles: roots=2 nodes="<<boxes<<" leaves="<<proven
        <<" sign_tail="<<proven-nt<<" bounded_tail="<<nt
        <<" max_order="<<maxorder<<" unresolved=0\n";
    Shape left,right;
    left.calc(.921875,.25,true);
    right.calc(.921875,.375,true);
    if(!(left.da.lo()>0 && left.db.lo()>0 && right.da.lo()>0 && right.db.hi()<0))return 5;
    cout<<"PASS sign change in second rectangle: (da,db)=(+,+) to (+,-)\n";
    if(fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW))return 6;
    cout<<"PASS PC-91620 partial mass ranges (author check)\n";
}
