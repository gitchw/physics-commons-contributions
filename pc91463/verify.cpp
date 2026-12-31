// PC-91463. Build as indicated in README. All coordinates are dimensionless.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cfenv>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53,"binary64");
void need(bool ok,const char* msg){if(!ok) throw runtime_error(msg);}
const double eps=1e-15, tiny=1e-290;
struct I{
    double m,r;
    I(double x=0,double y=0):m(x),r(y){}
};
double up(double x){return x+eps*fabs(x)+tiny;}
double mag(I a){return up(fabs(a.m)+a.r);}
double lo(I a){return -up(a.r-a.m);}
double hi(I a){return up(a.m+a.r);}
I operator-(I a){return I(-a.m,a.r);}
I operator+(I a,I b){double x=a.m+b.m;return I(x,up(a.r+b.r+eps*fabs(x)));}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){double x=a.m*b.m;return I(x,up(a.r*(fabs(b.m)+b.r)+fabs(a.m)*b.r+eps*fabs(x)));}
I inv(I a){
    double d=-up(a.r-fabs(a.m)); need(d>0,"scalar inverse");
    double x=1/a.m;return I(x,up(fabs(x)*(eps+a.r/d)));
}
I operator/(I a,I b){return a*inv(b);}
I rad(double r){return I(0,r);}
double root(I a){need(hi(a)>=0,"negative square bound");return up(sqrt(hi(a)));}
I powi(I a,int n){I z(1);for(;n;n>>=1,a=a*a)if(n&1)z=z*a;return z;}
const I pi(3.141592653589793,4e-16), sq2(1.4142135623730951,3e-16);
I ex(I x){
    need(mag(x)<100,"exp domain");
    x=x/128; I y(1);
    for(int n=22;n>0;n--)y=1+x*y/n;
    y=y+rad(1e-20);
    return powi(y,128);
}
I neglog(double x){
    need(x>0 && x<=1,"log domain");
    int n=0;while(x<0.5){n++;x*=2;}
    auto l=[](I a){
        I z=(1-a)/(1+a),s(0);
        for(int i=39;i>0;i-=2)s=1/I(i)+z*z*s;
        return 2*z*s+rad(1e-19);
    };
    return l(x)+n*l(.5);
}
const int P=8, M=54, N=383, L=4096, J=95;
const int A=N/2+1, G=L/2;
// Analytic Taylor models. Last slot bounds a complex remainder times t^P.
struct T{
    I a[P+1];
    T(I x=0){a[0]=x;}
    I& operator[](int i){return a[i];}
    I operator[](int i) const{return a[i];}
};
T operator+(T a,const T& b){for(int i=0;i<=P;i++)a[i]=a[i]+b[i];return a;}
T operator-(T a,const T& b){for(int i=0;i<=P;i++)a[i]=a[i]-b[i];return a;}
T operator*(T a,I b){for(int i=0;i<=P;i++)a[i]=a[i]*b;return a;}
T operator*(const T& a,const T& b){
    T c;
    for(int i=0;i<=P;i++)for(int j=0;j<=P;j++){
        if(i+j<P)c[i+j]=c[i+j]+a[i]*b[j];
        else c[P]=c[P]+rad(mag(a[i]*b[j]));
    }
    return c;
}
I sizeT(const T& a,int start=0){I z;for(int i=start;i<=P;i++)z=z+mag(a[i]);return z;}
T major(const T& a){T z;for(int i=0;i<=P;i++)z[i]=mag(a[i]);return z;}
// For nonnegative majorants the final slot is added, not signed.
T prod(const T& a,const T& b){
    T c;
    for(int i=0;i<=P;i++)for(int j=0;j<=P;j++){
        int k=min(i+j,P);c[k]=c[k]+a[i]*b[j];
    }
    return c;
}
T reciprocal(const T& a){
    T z;
    z[0]=inv(a[0]);
    for(int i=1;i<P;i++){
        for(int j=1;j<=i;j++)z[i]=z[i]-a[j]*z[i-j];
        z[i]=z[i]*z[0];
    }
    double d=lo(I(lo(a[0]))-sizeT(a,1));need(d>0,"analytic reciprocal");
    z[P]=rad(hi(I(mag((a*z)[P]))/d));return z;
}
T power(T a,int n){T z(I(1));for(;n;n>>=1,a=a*a)if(n&1)z=z*a;return z;}
T expT(T a){
    I y=ex(a[0]);a[0]=0;
    T z(I(1));
    for(int n=P-1;n>0;n--)z=T(I(1))+(a*z)*inv(n);
    I b=sizeT(a),e=ex(b)*powi(b,P);
    for(int n=2;n<=P;n++)e=e/n;
    z[P]=z[P]+rad(hi(e));return z*y;
}
T rms(const vector<T>& a){
    T z;for(auto &v:a)for(int i=0;i<=P;i++)z[i]=z[i]+v[i]*v[i];
    for(int i=0;i<=P;i++)z[i]=root(z[i]/double(a.size()));
    return z;
}
T avg(const vector<T>& a){T z;for(auto &v:a)z=z+v;return z*inv(double(a.size()));}
I sn[4*L],coef[A][M+1];
I sine(int i,int n){return sn[((2*i+1)*n)%(4*L)];}
I cosine(int i,int n){return sn[((2*i+1)*n+L)%(4*L)];}
void init(){
    for(int j=0;j<=L;j++){
        I x=pi*j/(2*L), y(1);
        for(int n=29;n>=3;n-=2)y=1-x*x*y/(n*(n-1));
        sn[j]=sn[2*L-j]=x*y+rad(1e-25);
    }
    for(int j=0;j<2*L;j++)sn[j+2*L]=-sn[j];
    for(int a=0;a<A;a++)for(int k=0;k<=M;k++){
        int n=2*a+1;coef[a][k]=4*n/(pi*(n*n-4*k*k));
    }
}
// Predictor only. Roundoff here is immaterial. Use the represented numbers as exact inputs.
struct D {double a[P];D(){for(double &x:a)x=0;}};
D mul(const D& a,const D& b){
    D c;for(int i=0;i<P;i++)for(int j=0;j<P-i;j++)c.a[i+j]+=a.a[i]*b.a[j];return c;
}
void add(D& a,D b,double w){for(int i=0;i<P;i++)a.a[i]+=w*b.a[i];}
D dinv(D a){
    D b;b.a[0]=1/a.a[0];for(int i=1;i<P;i++){
        for(int j=1;j<=i;j++)b.a[i]-=a.a[j]*b.a[i-j];
        b.a[i]*=b.a[0];
    }return b;
}
D dcosh(D a){
    D b,s;b.a[0]=cosh(a.a[0]);s.a[0]=sinh(a.a[0]);
    for(int i=1;i<P;i++)for(int j=1;j<=i;j++){
        b.a[i]+=j*a.a[j]*s.a[i-j]/i;s.a[i]+=j*a.a[j]*b.a[i-j]/i;
    }return b;
}
void predict(double c,double r,T *g){
    const int R=256;
    static double basis[R][M+1], mat[R][M+1];
    static bool ready=false;
    if(!ready){
        for(int i=0;i<R;i++){
            double x=(i+.5)*pi.m/(2*R);
            for(int k=0;k<=M;k++){
                basis[i][k]=cos(2*k*x);
                for(int a=0;a<A;a++)mat[i][k]+=coef[a][k].m*sin((2*a+1)*x)/(2*a+1);
            }
        }
        ready=true;
    }
    D p[M+1],k[20],q,b,one;
    one.a[0]=1;p[0]=one;q.a[0]=c;q.a[1]=r;b=q;
    for(int a=0;a<20;a++){
        D y=one;add(y,b,-1);k[a]=mul(b,dinv(y));b=mul(b,mul(q,q));
    }
    for(int it=0;it<60;it++){
        D u[M+1],v[20];
        for(int a=0;a<20;a++){
            for(int j=0;j<=M;j++)add(v[a],p[j],coef[a][j].m);
            v[a]=mul(v[a],k[a]);
        }
        for(int i=0;i<R;i++){
            D h;
            for(int j=0;j<=M;j++)add(h,p[j],mat[i][j]);
            for(int a=0;a<20;a++)add(h,v[a],2*sin((2*a+1)*(i+.5)*pi.m/(2*R))/(2*a+1));
            D z=dcosh(h);
            for(int j=0;j<=M;j++)add(u[j],z,basis[i][j]*(j?2:1));
        }
        D inv0=dinv(u[0]);for(int j=1;j<=M;j++)p[j]=mul(u[j],inv0);
    }
    for(int j=0;j<=M;j++)for(int i=0;i<P;i++){
        need(isfinite(p[j].a[i]),"predictor");g[j][i]=p[j].a[i];
    }
}

// The predictor g has mean one. K acts on its sine coefficients.
struct Cert{
    T result,q,g[M+1],u[A],h[A],k[A],lambda;
    T hsup,herr,gg;
    I alias;
    vector<T> gp,hp,C,S;
    Cert(double c,double r):gp(G),hp(G),C(G),S(G){
        q[0]=c;q[1]=r;
        predict(c,r,g);
        T rest,weighted,htail,w2,prev,hslope,sup;
        for(int j=0;j<=M;j++)for(int i=0;i<P;i++)
            rest[i]=rest[i]+g[j][i]*g[j][i]*(j?.5:1.);
        I rho=sizeT(q), strip=I(8)/N;
        for(int a=0;a<A;a++){
            int n=2*a+1;
            for(int j=0;j<=M;j++)u[a]=u[a]+g[j]*coef[a][j];
            for(int i=0;i<P;i++)rest[i]=rest[i]-u[a][i]*u[a][i]*.5;
            T y=power(q,n);
            k[a]=(T(I(1))+y)*reciprocal(T(I(1))-y)*inv(n);
            h[a]=k[a]*u[a];
            // Raised polynomial cutoff for the last modes.
            I cut=n<=N/3?I(0):powi(I(n-N/3)/(N+2-N/3),2);
            T tr=h[a]*cut;h[a]=h[a]*(1-cut);
            hsup=hsup+major(h[a]);hslope=hslope+major(h[a])*n;
            sup=sup+major(tr);
            for(int i=0;i<=P;i++){
                htail[i]=htail[i]+powi(I(mag(tr[i])),2)*.5;
                w2[i]=w2[i]+powi(i==P?I(mag(prev[i]))+mag(tr[i]):I(mag(prev[i]-tr[i])),2)*.125;
            }
            prev=tr;
        }
        need(hi(rho)<.625,"q disk");

        // Complete the tail differences through 3N. The q-dependent
        // corrections here and beyond contribute less than 1e-38.
        for(int n=N+2;n<=3*N;n+=2){
            T tr;
            for(int j=0;j<=M;j++)tr=tr+g[j]*(4/(pi*(n*n-4*j*j)));
            for(int i=0;i<=P;i++)w2[i]=w2[i]+powi(I(mag(prev[i]-tr[i])),2)*.125;
            prev=tr;
        }
        for(int i=0;i<=P;i++){
            I v;for(int j=0;j<=M;j++)v=v+mag(g[j][i]);
            // For n>=3N, differences <= 7v/n^3.
            weighted[i]=I(root(w2[i]+49*v*v/(40*powi(I(3*N-1),5))))+1e-38;
            herr[i]=I(root(htail[i]+rest[i]*powi(I(1.001)/(N+2),2)))+1e-38;
            sup[i]=sup[i]+root(rest[i]*I(1.0021)/(N+1))+1e-38;
        }

        T ht,gt;
        for(int a=0;a<A;a++)ht=ht+major(h[a])*ex(strip*(2*a+1));
        for(int j=0;j<=M;j++)gt=gt+major(g[j])*ex(strip*(2*j));
        I z=sizeT(ht), w=sizeT(gt);
        need(hi(z)<20 && hi(w)<200,"strip bounds");
        alias=1000*(1+w)*ex(z+strip*J-L*strip);
        for(int x=0;x<G;x++){
            for(int j=0;j<=M;j++)gp[x]=gp[x]+g[j]*cosine(x,2*j);
            for(int a=0;a<A;a++)hp[x]=hp[x]+h[a]*sine(x,2*a+1);
            T a=expT(hp[x]),d=expT(hp[x]*I(-1));
            C[x]=(a+d)*I(.5);S[x]=(a-d)*I(.5);
        }
        T m=avg(C),l=reciprocal(m);
        for(int i=0;i<P;i++)lambda[i]=l[i].m;
        gg=rms(gp);
        T cf=major(expT(hsup));
        T odd=(expT(hsup)-expT(hsup*I(-1)))*I(.5);
        T tailExp=major(expT(sup));
        T sinc=major(odd*reciprocal(hsup));
        T delta=prod(prod(prod(cf,herr),sup),tailExp)+prod(weighted,prod(hslope,sinc));
        T ds=prod(prod(herr,cf),tailExp);
        vector<T> res(G);
        for(int x=0;x<G;x++)res[x]=C[x]-gp[x]*m;
        T one(I(1)), sampling;
        for(int i=0;i<=P;i++)sampling[i]=alias;
        T e=prod(major(lambda),rms(res)+sampling+prod(gg,delta));
        T diag=major(one-lambda*m)+prod(major(lambda),delta+sampling);
        vector<T> sp(G);
        for(int x=0;x<G;x++)sp[x]=lambda*S[x];
        need(lo(lambda[0]-sizeT(lambda,1))>0,"nonzero relaxation");
        T jnorm;
        T base=jacobian(sp,major(odd));
        T ks=major(k[0]);
        T rows;
        for(int i=0;i<=P;i++){
            I y=(i?I(0):inv(N));
            for(int a=0;a<A;a++)y=y+2*I(mag(k[a][i]))*mag(k[a][i]);
            rows[i]=I(root(y))+1e-32;
        }
        jnorm=base+prod(gg,prod(rows,prod(major(lambda),ds)));
        jnorm=jnorm+diag;
        // Componentwise validation of the analytic family.
        T y; bool valid=false;
        for(int it=0;it<600;it++){
            T expBound=prod(cf,major(expT(sup+prod(rows,y))));
            T d2=prod(major(lambda),prod(expBound,prod(ks,prod(gg,rows)+T(I(2)))));
            T t=e+prod(jnorm,y)+prod(d2,prod(y,y));
            valid=true;
            for(int i=0;i<=P;i++)if(!(hi(t[i])<lo(y[i])))valid=false;
            if(valid){
                need(hi(sizeT(jnorm)+2*sizeT(d2)*sizeT(y))<1,"contraction");
                // y controls the mean through an L2 perturbation of h.
                T re=delta+sampling+prod(expBound,prod(ks,y));
                result=m;
                for(int i=0;i<=P;i++)result[i]=result[i]+rad(mag(re[i]));
                result=result*(2/pi)-T(I(1));
                break;
            }
            for(int i=0;i<=P;i++)y[i]=max(y[i].m,hi(t[i])*1.002+1e-18);
            need(hi(sizeT(y))<.005,"no small enclosure");
        }
        need(valid,"iteration limit");
    }
    T jacobian(const vector<T>& sp,T cf){
        vector<T> col(G),sum(G);
        T trace,ali;
        for(int n=1;n<=J;n+=2){
            T mu;
            for(int x=0;x<G;x++){
                col[x]=(sp[x]*k[n/2])*(sq2*sine(x,n));
                mu=mu+col[x];
            }
            mu=mu*inv(G);
            I beta=2*sq2/(pi*n);
            for(int x=0;x<G;x++){
                T y=col[x]-gp[x]*mu;
                for(int i=0;i<P;i++)trace[i]=trace[i]+y[i]*y[i];
                sum[x]=sum[x]+y*beta;
            }
            ali=ali+major(k[n/2])*(sizeT(lambda)*alias*2);
        }
        for(int x=0;x<G;x++)for(int i=0;i<P;i++)trace[i]=trace[i]-sum[x][i]*sum[x][i];
        T z;
        I k0=mag(k[(J+1)/2][0]);
        T upper=prod(gg,prod(major(lambda),cf));
        need(hi(sizeT(upper))<1e6,"large tail multiplier");
        for(int i=0;i<P;i++)z[i]=root(trace[i]/G)+sizeT(ali)+k0*upper[i]+1e-9;
        T alt=prod(upper,major(k[0]));
        z[P]=alt[P]+1e-9;
        return z;
    }
};
I derivative(T v,int p,I t,int order,double r){
    I d;
    for(int j=p-1;j>=order;j--){
        I z=v[j];
        for(int l=0;l<order;l++)z=z*(j-l);
        d=d*t+z;
    }
    I b=mag(t),rem;
    need(hi(b)<1,"Taylor range");
    // Differentiate t^p times the bounded holomorphic remainder.
    for(int l=0;l<=order;l++){
        I a=powi(b,p-order+l)/powi(1-b,l);
        for(int j=0;j<order-l;j++)a=a*(p-j);
        for(int j=0;j<l;j++)a=a*(order-j);
        rem=rem+a;
    }
    return (d+rad(hi(rem*mag(v[p]))))/powi(I(r),order);
}
// k=-pi H', U has sign opposite L_HH, V has sign of L_HHH.
struct Shape{ I W,L1,L2,L3,P2; };
Shape shape(I q,I s,I d,I f,I z,I w,I e,I Wp,I Wpp){
    I v=inv(1+d);
    I v2=powi(v,2),v3=v2*v;
    I j=f*v2, jp=z*v2-2*f*f*v3;
    I jpp=w*v2-6*f*z*v3+6*powi(f,3)*v3*v;
    I k=v/q+s*j;
    I kp=-v/(q*q)-2*j/q+s*jp;
    I kpp=2*v/powi(q,3)+3*j/(q*q)-3*jp/q+s*jpp;
    I W=d/(q*f)+s*d*v;
    I a1=1-d*z/powi(f,2);
    I a2=-z/f-d*w/powi(f,2)+2*d*z*z/powi(f,3);
    I a3=-2*w/f+3*z*z/powi(f,2)-d*e/powi(f,2)+6*d*z*w/powi(f,3)-6*d*powi(z,3)/powi(f,4);
    I Wppp=(a3-3*a2/q+6*a1/(q*q)-6*d/(powi(q,3)*f))/q+s*jpp-3*jp/q+3*j/(q*q)-2*d*v/powi(q,3);
    I A=kp/k+2*Wp/W, B=A+kp/k;
    I Ap=kpp/k-powi(kp/k,2)+2*Wpp/W-2*powi(Wp/W,2);
    I U=Wpp-A*Wp;
    I V=Wppp-(A+B)*Wpp+(A*B-Ap)*Wp;
    need(lo(k)>0 && lo(W)>0,"positive k and W");
    return Shape{W,pi*pi*Wp/(k*W*W),-powi(pi,3)*U/(powi(k,2)*powi(W,2)),
                 powi(pi,4)*V/(powi(k,3)*powi(W,2)),-U*W*W-2*pi*Wp*Wp};
}
I tail_curvature(I q,I qs,I B,I B1,I B2,I B3,I Wp){
    // Work with q times U. qs bounds -q log q even at zero.
    I d=q*B, f=B+q*B1, z=2*B1+q*B2, w=3*B2+q*B3;
    I v=inv(1+d), j=f*v*v, jp=z*v*v-2*f*f*v*v*v;
    I R=B/f, R1=(B1-R*z)/f, R2=(B2-R*w-2*R1*z)/f;
    I W=R+qs*B*v, qw=q*(R1-B*v)+qs*j;
    I qWpp=q*R2+qs*jp-2*j+B*v;
    I qA=(-v-2*q*j+qs*q*jp)/(v+qs*j)+2*qw/W;
    need(lo(W)>0 && hi(qA)<0,"scaled curvature coefficient");
    return qWpp-qA*Wp;
}
// C = 2 d'(0), the leading deficit coefficient.
I leading;
double hLo=1,hHi=0,smallLo=1,smallHi=0,largeLo=2,largeHi=0;
void check_curvature(double maxThird,double minLeft,double maxRight,double minTail){
    need(maxThird<0 && minLeft>0 && maxRight<0 && minTail>0,"curvature signs");
}
double maxV=-1e100,minP=1e100,maxP=-1e100,minU=1e100;
bool found_level=false,found_min=false;
// mode +1 / -1 proves a sign. Mode 0 brackets a zero with negative derivative.
void test(double c,double r,double width,int mode){
    Cert cert(c,r);
    T v=cert.result;
    int p=P;
    if(c==0){
        for(int j=0;j<P;j++)v[j]=v[j+1]/r;
        p--;
    }
    double lower=1e3,upper=-1e3,second=-1e3;
    bool left=false,right=false;
    const int cells=(c>5./64 && c<6./64)?4096:(c<27./64?1024:128);
    if(c==0){
        leading=2*v[0];
        need(lo(leading)>4.03001 && hi(leading)<4.05999,"leading constant");
    }
    for(int j=c==0?0:-cells;j<cells;j++){
        double a=c+j*width/cells,b=c+(j+1)*width/cells;
        I q((a+b)*.5,(b-a)*.5),t=(q-c)/r; // dyadic endpoints
        I d=derivative(v,p,t,0,r),f=derivative(v,p,t,1,r);
        I z=derivative(v,p,t,2,r),w=derivative(v,p,t,3,r);
        I s=neglog(b);
        if(a!=0)s=s+I(.5,.5)*(neglog(a)-s);
        I Wp;
        if(c==0){
            I factor=(d+q*f)/powi(1+q*d,2);
            need(lo(d)>0 && lo(factor)>0,"first box");
            Wp=(q*f*f-d*(f+q*z))/powi(d+q*f,2)+s*factor-d/(1+q*d);
            if(a==0)need(lo(Wp)>0,"initial sign");
            I qs=I(0.5,0.5)*b*neglog(b);
            if(a!=0)qs=q*s;
            I qU=tail_curvature(q,qs,d,f,z,w,Wp);
            minU=min(minU,lo(qU));
            need(lo(qU)>0,"positive qU");
            f=d+q*f;d=q*d;
        }else{
            need(lo(d)>0,"positive deficit");
            Wp=1/(q*(1+d))-d/(q*q*f)-d*z/(q*f*f)+s*f/powi(1+d,2);
            I Wpp=-(1+d+q*f)/powi(q*(1+d),2)-1/(q*q)
                   +2*d/(q*q*q*f)+2*d*z/powi(q*f,2)
                   -z/(q*f)-d*w/(q*f*f)+2*d*z*z/(q*powi(f,3))
                   -f/(q*powi(1+d,2))+s*(z/powi(1+d,2)-2*f*f/powi(1+d,3));
            second=max(second,hi(Wpp));
            if(c<27./64){
                Shape g=shape(q,s,d,f,z,w,derivative(v,p,t,4,r),Wp,Wpp);
                I H=s/(pi*(1+d));
                if(c<5./64){
                    maxP=max(maxP,hi(g.P2));
                    need(hi(g.P2)<0,"right curvature ratio");
                }else{
                    maxV=max(maxV,hi(g.L3));
                    need(hi(g.L3)<0,"negative third derivative");
                }
                if(c>3./16){
                    minP=min(minP,lo(g.P2));
                    need(lo(g.P2)>0,"left curvature ratio");
                }
                if(c>26./64){
                    if(j==-cells)need(lo(g.W)>1,"start of level bracket");
                    if(j==cells-1)need(hi(g.W)<1,"end of level bracket");
                    if(lo(g.W)<=1 && hi(g.W)>=1){
                        found_level=true;
                        I coeff=-pi*pi*leading*ex(-pi*H)/(2*g.L1);
                        hLo=min(hLo,lo(H)); hHi=max(hHi,hi(H));
                        largeLo=min(largeLo,lo(coeff));largeHi=max(largeHi,hi(coeff));
                        need(lo(H)>.025051 && hi(H)<.025199,"limit height");
                        need(lo(coeff)>.98001 && hi(coeff)<1.00999,"large-step coefficient");
                    }
                }
                if(mode==0 && lo(Wp)<=0 && hi(Wp)>=0){
                    found_min=true;
                    I coeff=-g.L3/(24*g.L2);
                    smallLo=min(smallLo,lo(coeff));smallHi=max(smallHi,hi(coeff));
                    need(lo(coeff)>.29001 && hi(coeff)<.51999,"small-step coefficient");
                }
            }
            if(mode==0){
                need(hi(Wpp)<-5,"curvature");
                if(lo(Wp)<=0 && hi(Wp)>=0){
                    I H=s/(pi*(1+d));
                    need(lo(H)>.270001 && hi(H)<.279999,"physical height");
                }
                if(lo(Wp)>0)left=true;
                if(left && hi(Wp)<0)right=true;
            }
        }
        need(lo(f)>0,"positive slope");
        if(mode==1)need(lo(Wp)>.005,"positive sign");
        if(mode==-1)need(hi(Wp)<-.005,"negative sign");
        lower=min(lower,lo(Wp));upper=max(upper,hi(Wp));
    }
    if(mode==0)need(left && right,"bracket");
    printf("q [%.8f, %.8f]  ",c==0?0.:c-width,c+width);
    if(mode==1)printf("W' lower %.5f\n",lower);
    if(mode==-1)printf("W' upper %.5f\n",upper);
    if(mode==0)printf("bracketed, 0.27 < H_min < 0.28, W'' upper %.5f\n",second);
}
// Auxiliary inequalities for Section 4. Decimal goals are compared
// with extra slack, since the constants in the text are exact decimals.
void check_strip(int exponent1000=104,int integral100=210){
    // Check the coefficients themselves so that a smaller, invalid
    // majorant cannot pass merely by making the end inequalities easier.
    need(exponent1000==2*32+40,"second exponent needs 2*.032+.04");
    need(integral100==160+50,"joint integral needs 1.6+.5");
    const I variation=I(exponent1000)/1000, primitive=I(integral100)/100;
    const I e=inv(3800), tau(8.25), d=I(1)/11;
    need(hi(ex(-tau))<lo(e) && hi(ex(.04))<1.04099 && hi(ex(variation))<1.1099,
         "strip exponentials");
    need(hi((1+d*d)/(1-d*d/2))<1.02009 && hi(8/pi)<2.5599,"density");
    // e^x >= (10/3)(x+1-log(10/3)) >= (10/3)x -1.
    need(lo(ex(1.30))>3.4,"tanh tangent");
    need(hi(pi*pi/12)<.90699*.90699 && hi(1+1/(1-d*d/2))<2.0999,
         "real norm and Hessian");
    I min2=I(2.56,1e-15)+16/(pi*pi)*primitive*ex(-I(3.2,1e-15));
    need(hi(min2)<2.69877099 && hi(min2)<1.6499*1.6499 && hi(1.05*d*d)<.00899,"kernel variation");
    need(hi(.5+1.65*d+.009)<.66999 && hi(.907+2.263*d+.009)<1.12999
         && hi(.907+1.01*1.6*d)<1.05999 && root(I(5.12))<2.263,"operator costs");
    need(hi(4*1.01/pi*(1+e*e))<1.29999 && hi(2*neglog(.5)+1.6*d+.009)<1.54999,
         "mass and logarithmic kernel");
    need(hi(pi*pi/12)<.82299 && hi(pi*pi/8)<1.23999 && hi(2*neglog(.5))<1.38999,"integrated images");
    need(hi(.65*(1.041*1.39+1.11*.823)+.01)<1.99999
         && hi(2*(3*e+4*e*e/(1-e*e)))<.00999,"image costs");
    need(hi(I(1.30)*(1+I(1.11)))<2.75999 && hi(I(1.30)*1.11)<1.45999,
         "small measures");
    need(110*16+10*(155+124)==4550 && hi(I(1.10)*tau+1.55+1.24)<11.87999
         && hi(I(1.10)*(tau+1)+1.4)<11.57999,"small measure costs");
    I h=1.01*I(1.041)*.016;
    const I dz=h+1.46*variation*e;
    need(hi(h+2.76*e)<.01799 && hi(dz)<.0168625199 && hi(dz)<.01699,"normalization");
    printf("joint square upper %.10f, Z variation upper %.10f\n",hi(min2),hi(dz));
    double p[]={.67,1.13,1.06},c[]={4.55,11.88,11.58},b[]={2,2,0};
    double r[]={.016,.04,.032},goal[]={.0154,.0287,.0268};
    const double bound[]={.749724,.514739,.599499};
    for(int i=0;i<3;i++){
        I value=(p[i]*h+(2.76*c[i]+b[i])*e)/.982;
        I slope=(p[i]*h+(1.46*c[i]+b[i])*variation*e+.017*r[i])/(.982*r[i]);
        need(hi(value)<goal[i]-1e-7 && hi(slope)<bound[i]-1e-9 && hi(slope)<.75999,"strip fixed point");
        printf("strip component %d: scaled derivative upper %.10f\n",i+1,hi(slope));
    }
    need(hi(.032+neglog(.982))<.05099 && hi(2*I(.051)/(.75*.75))<.18199,
         "Cauchy estimates");
    need(lo(1-I(.182)/(.932*.932))>.79001
         && hi(8*1.068*ex(.051)*81*ex(-9))<.09999,"strip sign");
    puts("PASS: auxiliary strip bounds");
}
int main(){
  try{
    need(fegetround()==FE_TONEAREST,"rounding mode");
    init();check_strip();
    need(hi(ex(-pi*pi/18))<74./128,"overlap");
    test(0,1./32,1./64,1);
    for(int j=1;j<30;j++)test((2*j+1)/128.,1./64,1./128,(j<12)-(j>12));
    for(int j=60;j<74;j++)test((2*j+1)/256.,1./128,1./256,-1);
    need(found_level && found_min,"enclosed critical levels");
    check_curvature(maxV,minP,maxP,minU);
    printf("min qU %.6g, max L_HHH %.6g, max right P2 %.6g, min left P2 %.6g\n",minU,maxV,maxP,minP);
    printf("limit half-height [%.8f, %.8f], small-step coefficient [%.6f, %.6f], large-step coefficient [%.6f, %.6f]\n",
           hLo,hHi,smallLo,smallHi,largeLo,largeHi);
    puts("PASS: peak convexity inequalities, limiting level and both expansions");
    puts("PASS: positivity of d', one simple zero of W', overlap at T=9");
    for(int j=0;j<6;j++){
        bool rejected=false;
        try{
            if(j==0)test(25./128,1./64,1./128,1);
            if(j==1)test(25./128,1./64,1./128,-1);
            if(j==2)test(1./128,1./128,1./128,1);
            if(j==3)check_strip(80,210);
            if(j==4)check_strip(104,185);
            if(j==5)check_curvature(maxV,maxP,minP,minU);
        }catch(const runtime_error& e){
            printf("negative control %d rejected: %s\n",j+1,e.what());
            rejected=true;
        }
        need(rejected,"negative control accepted");
    }
  }catch(exception& e){fprintf(stderr,"FAILED %s\n",e.what());return 1;}
}
