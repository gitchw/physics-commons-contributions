// PC-91531. Standard C++11, IEEE binary64, round to nearest, no fast math or contraction.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
using namespace std;
using V=vector<double>;
using Mat=vector<V>;
static_assert(numeric_limits<long double>::digits>=64,"extended accumulators required");
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53,"binary64 required");
void test(bool ok,const char* what){
    if(!ok){fprintf(stderr,"REJECT: %s\n",what);exit(1);}
}
#ifndef BODIES
#define BODIES 5
#endif
constexpr int n=BODIES, pairs=(n-1)/2;
constexpr int H=n==5?52:n==7?64:78, N=n==5?40:n==7?52:64, M=n==5?18:n==7?22:25, P=6, L=2*H+1, NS=6*H;
static_assert(H>=2*M && N<=H && P==6,"sizes");
#if BODIES==5
constexpr double S=1.3763819204711736,fstart=1.3281310261040551;
constexpr double ds[]={0,1.1755705045849463,1.9021130325903071};
#elif BODIES==7
constexpr double S=2.3047648709624865,fstart=1.4488033448669218;
constexpr double ds[]={0,.86776747823511624,1.5636629649360596,1.9498558243636472};
#elif BODIES==9
constexpr double S=3.3248276886442480,fstart=1.5146824538810482;
constexpr double ds[]={0,.68404028665133747,1.2855752193730787,1.7320508075688773,1.9696155060244161};
#endif
double sq(double a){return a*a;}
double up(double x){
    test(isfinite(x)&&x>=0&&x<1e100,"invalid bound");
    return x*1.00000000001+1e-280;
}
bool second;
double mid,halfwidth;
struct Mode {
    int k; bool v;
    int grade()const{return (abs(k)+(v&&second))%2;}
    double link(int j)const{
        int l=(((2*k+!v)*j)%(2*n)+2*n)%(2*n);
        int m=l%n;return (l<n?1:-1)*ds[min(m,n-m)];
    }
    double w()const{return 1+sq(k)/4096;}
};
vector<Mode> modes;
int low,num,wide,ia,ib,iz;
void setup(bool s){
    second=s; modes.clear();
    for(int m=0;m<=H+M;m++){
        for(int k:{-m,m}){
            if((1+2*k)%n && (s || !(k%2))){
                if(k==0)ia=modes.size();
                if(k==-1)ib=modes.size();
                modes.push_back({k,false});
            }
            if(k>0 && k%n && (s || k%2)){
                if(k==1)iz=modes.size();
                modes.push_back({k,true});
            }
            if(!m)break;
        }
        if(m==M)low=modes.size();
        if(m==N)num=modes.size();
    }
    wide=modes.size();
}
Mat inverse(Mat a){ // only proposes a preconditioner
    int n=int(a.size()); Mat b(n,V(n));
    for(int i=0;i<n;i++) b[i][i]=1;
    for(int i=0;i<n;i++){
        int h=i;
        for(int j=i+1;j<n;j++)if(abs(a[j][i])>abs(a[h][i]))h=j;
        swap(a[h],a[i]);swap(b[h],b[i]);
        double p=a[i][i]; test(abs(p)>1e-10,"pivot");
        for(int k=0;k<n;k++){a[i][k]/=p;b[i][k]/=p;}
        for(int j=0;j<n;j++)if(j!=i){
            double t=a[j][i];
            for(int k=0;k<n;k++){a[j][k]-=t*a[i][k];b[j][k]-=t*b[i][k];}
        }
    }
    return b;
}
// For a pair j, kernels U, V, W act on dA, dA*, dB in the horizontal force.
// The vertical row uses W*/2, W/2, -2U.
template<class Read>
double entry(Mode o,Mode i,Read get){
    int k=o.k,h=i.k;
    if(!o.v && !i.v)return get(0,k-h)+get(1,k+h);
    if(!o.v &&  i.v)return .5*(get(2,k-h)+get(2,k+h));
    if( o.v && !i.v)return get(2,h-k)+get(2,k+h);
    return -2*(get(0,k-h)+get(0,k+h));
}
double cs[H+1][NS],sn[H+1][NS];
void tables(){
    for(int k=0;k<=H;k++)for(int h=0;h<NS;h++){
        double a=2*acos(-1.)*k*h/NS;cs[k][h]=cos(a);sn[k][h]=sin(a);
    }
}
// Untrusted quadrature, continuation and interpolation. Nothing here has
// to be correctly rounded or to have a certified quadrature error.
V sample(V& x,double q){
    double t=sqrt(q);
    V res(num+1),sc(num),data(num+1+pairs*(H+1));
    for(int i=0;i<num;i++)sc[i]=modes[i].grade()?t:1;
    for(int step=0;step<14;step++){
        double f=x[num]; Mat a(low+1,V(low+1));
        for(int i=0;i<num;i++){
            Mode o=modes[i];double d=f*o.k+!o.v;
            res[i]=-S*d*d*x[i];
            if(i<low){a[i][i]=-S*d*d; a[i][low]=-2*S*d*o.k*x[i];}
        }
        if(second){a[low][ib]=1;a[low][ia]=-1;res[num]=x[ib]-x[ia];}
        else{a[low][iz]=1;res[num]=x[iz]-1;}
        for(int j=1;j<=pairs;j++){
            double ker[3][L]={};
            double ar[NS]={},ai[NS]={},b[NS]={},r[NS],u[NS],vr[NS],vi[NS],wr[NS],wi[NS];
            for(int i=0;i<num;i++){
                Mode o=modes[i];int k=abs(o.k);double v=x[i]*sc[i]*o.link(j);
                for(int h=0;h<NS;h++){
                    if(o.v)b[h]+=v*cs[k][h];
                    else{ar[h]+=v*cs[k][h];ai[h]+=(o.k<0?-v:v)*sn[k][h];}
                }
            }
            for(int h=0;h<NS;h++){
                double A=ar[h],I=ai[h],B=b[h];
                r[h]=1/sqrt(A*A+I*I+B*B);
                double r3=r[h]*r[h]*r[h],r5=r3*r[h]*r[h];
                u[h]=-.5*r3+1.5*B*B*r5;
                vr[h]=-1.5*(A*A-I*I)*r5; vi[h]=-3*A*I*r5;
                wr[h]=-3*A*B*r5;wi[h]=-3*I*B*r5;
                ar[h]*=r3;ai[h]*=r3;b[h]*=r3;
            }
            for(int k=0;k<=H;k++){
                double R=0,U=0,X=0,Y=0,Z=0,T=0;
                for(int h=0;h<NS;h++){
                    double c=cs[k][h],s=sn[k][h];
                    R+=r[h]*c;U+=u[h]*c;X+=vr[h]*c;Y+=vi[h]*s;Z+=wr[h]*c;T+=wi[h]*s;
                }
                data[num+1+(j-1)*(H+1)+k]=(!second && k%2)?0:R/(NS*(k%2?t:1));
                ker[0][H+k]=ker[0][H-k]=U/NS;
                ker[1][H+k]=(X+Y)/NS;ker[1][H-k]=(X-Y)/NS;
                ker[2][H+k]=(Z+T)/NS;ker[2][H-k]=(Z-T)/NS;
            }
            for(int i=0;i<num;i++){
                Mode o=modes[i];int k=abs(o.k);double sum=0;
                for(int h=0;h<NS;h++)
                    sum+=o.v?2*b[h]*cs[k][h]:ar[h]*cs[k][h]+ai[h]*(o.k<0?-1:1)*sn[k][h];
                res[i]+=sum*o.link(j)/(NS*sc[i]);
                if(i<low)for(int h=0;h<low;h++)
                    a[i][h]+=o.link(j)*modes[h].link(j)*sc[h]/sc[i]*
                        entry(o,modes[h],[&](int l,int p){return ker[l][H+p];});
            }
        }
        double err=0;for(double v:res)err+=abs(v);
        if(err<5e-12 || step==13){copy(x.begin(),x.end(),data.begin());return data;}
        Mat inv=inverse(a);
        for(int i=0;i<=low;i++){
            double s=inv[i][low]*res[num];
            for(int h=0;h<low;h++)s+=inv[i][h]*res[h];
            x[i==low?num:i]-=s;
        }
        for(int i=low;i<num;i++)x[i]+=res[i]/(S*sq(f*modes[i].k+!modes[i].v));
    }
    exit(2);
}
using Poly=array<double,P+1>;
using Center=vector<Poly>;
Center predict(V& x){
    Mat v(P+1,V(P+1)),y;
    for(int i=0;i<=P;i++){
        double a=-cos(acos(-1.)*(i+.5)/(P+1));
        v[i][0]=1;for(int k=1;k<=P;k++)v[i][k]=a*v[i][k-1];
        y.push_back(sample(x,mid+a*halfwidth));
    }
    Mat b=inverse(v);Center c(y[0].size()); for(auto& p:c)p.fill(0);
    for(int i=0;i<=P;i++)for(int k=0;k<=P;k++)for(int j=0;j<(int)c.size();j++)
        c[j][i]+=b[i][k]*y[k][j];
    for(Poly& p:c)for(auto& z:p)if(abs(z)<3e-15)z=0;
    return c;
}
// Validated arithmetic. A Series holds a finite polynomial plus a uniform
// Wiener-norm error. offset determines which frequencies carry sqrt(q).
struct Series{
    int offset;
    V a;
    double e=0;
    Series(int g=0):offset(g),a((P+1)*L){}
    double& at(int p,int k){return a[p*L+H+k];}
    double val(int p,int k)const{return abs(k)<=H?a[p*L+H+k]:0;}
    double n()const{double z=0;for(double x:a)z+=abs(x);return up(z);}
    double bound()const{return up(n()+e);}
};
Series flip(Series x){
    for(int p=0;p<=P;p++)for(int k=1;k<=H;k++)swap(x.at(p,k),x.at(p,-k));
    return x;
}
Series add(Series x,const Series& y,double scale=1){
    test(x.offset==y.offset,"grade");
    double z=x.n()+abs(scale)*y.n();
    for(int i=0;i<(int)x.a.size();i++)x.a[i]+=scale*y.a[i];
    x.e=up(x.e+abs(scale)*y.e+1e-15*z);
    return x;
}
Series mul(const Series& x,const Series& y,double scale=1){
    Series z(x.offset^y.offset);
    // Accumulate before truncating, including terms from q = mid + halfwidth*h.
    constexpr int B=4*H+1;
    vector<long double> c((2*P+2)*B);
    for(int p=0;p<=P;p++)for(int k=-H;k<=H;k++){
        double a=x.val(p,k);
        if(!a)continue;
        int bit=(abs(k)+x.offset)%2;
        for(int d=0;d<=P;d++){
            long double* out=&c[(p+d)*B+2*H+k];
            const double* in=&y.a[d*L+H];
            if(!bit){
                for(int l=-H;l<=H;l++)out[l]+=a*in[l];
            }else{
                for(int l=-H;l<=H;l++){
                    double t=a*in[l];
                    if((abs(l)+y.offset)%2){
                        out[l]+=mid*t;out[l+B]+=halfwidth*t;
                    }else out[l]+=t;
                }
            }
        }
    }
    double loss=0;
    for(int p=0;p<=2*P+1;p++)for(int k=-2*H;k<=2*H;k++){
        double a=scale*c[p*B+2*H+k];
        if(p<=P && abs(k)<=H)z.at(p,k)=a;
        else loss+=abs(a);
    }
    double a=x.n(),b=y.n();
    z.e=up(loss+abs(scale)*(x.e*(b+y.e)+a*y.e+1.5e-15*a*b));
    return z;
}
struct Pair {
    Series a,b,r;
    Series fa,fb;
    Series ker[3];
    double defect;
    void compute(const Center& c,int j,double radius){
        b.offset=second;
        double mass=0,ma=0,mb=0;
        for(int i=0;i<num;i++){
            Mode o=modes[i];
            for(int p=0;p<=P;p++){
                double v=c[i][p]*o.link(j);
                mass+=abs(c[i][p]);(o.v?mb:ma)+=abs(v);
                if(o.v)b.at(p,o.k)=b.at(p,-o.k)=v*.5;
                else a.at(p,o.k)=v;
            }
        }
        a.e=up(1.5e-15*ma);b.e=up(1.5e-15*mb);
        for(int k=0;k<=H;k++)for(int p=0;p<=P;p++)
            r.at(p,k)=r.at(p,-k)=c[num+1+(j-1)*(H+1)+k][p];
        double dc=r.at(0,0);
        for(int p=1;p<=P;p++)dc-=abs(r.at(p,0));
        test(dc>.1 && r.n()<3 && mass<5,"inverse distance sign or size");
        Series one;one.at(0,0)=1;
        Series dist=add(mul(a,flip(a)),mul(b,b));
        Series rr=mul(r,r);
        Series err=add(one,mul(dist,rr),-1);
        // One untrusted improvement. Restore exact evenness explicitly.
        Series better=add(r,mul(r,err,.5));
        for(int p=0;p<=P;p++)for(int k=0;k<=H;k++)
            r.at(p,k)=r.at(p,-k)=better.val(p,k);
        dc=r.at(0,0);for(int p=1;p<=P;p++)dc-=abs(r.at(p,0));
        test(dc>.1 && r.n()<3,"corrected distance");
        rr=mul(r,r);
        Series ar=mul(a,r),br=mul(b,r);
        defect=add(one,add(mul(ar,flip(ar)),mul(br,br)),-1).bound();
        test(defect<.01,"distance residual");
        fa=mul(ar,rr);fb=mul(br,rr);
        fa.e=up(fa.e+1.6*defect*fa.bound());
        fb.e=up(fb.e+1.6*defect*fb.bound());
        r.e=up(r.n()*defect);
        Series cube=mul(mul(r,r),r);
        // Change in squared distance relative to the center.
        double A=a.bound(),B=b.bound(),v=2*radius;
        double change=up(2*v*sq(r.bound())*(max(A,B)+v));
        test(change<.01,"distance on ball");
        Series r5=mul(mul(r,r),cube);
        Series t=mul(mul(b,b),r5,1.5);
        ker[0]=add(t,cube,-.5);
        ker[1]=mul(mul(a,a),r5,-1.5);
        ker[2]=mul(mul(a,b),r5,-3);
        // For p=3/2 and 5/2, norm of (1+E)^(-p)-1 is <= 3 ||E||.
        double s=3*change, w=up(3*v*(1+s)*r5.bound());
        ker[0].e=up(ker[0].e+s*(t.bound()+.5*cube.bound())+w*(B+v));
        ker[1].e=up(ker[1].e+s*ker[1].bound()+w*(A+v));
        ker[2].e=up(ker[2].e+s*ker[2].bound()+w*(max(A,B)+v));
    }
};
double sizep(const Poly& a,int first=0){
    double v=0;for(int i=first;i<=P;i++)v+=abs(a[i]);return up(v);
}
double weight(int i){return i==low?1:modes[i].w();}
struct Cert{
    Center c;
    double q,h,rad,Y,Z,R,def,tail,lowZ,noise;
    // Enclose F on the proposed center polynomial. Derivatives have
    // unbounded multipliers, so keep the kinetic polynomial through degree 3P.
    double residual(Pair* links,const V& col,double ct,double bound){
        double y=0,e=0;
        for(int u=0;u<pairs;u++){
            Pair& d=links[u];
            e+=2*d.fa.e+4*d.fb.e+4e-15*(d.fa.n()+2*d.fb.n());
        }
        for(int p=0;p<=P;p++)y+=col[low]*abs(second?c[ib][p]-c[ia][p]:c[iz][p]-(p==0));
        for(int i=0;i<wide;i++){
            Mode o=modes[i];int k=o.k;
            if(abs(k)>H)continue;
            double a[3*P+1]={},mass=0;
            if(i<num)for(int p=0;p<=P;p++)for(int l=0;l<=P;l++)for(int m=0;m<=P;m++){
                double t=-S*(k*c[num][l]+(!l&&!o.v))*(k*c[num][m]+(!m&&!o.v))*c[i][p];
                a[p+l+m]+=t;
                mass+=S*(abs(k*c[num][l])+(!l&&!o.v))*(abs(k*c[num][m])+(!m&&!o.v))*abs(c[i][p]);
            }
            for(int j=1;j<=pairs;j++)for(int p=0;p<=P;p++){
                Pair& d=links[j-1];
                double t=o.link(j)*(o.v?2*d.fb.val(p,k):d.fa.val(p,k));
                a[p]+=t;mass+=abs(t);
            }
            for(double t:a)y+=(i<low?col[i]:ct)*abs(t);
            e+=5e-14*mass;
        }
        return up(y+bound*(e+1e-14));
    }
    void verify(double radius){
        mid=q;halfwidth=h;rad=radius;
        Pair d[pairs];for(int j=1;j<=pairs;j++)d[j-1].compute(c,j,rad);
        def=0;for(auto& pair:d)def=max(def,pair.defect);
        double f=c[num][0],df=up(sizep(c[num],1)+rad);
        test(f-df>1 && f+df<2.2 && c[iz][0]-sizep(c[iz],1)>.35 &&
            c[ia][0]-sizep(c[ia],1)>.5,"branch range");
        // First low columns, scalar column, then high inputs through M+H.
        Mat D(low+1,V(wide+1)),E=D;
        for(int i=0;i<low;i++){
            Mode o=modes[i];int k=o.k;
            for(int j=0;j<wide;j++){
                Mode in=modes[j];int ix=j+(j>=low);
                double gate=in.grade()&&!o.grade()?q:1;
                double slope=in.grade()&&!o.grade()?h:0;
                double v=0;
                for(int b=0;b<=P;b++){
                    double t=0;
                    for(int l=1;l<=pairs;l++){
                        t+=o.link(l)*in.link(l)*entry(o,in,[&](int a,int m){return d[l-1].ker[a].val(b,m);});
                    }
                    if(!b)D[i][ix]=t*gate;
                    else E[i][ix]+=abs(t*gate+v*slope);
                    v=t;
                }
                E[i][ix]+=abs(v*slope);
            }
            double g=k*f+!o.v;
            D[i][i]-=S*sq(g);E[i][i]+=S*abs(k)*df*(2*abs(g)+abs(k)*df);
            D[i][low]=-2*S*k*g*c[i][0];
            E[i][low]=2*S*abs(k)*(abs(g)*(sizep(c[i],1)+rad)+abs(k)*df*(sizep(c[i])+rad));
        }
        if(second){D[low][ib]=1;D[low][ia]=-1;}else D[low][iz]=1;
        double err=0,norm=0;
        for(auto& a:d){
            Series* b=a.ker;
            err+=4*(b[2].e+max(b[0].e+b[1].e,4*b[0].e));
            norm+=4*(b[2].bound()+max(b[0].bound()+b[1].bound(),2*b[0].bound()));
            for(int l=0;l<3;l++)test(b[l].bound()<32,"kernel range");
        }
        Mat block=D;for(auto& row:block)row.resize(low+1);
        Mat inv=inverse(block);
        V col(low+1);
        for(int j=0;j<=low;j++){
            for(int i=0;i<=low;i++)col[j]+=abs(inv[i][j])*weight(i);
            col[j]=up(col[j]);
        }
        double cw=*max_element(col.begin(),col.end());
        test(cw<30,"inverse size");
        double l=1./(M+1),a=f-l;
        double ct=up((l*l+1./4096)/((S-1e-12)*a*a));
        Y=residual(d,col,ct,max(cw,ct));
        noise=up(cw*err);
        lowZ=0;
        for(int j=0;j<=wide;j++){
            double sum=0;
            for(int i=0;i<=low;i++){
                double z=i==j?1:0;
                for(int b=0;b<=low;b++)z-=inv[i][b]*D[b][j];
                sum+=abs(z)*weight(i)+col[i]*E[i][j];
            }
            // Covers finite matrix construction, roundoff in the dot
            // products and the approximate algebraic constants.
            double w=j<=low?weight(j):modes[j-1].w();
            lowZ=max(lowZ,up((sum+1e-3)/w));
        }
        double xt=rad;for(int i=low;i<num;i++)xt+=modes[i].w()*sizep(c[i]);
        double ft=2*(f+df+l)*xt/(a*a);
        tail=up(ct*norm+df*(2*(f+l)+df)/(a*a)+ft+1e-10);
        Z=up(lowZ+tail+noise);
        test(Z<1,"contraction");
        R=up(Y/(1-Z));
        test(R<rad,"inclusion");
    }
};
V seed(){
    V x(num+1);
    if(!second){x[ia]=x[iz]=1;x[num]=fstart;}
    else{
        x[ia]=x[ib]=.896;x[iz]=n==5?.507:n==7?.463:.442;x[num]=n==5?1.176:n==7?1.308:1.384;
        for(int i=0;i<num;i++){
            Mode m=modes[i];
            if(!m.v && m.k==-2)x[i]=.075;
            if(!m.v && m.k==1)x[i]=.058;
            if(m.v && m.k==2)x[i]=.02;
        }
    }
    return x;
}
// Tests at common boundaries and the two exceptional ends.
V eval(const Center& c,double h){
    V y(num+1);
    for(int i=0;i<=num;i++)for(int k=P;k>=0;k--)y[i]=y[i]*h+c[i][k];
    return y;
}
double distance(const V& a,const V& b){
    double s=abs(a[num]-b[num]);
    for(int i=0;i<num;i++)s+=modes[i].w()*abs(a[i]-b[i]);
    return up(s+1e-11);
}
int lookup(Mode m){
    for(int i=0;i<num;i++)if(m.k==modes[i].k && m.v==modes[i].v)return i;
    return -1;
}
void start(const Cert& first){
    V p=seed();p[num]=fstart;
    test(distance(p,eval(first.c,-1))<1e-9,"polygon");
}
void connect(const Cert& primary,const Cert& secondary){
    V y=eval(secondary.c,-1);
    double b=y[iz],freq=y[num];
    test(b>.4 && b<.52,"switch range");
    auto full=modes;
    setup(false);
    V x(num+1);x[num]=freq;
    double v=0;
    for(int i=0;i<num;i++){
        int j=0;Mode m=modes[i];
        while(j<(int)full.size() && (full[j].k!=m.k || full[j].v!=m.v))j++;
        test(j<(int)y.size()-1,"switch index");
        x[i]=m.v?y[j]/b:y[j];
        if(m.v)v+=m.w()*abs(y[j]);
    }
    double t=(sq(b)-primary.q)/primary.h,Lip=0;
    for(int i=0;i<=num;i++)for(int k=1;k<=P;k++)
        Lip+=k*abs(primary.c[i][k])*(i==num?1:modes[i].w())/primary.h;
    double gap=distance(x,eval(primary.c,t));
    test(abs(t)<.98 && Lip<3 && v<.6 && gap<1e-9,"switch match");
    printf("Switch: b1 %.10f, f %.10f, center gap %.3g, primary slope bound %.5g\n",b,freq,gap,Lip);
    setup(true);
}
void endpoint(const Cert& end){
    V x=eval(end.c,1);
    double sym=0,norm=0,X=0,Z=0;
    for(int i=0;i<num;i++){
        Mode m=modes[i];
        norm+=abs(x[i])*m.w();
        if(m.v){Z+=(m.k==1?1:-m.k)*abs(x[i]);continue;}
        int l=-1-m.k;
        int j=lookup({l,false});double v=j<0?0:x[j];
        sym+=m.w()*abs(x[i]-v);
        if(j<0)sym+=(1+sq(l)/4096)*abs(x[i]);
        int h=abs(2*m.k+1);
        X+=h==1?x[i]:(h==3 && x[i]>0?-3:-sq(h))*abs(x[i]);
    }
    test(norm<2 && abs(x[num]-2)<1e-10 && sym<1e-9,"reflection");
    test(x[ia]>.6 && x[iz]>.4 && X>.08 && Z>.30,"geometry");
    printf("Endpoint: reflection defect %.3g, horizontal and vertical margins %.7f %.7f\n",sym,X,Z);
}
// Independent floating-point diagnostic only. Use the original force at
// body zero, with no centered differences, kernel formulas or transforms.
double maxforce=0,maxcom=0,mindist=100;
void direct(const Cert& z,double u){
    V x=eval(z.c,u);
    double pi=acos(-1.),t=sqrt(z.q+z.h*u),f=x[num];
    for(int l=0;l<19;l++){
        double s=2*pi*l/19;
        double p[n][3]={},a[3]={},com[3]={};
        for(int j=0;j<n;j++){
            double angle=2*pi*j/n;
            for(int i=0;i<num;i++){
                Mode m=modes[i];
                double phi=m.k*(s+2*angle)+(m.v?0:angle);
                double amp=x[i]*(m.grade()?t:1.);
                double w[3]={m.v?0:amp*cos(phi),m.v?0:amp*sin(phi),m.v?amp*sin(phi):0};
                for(int d=0;d<3;d++){
                    p[j][d]+=w[d];com[d]+=w[d];
                    if(!j)a[d]-=S*sq(f*m.k+!m.v)*w[d];
                }
            }
            if(j){
                double r=0;for(int d=0;d<3;d++)r+=sq(p[j][d]-p[0][d]);
                mindist=min(mindist,sqrt(r));
                for(int d=0;d<3;d++)a[d]-=(p[j][d]-p[0][d])/(r*sqrt(r));
            }
        }
        for(int d=0;d<3;d++){maxforce=max(maxforce,abs(a[d]));maxcom=max(maxcom,abs(com[d]));}
    }
}
int main(int argc,char** argv){
    test(fegetround()==FE_TONEAREST && numeric_limits<double>::round_style==round_to_nearest,"rounding mode");
    tables();Cert last,firstS;
    int fault=argc>1?atoi(argv[1]):0;
    test(argc==1 || (argc==2 && fault>0 && fault<=3),"usage");
    for(int s=0;s<=1;s++){
        setup(s);V x=seed();
        int count=s?(n==5?64:n==7?128:160):(n==5?17:n==7?14:13);
        Cert prev; double worstY=0,worstZ=0,worstR=0,worstD=0,gap=0;
        for(int i=0;i<count;i++){
            halfwidth=1./128;
            if(s && n!=5)halfwidth=1./256;
            if(s && n==9 && i>=112)halfwidth=i<128?1./512:1./1024;
            mid=(i?prev.q+prev.h:0)+halfwidth;
            Cert z;z.q=mid;z.h=halfwidth;z.c=predict(x);
            if(!s && !i && fault==1)z.c[num+1][0]=0;
            if(!s && !i && fault==2)z.c[ia][0]+=.0001;
            z.verify(s?4e-8:5e-7);
            for(double u:{-1.,0.,1.})direct(z,u);
            if(z.R>=5e-9 || z.Z>=.8)printf("cell %d q %.7f Y %.6g Z %.7g R %.7g\n",i,mid,z.Y,z.Z,z.R);
            test(z.Z<.8 && z.R<5e-9,"uniform bounds");
            worstY=max(worstY,z.Y);worstZ=max(worstZ,z.Z);
            worstR=max(worstR,z.R);worstD=max(worstD,z.def);
            if(i){
                V left=eval(prev.c,1);
                if(!s && i==1 && fault==3)left[ia]+=.001;
                gap=max(gap,distance(left,eval(z.c,-1)));
                test(gap<1e-9,"adjacent centers");
            }else if(!s)start(z);
            else firstS=z;
            prev=z;
        }
        test(prev.q+prev.h==(s?1.:count/64.),"coverage");
        printf("%s: %d closed intervals, max distance defect %.4g, Y %.4g, Z %.5g, R %.5g, gap %.3g\n",
            s?"Secondary":"Primary",count,worstD,worstY,worstZ,worstR,gap);
        if(!s)last=prev;
        else{connect(last,firstS);endpoint(prev);}
    }
    printf("Diagnostic only: sampled max force residual %.4g, max COM sum %.4g, min distance %.6g\n",maxforce,maxcom,mindist);
    test(maxforce<1e-6 && maxcom<1e-8 && mindist>.1,"direct sample");
    printf("PASS PC-91531 n=%d\n",n);
}
