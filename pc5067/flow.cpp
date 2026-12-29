// Certified Cartesian Newton flow on three cyclic differences.
// Ordinary (not factorial-weighted derivative) polynomial coefficients.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <stdexcept>
#include <vector>
#include <utility>
#include <ctime>
#ifdef _WIN64
#include "wheel_abi.h"
#else
#include <flint/arb.h>
#endif

using namespace std;
static slong P;
static void require(bool ok,const char* why){ if(!ok) throw runtime_error(why); }
struct R {
    arb_struct a;
    R(int n=0){arb_init(&a); arb_set_si(&a,n);}
    R(const R& x){arb_init(&a); arb_set(&a,&x.a);}
    R& operator=(const R& x){arb_set(&a,&x.a); return *this;}
    ~R(){arb_clear(&a);}
    static R read(){
        string s; getline(cin,s);
        R x;
        require(!s.empty() && !arb_set_str(&x.a,s.c_str(),P) && arb_is_finite(&x.a),"bad input");
        return x;
    }
    string str(int d=18)const {
        require(arb_is_finite(&a),"not finite");
        char* c=arb_get_str(&a,d,0); string s(c); flint_free(c);return s;
    }
    double approx()const {return arf_get_d(&a.mid,ARF_RND_DOWN);}
};
#define BIN(f,g) static R f(const R& x,const R& y){R z; g(&z.a,&x.a,&y.a,P);return z;}
BIN(operator+,arb_add)
BIN(operator-,arb_sub)
BIN(operator*,arb_mul)
BIN(operator/,arb_div)
BIN(rmin,arb_min)
BIN(rmax,arb_max)
static bool operator<(const R& x,const R& y){return arb_lt(&x.a,&y.a);}
static R root(const R& x){R y;arb_sqrt(&y.a,&x.a,P);return y;}
static R sq(const R& x){return x*x;}
static R rad(const R& x){R y;arb_get_rad_arb(&y.a,&x.a);return y;}
static R ab(arb_srcptr x){R y;arb_abs(&y.a,x);return y;}
static R get(arb_srcptr x){R y;arb_set(&y.a,x);return y;}

using Index=array<int,4>;
struct Basis {
    int m;
    vector<int> degree;
    vector<vector<pair<int,int>>> split;
    Basis(int variables,int order){
        vector<Index> ex;
        for(int n=0;n<=order;++n)
          for(int i=0;i<=n;++i)for(int j=0;j<=n-i;++j)for(int k=0;k<=n-i-j;++k){
              Index a={{i,j,k,n-i-j-k}};
              int l=0;for(int b=variables;b<4;++b)l+=a[b];
              if(!l){ex.push_back(a);degree.push_back(n);}
          }
        m=(int)ex.size(); split.resize(m);
        for(int l=0;l<m;++l)for(int j=0;j<m;++j)for(int k=0;k<m;++k){
            bool ok=true;
            for(int p=0;p<4;++p)if(ex[l][p]!=ex[j][p]+ex[k][p])ok=false;
            if(ok)split[l].emplace_back(j,k);
        }
    }
};
struct Table {
    int n,m;
    arb_ptr data;
    Table(int a,int b):n(a),m(b),data(_arb_vec_init(n*m)){}
    Table(const Table&)=delete;
    ~Table(){_arb_vec_clear(data,n*m);}
    arb_ptr operator[](int j){return data+j*n;}
};
using Vec=vector<R>;
// Sum of weighted coefficient norms at each time degree. Truncated jet
// multiplication is submultiplicative for this norm.
static Vec weights(Table& x,const Vec& w){
    Vec a(x.n);
    for(int j=0;j<x.m;++j)for(int k=0;k<x.n;++k)
        a[k]=a[k]+ab(x[j]+k)*w[j];
    return a;
}
static Vec tail(const Vec& x){
    Vec y(x.size()+1);
    for(int k=(int)x.size()-1;k>=0;--k)y[k]=x[k]+y[k+1];
    return y;
}
static R omitted(const Vec& x,const Vec& sy,int n){
    R b;
    for(int j=0;j<(int)x.size();++j)b=b+x[j]*sy[max(0,n-j)];
    return b;
}
struct PairFlow {
    int N;
    const Basis& basis;
    Table x,y,d,wd,f,gx,gy;
    PairFlow(int n,const Basis& b):N(n),basis(b),x(n+2,b.m),y(n+2,b.m),
      d(n,b.m),wd(n,b.m),f(n,b.m),gx(n,b.m),gy(n,b.m){}
    // Compute g = X D^(-3/2), D = X.X, coefficient n in scaled time.
    void force(int n){
        for(int i=0;i<basis.m;++i){
            auto a=d[i]+n;
            arb_zero(a);
            for(auto jk:basis.split[i]){
                int j=jk.first,k=jk.second;
                if(j>k)continue;
                R t;
                arb_dot(&t.a,nullptr,0,x[j],1,x[k]+n,-1,n+1,P);
                arb_dot(&t.a,&t.a,0,y[j],1,y[k]+n,-1,n+1,P);
                arb_add(a,a,&t.a,P);
                if(j!=k)arb_add(a,a,&t.a,P);
            }
            int W=n+basis.degree[i];
            arb_mul_si(wd[i]+n,a,W,P);
            auto u=f[i]+n;
            if(!W){
                R b=get(a);R inv=1/(b*root(b));arb_set(u,&inv.a);
            }else{
                R t,r;
                for(auto jk:basis.split[i]){
                    int j=jk.first,k=jk.second;
                    int skip=(j==0);
                    if(n+1==skip)continue;
                    arb_dot(&t.a,&t.a,0,d[j]+skip,1,f[k]+n-skip,-1,n+1-skip,P);
                    arb_dot(&r.a,&r.a,0,wd[j]+skip,1,f[k]+n-skip,-1,n+1-skip,P);
                }
                // 2 D E f + 3 f E D = 0 for the total Euler operator E.
                arb_div_si(&r.a,&r.a,-2*W,P);
                arb_sub(u,&r.a,&t.a,P);
                arb_div(u,u,d[0],P);
            }
            auto ax=gx[i]+n,ay=gy[i]+n;
            arb_zero(ax);arb_zero(ay);
            for(auto jk:basis.split[i]){
                int j=jk.first,k=jk.second;
                arb_dot(ax,ax,0,x[j],1,f[k]+n,-1,n+1,P);
                arb_dot(ay,ay,0,y[j],1,f[k]+n,-1,n+1,P);
            }
        }
    }
    R distance(){return root(sq(get(x[0]))+sq(get(y[0])));}
    // Bound the discrepancy of the computed force polynomial from the
    // Newton force of the position polynomial on the entire unit step.
    R defect(const Vec& w,const R& r,R& movement){
        Vec X=weights(x,w),Y=weights(y,w),D=weights(d,w),F=weights(f,w);
        Vec sx=tail(X),sy=tail(Y),sf=tail(F);
        R dx=sx[1],dy=sy[1];
        for(int i=1;i<basis.m;++i){
            dx=dx+ab(x[i])*w[i];dy=dy+ab(y[i])*w[i];
        }
        movement=root(sq(dx)+sq(dy));
        R DT=omitted(X,sx,N)+omitted(Y,sy,N);
        R rem=omitted(D,sf,N)+DT*sf[0];
        // 2k+3j <= 8N+4 for j<=2N+2 and k<=N-1.
        R ef=2*(8*N+4)*rem/(N*sq(r));
        R ex=omitted(X,sf,N),ey=omitted(Y,sf,N);
        return root(sq(ex)+sq(ey))+2*r*ef;
    }
};
static void advance(arb_ptr out,arb_srcptr a,arb_srcptr b,arb_srcptr c,const R& fac){
    R t;arb_add(&t.a,b,c,P);arb_sub(&t.a,&t.a,a,P);
    arb_sub(&t.a,&t.a,a,P);arb_mul(out,&t.a,&fac.a,P);
}

static int sign(const R& a){return 0<a ? 1 : (a<0 ? -1 : 0);}
struct State {
    R q[6],v[6];
    R area()const{return q[0]*q[3]-q[1]*q[2];}
    R change()const{return v[0]*q[3]+q[0]*v[3]-v[1]*q[2]-q[1]*v[2];}
    R dot(int i,int j)const{return q[i]*q[j]+q[i+1]*q[j+1];}
};
static State enclosure(PairFlow** Q,const R& t,const R& h,const R& pos,const R& vel){
    State s;
    for(int i=0;i<6;++i){
        arb_srcptr a=i%2?Q[i/2]->y[0]:Q[i/2]->x[0];
        for(int k=Q[0]->N+1;k>=0;--k){
            s.q[i]=s.q[i]*t+get(a+k);
            if(k>0)s.v[i]=s.v[i]*t+k*get(a+k);
        }
        s.v[i]=s.v[i]/h;
        arb_add_error(&s.q[i].a,&pos.a);
        arb_add_error(&s.v[i].a,&vel.a);
    }
    return s;
}
static void track(PairFlow** Q,const R& h,const R& pos,const R& vel,
                  int& prev,string& word,int j=0,int den=1){
    R t=R(2*j+1)/(2*den),radius=R(1)/(2*den);
    arb_add_error(&t.a,&radius.a);
    State b=enclosure(Q,t,h,pos,vel);
    int side=sign(b.area());
    if(side){require(side==prev,"unexpected area sign");return;}
    int deriv=sign(b.change());
    if(!deriv){
        require(den<64,"unresolved area derivative");
        track(Q,h,pos,vel,prev,word,2*j,2*den);
        track(Q,h,pos,vel,prev,word,2*j+1,2*den);
        return;
    }
    // prev=0 only at the exact initial collinearity. Every other
    // partition point has a strict sign carried from the preceding cell.
    int next=sign(enclosure(Q,R(j+1)/den,h,pos,vel).area());
    require(next!=0,"unresolved right endpoint");
    if(next!=prev){
        require(next==deriv,"crossing orientation");
        if(prev){
            char c=0;
            if(0<b.dot(0,4))c='1';
            if(0<b.dot(0,2)){require(!c,"ambiguous");c='2';}
            if(0<b.dot(2,4)){require(!c,"ambiguous");c='3';}
            require(c!=0,"unresolved middle body");
            word+=c;
        }
    }
    prev=next;
}

static void run(){
    int variables,order,N,scale,step;
    require(bool(cin>>variables>>order>>N>>P>>scale>>step),"header");
    require((variables==0||variables==2||variables==4) && order>=0 && order<=3
        && N>=8 && N<=300 && P>=128 && P<=1024 && scale>=0 && scale<=16
        && step>0 && step<=1000,"range");
    string unused;getline(cin,unused);
    R finish=R::read();Basis b(variables,order);
    int m=b.m; Vec z(12*m),w(m);
    for(auto& a:z)a=R::read();
    R rho=1;
    for(int i=0;i<scale;++i)rho=rho/10;
    for(int j=0;j<m;++j){
        w[j]=1;for(int k=0;k<b.degree[j];++k)w[j]=w[j]*rho;
    }
    PairFlow A(N,b),B(N,b),C(N,b);
    PairFlow* Q[]={&A,&B,&C};
    R now,clearance=100,maxErr;
    int count=0,prev=0;
    string word;
    for(;;){
        require(++count<=5000,"step limit");
        R dist[3];
        for(int i=0;i<3;++i){
            for(int j=0;j<m;++j){
                arb_set(Q[i]->x[j],&z[(2*i)*m+j].a);
                arb_set(Q[i]->y[j],&z[(2*i+1)*m+j].a);
            }
            dist[i]=Q[i]->distance();
        }
        R r=rmin(dist[0],rmin(dist[1],dist[2]));
        require(0<r,"distance");
        // Floating point only proposes the mesh. Checks below use balls.
        R h;arb_set_d(&h.a,step*0.001*pow(r.approx(),1.5));
        bool last=!(now+h<finish);
        if(last)h=finish-now;
        require(0<h && 88*sq(h)<r*sq(r),"step too long");
        for(int i=0;i<3;++i)for(int j=0;j<m;++j){
            arb_mul(Q[i]->x[j]+1,&h.a,&z[(6+2*i)*m+j].a,P);
            arb_mul(Q[i]->y[j]+1,&h.a,&z[(7+2*i)*m+j].a,P);
        }
        for(int n=0;n<N;++n){
            for(auto q:Q)q->force(n);
            R fac=sq(h)/((n+1)*(n+2));
            for(int i=0;i<3;++i){
                PairFlow &u=*Q[i],&v=*Q[(i+1)%3],&t=*Q[(i+2)%3];
                for(int j=0;j<m;++j){
                    advance(u.x[j]+n+2,u.gx[j]+n,v.gx[j]+n,t.gx[j]+n,fac);
                    advance(u.y[j]+n+2,u.gy[j]+n,v.gy[j]+n,t.gy[j]+n,fac);
                }
            }
        }
        R e,move[3];
        for(int i=0;i<3;++i)e=rmax(e,Q[i]->defect(w,dist[i],move[i]));
        R pos=4*sq(h)*e,vel=8*h*e;
        for(int i=0;i<3;++i){
            require(5*(move[i]+pos)<dist[i],"tube failure");
            clearance=rmin(clearance,dist[i]-move[i]-pos);
        }
        if(order==1)track(Q,h,pos,vel,prev,word);
        maxErr=rmax(maxErr,vel);
        for(int i=0;i<6;++i)for(int j=0;j<m;++j){
            arb_srcptr a=i%2?Q[i/2]->y[j]:Q[i/2]->x[j];
            R u,v,t;
            for(int k=N+1;k>=0;--k){
                arb_add(&u.a,&u.a,a+k,P);
                arb_mul_si(&t.a,a+k,k,P);arb_add(&v.a,&v.a,&t.a,P);
            }
            v=v/h;
            arb_add_error(&u.a,&(t=pos/w[j]).a);
            arb_add_error(&v.a,&(t=vel/w[j]).a);
            z[i*m+j]=u;z[(6+i)*m+j]=v;
        }
        if(count%50==0 || last)
           cerr<<count<<" time "<<now.str(7)<<" maxVelDef "<<maxErr.str(3)
               <<" rad "<<rad(z[0]).str(4)<<" / "<<rad(z[m-1]).str(4)
               <<" seconds "<<double(clock())/CLOCKS_PER_SEC<<endl;
        if(last)break;
        now=now+h;
    }
    if(order==1)cout<<word<<"\n";
    cout<<count<<"\n"<<clearance.str(24)<<"\n"<<maxErr.str(16)<<"\n";
    for(const R& a:z)cout<<a.str(int(P*0.31)+10)<<"\n";
}
int main(){
    try{run();return 0;}
    catch(const exception& e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
