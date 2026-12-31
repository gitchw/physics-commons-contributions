// PC-91577. Deterministic enclosure checks, C++11. See proof.md.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>
#include "poly.h"
using namespace std;
using I = long long;
using R = long double;
constexpr int N=128, Q=1000000;
constexpr I T=661524271347543316LL;
void require(bool ok,const char *s) {
    if(!ok) { printf("FAIL %s\n",s); exit(1); }
}
I square(I x) { return x*x; }

// Inputs to point constructors are exact integers or binary fractions.
// Widen every arithmetic endpoint by more than one rounding error.
R pad(R x) { return (fabs(x)+1.e-20L)*1.e-18L; }
R down(R x) { return x-pad(x); }
R up(R x) { return x+pad(x); }
struct B {
    R l,h;
    B(R x=0):l(x),h(x) {}
    B(R a,R b):l(a),h(b) {}
};
B operator+(B a,B b) { return {down(a.l+b.l),up(a.h+b.h)}; }
B operator-(B a,B b) { return {down(a.l-b.h),up(a.h-b.l)}; }
B operator*(B a,B b) {
    R x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
    return {down(min(min(x,y),min(z,w))),up(max(max(x,y),max(z,w)))};
}
B operator/(B a,B b) {
    require(b.l>0,"divisor");
    return a*B(down(1/b.h),up(1/b.l));
}
B cube(B a) { return a*a*a; }
const B pi(3.14159265358979323L,3.14159265358979325L);
const B mass=B(T)/B(3000000000000000000LL);
const B lo=B(15454)/100000, hi=B(15462)/100000;

// Exact test for the first quadrant. Return Q times the height,
// rounded down in integer coordinates.
int roof(int x) {
    if(x==Q) return 0;
    int i=int(upper_bound(X,X+N+1,x)-X)-1;
    I d=X[i+1]-X[i];
    return int((I(Y[i])*(X[i+1]-x)+I(Y[i+1])*(x-X[i]))/d);
}
void polygon() {
    require(sizeof(X)/sizeof(int)==N+1 && sizeof(Y)/sizeof(int)==N+1,"length");
    require(X[0]==0 && Y[N]==0 && X[N]==Q && Y[0]<600000,"axes");
    I t=0;
    for(int i=0;i<N;i++) {
        I a=Y[i],b=Y[i+1],d=X[i+1]-X[i];
        require(a>b && d>0,"monotonicity");
        if(i) require((a-b)*(X[i]-X[i-1])>d*(Y[i-1]-a),"concavity");
        t+=d*(a*a+a*b+b*b);
    }
    require(t==T && roof(730000)>330000,"polygon");
    printf("PASS polygon  3*10^18*M = %lld\n",t);
}

// Boundary check. All series use interval arithmetic including tails.
constexpr int J=512;
constexpr I G=I(Q)*J;
struct Pt { I x,y; };
I dot(Pt u,Pt v) { return u.x*v.x+u.y*v.y; }
Pt sub(Pt u,Pt v) { return {u.x-v.x,u.y-v.y}; }
I cross(Pt u,Pt v) { return u.x*v.y-u.y*v.x; }
B inv[50];
const B tail(-1.e-16L,1.e-16L);
const B ln2(.69314718055994530L,.69314718055994532L);
B series(B t,int last,bool alternating) {
    require(t.l>=-1.e-16L && t.h<.501L,"reduced argument");
    B z=t*t,h=inv[last];
    for(int j=last-2;j>=1;j-=2)
        h=alternating ? inv[j]-z*h : inv[j]+z*h;
    return t*h+tail;
}
B logR(I r2) {
    if(!r2) return 0; // its multiplier vanishes
    int k;
    R x=frexp(R(r2),&k);
    B t=(1-B(x))/(1+B(x));
    require(t.h<.334L,"log reduction");
    return (k*.5L)*ln2-series(t,39,false);
}
B angle(I c,I d) {
    if(c==0) return 0; // its multiplier vanishes
    I a=min(abs(d),abs(c)),b=max(abs(d),abs(c));
    B v=(2*a<=b) ? series(B(a)/b,49,true)
                 : pi/4-series(B(b-a)/(b+a),49,true);
    if(abs(c)>abs(d)) v=pi/2-v;
    return d<0 ? pi-v : v;
}
Pt vertex(int i) { return {(i<0?-J:J)*I(X[abs(i)]),J*I(Y[abs(i)])}; }
B line(Pt p) {
    Pt u=sub(vertex(-N),p);
    B L=logR(dot(u,u)),s;
    for(int i=1-N;i<=N+1;i++) {
        Pt v=sub(vertex(i>N?-N:i),p),e=sub(v,u);
        I c=cross(u,v);
        B H=logR(dot(v,v));
        B sum=(dot(e,v)*H-dot(e,u)*L+abs(c)*angle(c,dot(u,v)))/dot(e,e);
        s=s+(p.y==0?e.x:c)*sum;
        u=v; L=H;
    }
    return s;
}
B U(I x,I y) {
    if(!y) return line({x,0})/(pi*G);
    return (line({x,y})-line({x,-y}))/(4*pi*G*y);
}
int boxes=0;
void boundary(int i,int j,int l) {
    Pt m=vertex(i),e=sub(vertex(i+1),m);
    Pt p={m.x+j*(e.x/J),m.y+j*(e.y/J)};
    Pt q={m.x+l*(e.x/J),m.y+l*(e.y/J)};
    B a=U(q.x,p.y),b=U(p.x,q.y);
    if(a.l>lo.h+1.e-6L && b.h<hi.l-1.e-6L) {
        boxes++;
        return;
    }
    require(l-j>=2,"boundary");
    boundary(i,j,(j+l)/2);
    boundary(i,(j+l)/2,l);
}
void checkP() {
    for(int i=0;i<N;i++)
        for(int j=0;j<J;j+=16) boundary(i,j,j+16);
    printf("PASS boundary  %d boxes in (0.15454, 0.15462)\n",boxes);
}

// Cone weights contain both reflected horizontal halves.
B cone(int i) {
    I d=I(X[i+1])*Y[i]-I(X[i])*Y[i+1];
    require(d>0,"cone orientation");
    return B(d*(Y[i]+Y[i+1]))/B(3000000000000000000LL);
}
void capcheck() {
    constexpr int n=512;
    for(int j=0;j<n;j++) {
        I mx=0;
        B sum;
        for(int i=0;i<=N;i++)
            mx=max(mx,I(j+1)*X[i]+I(n-j)*Y[i]);
        for(int i=0;i<N;i++) {
            I d=I(j)*X[i]+I(n-j-1)*Y[i+1];
            if(4*d>3*mx) sum=sum+cone(i)*(1-cube(B(3*mx)/(4*d)));
        }
        require(sum.l>(mass*B(58)/1000).h,"cap");
    }
    puts("PASS support caps  512 normal intervals, loss > 0.058 M");
}

// The radial slab is [a/den,b/den].
// All coordinate differences inside the squared distances are integers.
B slab(I a,I b,I den) {
    B sum;
    for(int i=0;i<N;i++) {
        I x=a*X[i],u=b*X[i+1],v=b*Y[i];
        R m=100;
        for(int j=0;j<N;j++) {
            I d=square(den*Y[j])+square(v);
            I d1=d+max(square(den*X[j]-u),square(den*X[j+1]-x));
            I d2=d+square(den*X[j+1]+u);
            B k=B(square(den*Q))*(B(1)/d1+B(1)/d2)/2;
            m=min(m,k.l);
        }
        sum=sum+cone(i)*m;
    }
    return sum/pi;
}
void shells() {
    B sum;
    for(int i=255;i>=192;i--) {
        B a=B(i)/256,b=B(i+1)/256;
        sum=sum+(cube(b)-cube(a))*slab(i,i+1,256);
        require(sum.l>((1-a)*B(16)/100).h,"radial comparison");
    }
    B close=3*cube(B(98)/100)*B(96*96)/10000*slab(94,100,100);
    require(close.l>(B(16)/100).h,"pair comparison");
    puts("PASS shells  64 radial bands and pair bound, both > 0.160");
}

// Deletion certificate. Uniform 1/n cells, cost units 1/(bins*pi).
constexpr int n=400, step=Q/n, bins=10000, cap=20*bins;
constexpr I volume=I(n)*n*n;
struct Block { int count; I cost; };
B term(I d,I h) {
    B t=B(h)/d;
    t=t*t;
    B s=0;
    for(int k=13;k>=1;k-=2) s=B(1)/k+t*s;
    return B(square(Q))*s/d;
}
int cell(I a,I A,I b,I Btop,I x,I y) {
    I d=square(Btop)+square(y+step),h=2*b*y;
    I d1=d+max(square(a-x-step),square(A-x));
    I d2=d+square(A+x+step);
    B k=(term(d1,h)+term(d2,h))*bins/2;
    require(k.l>0,"cell cost");
    return int(min(R(cap),k.l));
}
void addRows(int a,int A,vector<I>& hist) {
    int b=roof(A),Btop=roof(a)+1;
    Block st[n];
    for(int j=0;j<240;j++) {
        int r=0;
        for(int i=0;i<n;i++) {
            int x=i*step,y=j*step;
            if(roof(x)<y) break;
            int q=cell(a,A,b,Btop,x,y);
            if(roof(x+step)<y+step) {
                hist[q]+=2*j+1; // relax the partial cell independently
                continue;
            }
            st[r++]={1,q};
            // Replace adjacent rising means by the pooled mean.
            while(r>1 && st[r-2].cost*st[r-1].count<st[r-1].cost*st[r-2].count) {
                st[r-2].cost+=st[r-1].cost;
                st[r-2].count+=st[r-1].count;
                r--;
            }
        }
        for(int i=0;i<r;i++)
            hist[st[i].cost/st[i].count]+=I(2*j+1)*st[i].count;
    }
}
B clamp(B x,B l,B h) {
    return {max(l.l,min(x.l,h.l)),max(l.h,min(x.h,h.h))};
}
void removal(int a,int A) {
    vector<I> hist(cap+1);
    addRows(a,A,hist);
    B low=B(55)/1000,high=B(988)/1000;
    B scale=mass*volume;
    I w=0,c=0;
    for(int q=0;q<=cap;q++) if(hist[q]) {
        B left=B(w)/scale,right=B(w+hist[q])/scale;
        if(right.h>=low.l && left.l<=high.h) {
            for(B D:{clamp(left,low,high),clamp(right,low,high)}) {
                B loss=(c+q*(D*scale-w))/(pi*bins*volume);
                B gap=cube(lo)*(1-D)-cube(hi-loss);
                require(gap.l>1.e-9L,"removal");
            }
        }
        w+=hist[q]; c+=hist[q]*q;
    }
    require(w>=scale.h,"covered volume");
}
void losses() {
    for(int a=0;a<850000;a+=50000) removal(a,a+50000);
    for(int a=850000;a<Q;a+=10000) removal(a,a+10000);
    puts("PASS deletion  32 contact bands, 0.055 <= D <= 0.988");
}

int main(int argc,char** argv) {
    require(numeric_limits<R>::radix==2 && numeric_limits<R>::digits>=64 &&
        numeric_limits<R>::max_exponent>=1024 && fegetround()==FE_TONEAREST,"arithmetic");
    require(argc==1 || (argc==2 && !strcmp(argv[1],"--negative")),"arguments");
    for(int j=1;j<50;j+=2) inv[j]=B(1)/j;
    polygon();
    if(argc==2) {
        // A deliberately false barrier at an actual boundary point.
        require(U(0,I(Y[0])*J).h<.15L,"false upper barrier 0.15");
        return 0;
    }
    capcheck();
    shells();
    losses();
    checkP();
    puts("PASS PC-91577 finite inequalities");
}
