// PC-91600. C++11. No inputs, floating point, random numbers or external libraries.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using I = int64_t;
using Shape = string;  // bytes 1,...,10 are occupied, 0 means absent
constexpr int top = 10;
constexpr I scale = 10000000;

void require(bool ok) {
    if (!ok) throw runtime_error("certificate or range check failed");
}

Shape mirror(const Shape& s) { return Shape(s.rbegin(), s.rend()); }
int peak(const Shape& s) {
    require(!s.empty());
    return *max_element(s.begin(), s.end());
}
int complexity(const Shape& s) {
    int v = int(s.size());
    for (int j = 1; j < int(s.size()); ++j)
        v += abs(int(s[j])-int(s[j-1]));
    return v;
}
void trim(Shape& s) {
    while (!s.empty() && !s.back()) s.pop_back();
    while (!s.empty() && !s.front()) s.erase(0,1);
    require(!s.empty());
}

// Each edge represents one output piece of one marked-site update.
// For a fixed source, the generator uses their sum over all marks.
struct Edge { int child, shift; };
struct Row { int begin, end, rate; };
struct Graph {
    bool upper;
    int width;
    vector<Shape> states;
    unordered_map<Shape,int> index;
    vector<Row> rows;
    vector<Edge> edges;

    explicit Graph(bool up) : upper(up), width(up ? 14 : 12) {}

    int intern(Shape s) {
        require(peak(s)==top && s.front() && s.back() && int(s.size())<=width);
        for (int x : s) require(upper ? x>=2 : (!x || x>=5));
        if (upper) require(complexity(s)<=21);
        s = min(s,mirror(s));
        auto entry = index.emplace(s,int(states.size()));
        if (entry.second) states.push_back(s);
        require(states.size()<=1000000);
        return entry.first->second;
    }
    void output(Shape s) {
        int a = peak(s)-top;
        require(a<=1 && a>=(upper ? -8 : 0));
        for (char& x : s) if (x) x = char(x-a);
        edges.push_back({intern(s),a});
    }

    // Raw profile after a mark, padded by one absent site on either side.
    void step(const Shape& s, int j) {
        Shape t = Shape(1,0)+s+Shape(1,0);
        for (int i=j; i<=j+2; ++i) t[i]=max(t[i],char(s[j]+1));
        trim(t);
        const int p=peak(t);
        if (!upper) {
            for (char& x : t) if (x<p-5) x=0;
            trim(t);
            if (int(t.size())>width) {
                t=min(t,mirror(t));
                t.erase(0,1);
                trim(t);
            }
            require(peak(t)==p);
            output(t);
            return;
        }
        // Pieces have consecutive disjoint intervals on the original line.
        // Reversing the remaining interval only changes its local coordinates.
        const int original_length=int(t.size());
        int sent=0;
        auto peel = [&]() {
            int n=1;
            while (n<int(t.size()) && t[n]==t[0]) ++n;
            if (n==int(t.size())) n=1;
            output(t.substr(0,n));
            t.erase(0,n);
            sent+=n;
            require(!t.empty());
        };
        for (int side=0; side<2; ++side) {
            if (t.front()<p-8) peel();
            reverse(t.begin(),t.end());
        }
        for (char& x : t) x=max(x,char(p-8));
        while (int(t.size())>width || complexity(t)>21) {
            if (t.front()>t.back()) reverse(t.begin(),t.end());
            peel();
        }
        require(int(t.size())+sent==original_length);
        output(t);
    }
    void build() {
        require(intern(Shape(1,top))==0);
        for (int i=0; i<int(states.size()); ++i) {
            const Shape s=states[i];  // the state vector may grow during step()
            int first=int(edges.size()), d=0;
            for (int j=0; j<int(s.size()); ++j) if (s[j]) {
                ++d;
                int before=int(edges.size());
                step(s,j);
                int count=int(edges.size())-before;
                require(count>=1 && count<=(upper ? 15 : 1));
            }
            require(1<=d && d<=width);
            rows.push_back({first,int(edges.size()),d});
        }
        cout<<(upper ? "Upper" : "Lower")<<" states "<<rows.size()
            <<", child terms "<<edges.size()<<endl;
        index.clear();
        states.clear();
    }
};

// q = 29/20. Factors are rounded UP in units of 1/scale.
struct Factors {
    I value[10]; // index a+8 represents q^a
    Factors() {
        value[9]=29*scale/20;
        value[8]=scale;
        for (int k=7; k>=0; --k) value[k]=(20*value[k+1]+28)/29;
        for (I x : value) require(0<x && x<=14500000);
    }
};

// The search is dispensable. The checks after it use just the final vector.
vector<I> propose(const Graph& g, const Factors& q, int steps) {
    int n=int(g.rows.size());
    vector<I> f(n,g.upper ? scale : 0), next(n);
    for (int it=0; it<steps; ++it) {
        for (int i=0; i<n; ++i) {
            Row r=g.rows[i];
            I x=(g.width-r.rate)*f[i];
            if (g.upper) {
                x*=scale;
                for (int k=r.begin; k<r.end; ++k) {
                    Edge e=g.edges[k];
                    x+=q.value[e.shift+8]*f[e.child];
                }
                next[i]=x/scale;
            } else {
                for (int k=r.begin; k<r.end; ++k) {
                    Edge e=g.edges[k];
                    x+=scale*e.shift+f[e.child];
                }
                next[i]=x/g.width;
            }
        }
        for (int i=0; i<n; ++i) {
            if (g.upper) {
                require(next[0]>0);
                f[i]=next[i]*scale/next[0];
                require(f[i]>0 && f[i]<=10*scale);
            } else {
                f[i]=next[i]-next[0];
                require(-100*scale<=f[i] && f[i]<=100*scale);
            }
        }
    }
    return f;
}

bool certify(const Graph& g, const Factors& q, const vector<I>& f) {
    require(f.size()==g.rows.size());
    for (I x : f) {
        if (g.upper) require(0<x && x<=10*scale);
        else require(-100*scale<=x && x<=100*scale);
    }
    for (int i=0; i<int(f.size()); ++i) {
        Row r=g.rows[i];
        I sum=0;
        for (int k=r.begin; k<r.end; ++k) {
            Edge e=g.edges[k];
            if (g.upper) sum+=f[e.child]*q.value[e.shift+8];
            else sum+=scale*e.shift+f[e.child]-f[i];
        }
        if (g.upper) {
            if (sum>=(r.rate*scale+16515000)*f[i]) return false;
        } else if (sum<=37448000) return false;
    }
    return true;
}

int main() {
    try {
        Factors q;
        for (bool up : {false,true}) {
            Graph g(up);
            g.build();
            vector<I> flat(g.rows.size(),up ? scale : 0);
            require(!certify(g,q,flat));
            cout<<"Negative test, constant potential rejected"<<endl;
            const int steps=up ? 170 : 200;
            auto f=propose(g,q,steps);
            require(certify(g,q,f));
            cout<<steps<<" iterations, all rows passed, "
                <<(up ? "relative drift < 1.6515" : "additive drift > 3.7448")<<endl;
        }
        // log(29/20) = 2 atanh(9/49) > 2(z+z^3/3+z^5/5+z^7/7).
        // It suffices to check the four terms after rounding each down.
        I a=9, b=49, lower=0;
        for (int k=1; k<=7; k+=2) {
            lower+=(2*scale*a)/(b*k);
            a*=81;
            b*=2401;
        }
        require(lower>3715600 && 16515000LL*1000<4445LL*3715600);
        cout<<"Log comparison passed, speed upper bound 4.445"<<endl;
        cout<<"PASS"<<endl;
    } catch (const exception& e) {
        cerr<<e.what()<<endl;
        return 1;
    }
}
