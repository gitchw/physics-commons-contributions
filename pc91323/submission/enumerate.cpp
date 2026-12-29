// Generate the normalized fifth-order response candidates. C++11, single thread.
// stdout: one surviving filter per line. stderr: reproducible stage counts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using U = uint64_t;
using Id = uint32_t;
using Six = array<int,6>;
using Moments = array<int64_t,4>;

struct Choice { U key; Id digits; };
using List = vector<Choice>;
struct Side {
    vector<const List*> lists;
    vector<int> groups;
    U size = 1;
    void add(int g, const List &v) {
        groups.push_back(g);
        lists.push_back(&v);
        size *= v.size();
    }
    // Row number in the Cartesian product, last coordinate varying fastest.
    void decode(U row, string &p) const {
        for (int i = int(groups.size())-1; i >= 0; --i) {
            const List &v = *lists[i];
            Id a = v[row % v.size()].digits;
            row /= v.size();
            for (int j = groups[i]; j < int(p.size()); j += 6, a /= 3)
                p[j] = "-0+"[a % 3];
        }
        if (row) throw logic_error("row overflow");
    }
    template<class Action>
    void visit(size_t pos, U key, const Action &act) const {
        if (pos == lists.size()) { act(key); return; }
        const List &v = *lists[pos];
        if (pos+1 == lists.size()) {
            for (const Choice &x : v) act(key+x.key);
        } else {
            for (const Choice &x : v) visit(pos+1, key+x.key, act);
        }
    }
};

struct Search {
    int n;
    Six width;
    // [residue mod 6][coefficient sum + 11][first local moment mod 3]
    List pool[6][23][3];
    const List *current[6];
    U weights[61];
    U totals=0, jobs=0, raw=0, kept=0, peak=0, visits=0, assignments=0;
    U rejected[62] = {};
    explicit Search(int length) : n(length) {
        const U a[] = {0x243f6a8885a308d3ULL, 0x13198a2e03707344ULL,
                       0xa4093822299f31d0ULL, 0x082efa98ec4e6c89ULL};
        for (int j=0; j<n; ++j) {
            U v=0;
            for (int k=3; k>=0; --k) v=(v+a[k])*j;
            weights[j]=v;
        }
        for (int g=0; g<6; ++g) {
            width[g]=(n+5-g)/6;
            Id limit=1;
            for (int i=0; i<width[g]; ++i) limit*=3;
            for (Id code=0; code<limit; ++code) {
                int s=0, m=0;
                U key=0;
                Id t=code;
                bool ok=true;
                for (int j=g; j<n; j+=6, t/=3) {
                    int c=int(t%3)-1;
                    if (n==61 && (j==0 || j==60) && !c) ok=false;
                    s+=c;
                    m+=(j/6)*c;
                    key+=U(c)*weights[j]; // all key arithmetic modulo 2^64
                }
                if (ok) pool[g][s+11][(m%3+3)%3].push_back({key,code});
            }
        }
    }

    void check(const string &p) {
        int64_t sums[5]={};
        int alt=0;
        for (int j=0; j<n; ++j) {
            if (p[j]=='?') throw logic_error("missing digit");
            int c=(p[j]=='+')-(p[j]=='-');
            alt+=(j%2 ? -c : c);
            int64_t term=c;
            for (auto &s : sums) { s+=term; term*=j; }
        }
        if (alt!=32 || sums[0]) throw logic_error("normalization");
        for (auto s : sums) if (s) return; // exact test, including key collisions
        ++raw;
        for (int p0 : {5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61}) {
            int bins[61]={};
            for (int j=0; j<n; ++j) bins[j%p0]+=(p[j]=='+')-(p[j]=='-');
            if (all_of(bins,bins+p0,[](int x){ return !x; })) {
                ++rejected[p0]; return;
            }
        }
        ++kept;
        cout << p << '\n';
    }

    void join() {
        ++jobs;
        Six order={{0,1,2,3,4,5}};
        sort(order.begin(),order.end(),[&](int i,int j) {
            return current[i]->size()<current[j]->size();
        });
        U count=1;
        // Keep even the sum of all side costs well below the U limit.
        for (auto row:current) {
            if (count > (U(1)<<58)/row->size()) throw logic_error("product");
            count*=row->size();
        }
        if (assignments > (U(1)<<60)-count) throw logic_error("assignment count");
        assignments+=count;
        // Find a balanced partition. A subset and its complement give the same cost.
        U best=count+2;
        int mask=0;
        for (int m=0; m<32; ++m) {
            U x=1;
            for (int g=0; g<5; ++g) if (m>>g&1) x*=current[g]->size();
            U y=count/x;
            if (x+y<best) { best=x+y; mask=(x<=y ? m : 63-m); }
        }
        Side left,right;
        for (int g:order) ((mask>>g&1) ? left : right).add(g,*current[g]);
        if (left.size>8000000 || left.size*right.size!=count)
            throw logic_error("unexpected table size");
        visits+=best;
        peak=max(peak,left.size);
        // Every index (including repeated keys) is inserted into a chain.
        // Use the high bits for addressing, since the low bits are constrained.
        int bits=1;
        while ((U(1)<<bits)<left.size) ++bits;
        vector<Id> head(size_t(1)<<bits,0), prev(left.size);
        vector<U> keys(left.size);
        Id used=0;
        left.visit(0,0,[&](U h) {
            Id &bucket=head[h>>(64-bits)];
            keys[used]=h;
            prev[used]=bucket;
            bucket=++used;
        });
        U row=0;
        right.visit(0,0,[&](U h) {
            U want=U(0)-h;
            for (Id i=head[want>>(64-bits)]; i; i=prev[i-1]) {
                if (keys[i-1]!=want) continue;
                string p(n,'?');
                left.decode(i-1,p);
                right.decode(row,p);
                check(p);
            }
            ++row;
        });
        if (used!=left.size || row!=right.size) throw logic_error("visit count");
    }

    void split(const Six &s, int g, Moments rem) {
        if (g==6) {
            if (!(rem[0]%18 || rem[1]%36 || rem[2]%54 || rem[3]%72)) join();
            return;
        }
        for (int h=0; h<3; ++h) {
            current[g]=&pool[g][s[g]+11][h];
            if (current[g]->empty()) continue;
            // (g+6i)^k = g^k + 6k g^(k-1) i (mod 18k), 1<=k<=4.
            Moments next=rem;
            int power=1;
            for (int k=1; k<=4; ++k, power*=g)
                next[k-1]+=power*(g*s[g]+6*k*h);
            split(s,g+1,next);
        }
    }

    void run() {
        array<int,3> t={{-9,0,9}};
        do {
            Six s;
            for (s[0]=-width[0]; s[0]<=width[0]; ++s[0])
            for (s[2]=-width[2]; s[2]<=width[2]; ++s[2]) {
                s[4]=16-s[0]-s[2];
                for (int g:{0,2,4}) s[(g+3)%6]=t[g%3]-s[g];
                bool ok=true;
                for (int g=0; g<6; ++g)
                    if (s[g]<-width[g] || s[g]>width[g]) ok=false;
                if (ok) { ++totals; split(s,0,{{0,0,0,0}}); }
            }
        } while (next_permutation(t.begin(),t.end()));
        if ((n==60 && (totals!=126 || jobs!=1548 || raw!=235499 || kept!=9818)) ||
            (n==61 && (totals!=140 || jobs!=1860 || raw!=435070 || kept!=44626)))
            throw logic_error("unexpected stage counts");
        cerr << n << " totals=" << totals << " jobs=" << jobs
             << " assignments=" << assignments << " visits=" << visits
             << " peak=" << peak << " moments=" << raw << " kept=" << kept << '\n';
        for (int i=0; i<=61; ++i)
            if (rejected[i]) cerr << "  order " << i << " rejected=" << rejected[i] << '\n';
    }
};

int main() {
    ios::sync_with_stdio(false);
    cout.exceptions(ios::failbit | ios::badbit);
    for (int n:{60,61}) Search(n).run();
    cout.flush();
}
