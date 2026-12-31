// Finite enumeration for the record-time certificate. C++14.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using U = uint64_t;
struct Entry { uint32_t x; uint8_t n,z; };
constexpr int N=29;
// side 0 gives R records (left child), side 1 gives L (right child).
// Only a possible child of another short tree needs its initial mask stored.
static vector<Entry> tab[2][N+1][N+1][N+1];
// Late ordinal counts and absolute record heights, reset after each width.
static U late[2][2*N+1][N+1][N+4];
constexpr int H=10;
static U cnt[2][2*N+1][2*N+1][N+1][N+4];
int W;
U total;
void add(U x,int w,int n,int z,int birth) {
    ++total;
    __uint128_t y=x;
    assert(n<=w && z<=w+3-n);
    int L=0,R=0,A=0,B=0;
    for(int t=1;;++t) {
        y=(y&((y>>1)|(y>>3)))|(~y&(y<<1)&(y<<3));
        if(!y)break;
        assert(t<2*w);
        int r=(y>>64?128-__builtin_clzll(U(y>>64)):64-__builtin_clzll(U(y)))-w;
        int l=t-(U(y)?__builtin_ctzll(U(y)):64+__builtin_ctzll(U(y>>64)));
        if(r>R){
            ++R;
            if(t>=birth) {
                if(t>=H)++late[0][++A][n][z];
                ++cnt[0][t][R][n][z];
                if(w<=W-5 && t<=W-w-3)tab[0][w][t][R].push_back({(uint32_t)x,(uint8_t)n,(uint8_t)z});
            }
        }
        if(l>L){
            ++L;
            assert(t<=w);
            if(t>birth){
                if(t>=H)++late[1][++B][n][z];
                ++cnt[1][t][L][n][z];
                if(w<=W-5)tab[1][w][t][L].push_back({(uint32_t)x,(uint8_t)n,(uint8_t)z});
            }
        }
    }
}
void seeds(int w,int rest,int n,U x) {
    if(!rest){add(x,w,n,w-n+3,0);return;}
    for(int d=1;d<=3 && d<=rest;++d)seeds(w,rest-d,n+1,(x<<d)|1);
}
int main(int argc,char**argv){
    if(argc!=2)return 1;
    W=atoi(argv[1]);
    assert(W>=6 && W<=N);
    ios_base::sync_with_stdio(false);
    // The gap fixes l once the time and the left record height are known.
    for(int w=1;w<=W;w++){
        total=0;
        seeds(w,w-1,1,1);
        for(int i=2;i<=w-5;i++)
        for(int j=2;j<=w-3-i;j++){
            int g=w-i-j;
            for(int t=g-2;t<=j;t++)
            for(int r=g-2;r<=t;r++){
                int l=t+g-2-r;
                if(tab[1][j][t][l].empty())continue;
                for(auto x:tab[0][i][t][r])
                for(auto y:tab[1][j][t][l])
                    add(U(x.x)|(U(y.x)<<(i+g)),w,x.n+y.n,x.z+y.z+min(3,g-3),t);
            }
        }
        for(int side=0;side<=1;side++)
        for(int v=1;v<2*w;v++)
        for(int n=1;n<=w;n++)
        for(int z=0;z<=w+3-n;z++)
            if(U c=late[side][v][n][z]){
                cout<<side+2<<" "<<w<<" 0 "<<v<<" "<<n<<" "<<z<<" "<<c<<"\n";
                late[side][v][n][z]=0;
            }
        cerr<<w<<" "<<total<<"\n";
        for(int side=0;side<=1;side++)
        for(int t=1;t<2*w;t++)
        for(int v=1;v<=t;v++)
        for(int n=1;n<=w;n++)
        for(int z=0;z<=w+3-n;z++)
            if(U c=cnt[side][t][v][n][z]){
                cout<<side<<" "<<w<<" "<<t<<" "<<v<<" "<<n<<" "<<z<<" "<<c<<"\n";
                cnt[side][t][v][n][z]=0;
            }
    }
}
