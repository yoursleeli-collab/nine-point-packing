// C++17 cross-check of the mesh, with no symmetry or corner reduction.
// g++ -O3 -std=c++17 audit.cpp -o audit && ./audit
// All three barycentric coordinates are stored. On the integer model of
// side n, squared physical distance is (w/n)^2 * sum(delta_i^2) / 2.
// Each component is in [0,768] and w = p/q with p <= 32822 and q <= 10000.
// The largest intermediate product is below 2*10^15.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using I = int64_t;
using V = array<I,3>;
using T = array<V,3>;
using D = vector<T>;
using Domains = array<D,13>;
using Holes = array<int,3>;
constexpr I n = 768;
void insist(bool ok) { if (!ok) throw runtime_error("audit check failed"); }

V mid(const V& a, const V& b) {
    V v{};
    for (int i=0;i<3;i++) {
        insist((a[i]+b[i])%2==0);
        v[i]=(a[i]+b[i])/2;
    }
    return v;
}

// The coordinates below are in units of n/12. Listed in boundary order,
// starting at the vertex of the half-sized triangle defining each kite.
Domains initial() {
    const int xy[12][8]={
        {0,0,3,0,2,2,0,3},   {6,0,3,3,2,2,3,0},   {0,6,0,3,2,2,3,3},
        {12,0,9,3,8,2,9,0},  {6,6,6,3,8,2,9,3},   {6,0,9,0,8,2,6,3},
        {0,12,0,9,2,8,3,9},  {0,6,3,6,2,8,0,9},   {6,6,3,9,2,8,3,6},
        {6,6,3,6,4,4,6,3},   {0,6,3,3,4,4,3,6},   {6,0,6,3,4,4,3,3}
    };
    Domains d;
    for (int k=1;k<=12;k++) {
        array<V,4> a{};
        for(int j=0;j<4;j++) {
            I x=xy[k-1][2*j]*(n/12), y=xy[k-1][2*j+1]*(n/12);
            a[j]={x,y,n-x-y};
        }
        d[k]={{a[0],a[1],a[2]},{a[2],a[3],a[0]}};
    }
    return d;
}

void refine(D& cells) {
    D next;
    next.reserve(4*cells.size());
    for(const T& u:cells) {
        V a=mid(u[1],u[2]), b=mid(u[2],u[0]), c=mid(u[0],u[1]);
        next.push_back({a,b,c});
        next.push_back({u[0],b,c});
        next.push_back({a,u[1],c});
        next.push_back({a,b,u[2]});
    }
    cells.swap(next);
}

// Extreme points are tried first. If none works, test every other vertex.
vector<V> points(const D& cells) {
    vector<V> v;
    for(const T& t:cells) for(const auto& a:t) v.push_back(a);
    sort(v.begin(),v.end());
    v.erase(unique(v.begin(),v.end()),v.end());
    for(int i=0;i<3;i++) {
        auto it=minmax_element(v.begin(),v.end(),[i](const V& a,const V& b){return a[i]<b[i];});
        V lo=*it.first, hi=*it.second;
        v.push_back(lo);
        v.push_back(hi);
    }
    reverse(v.begin(),v.end());
    return v;
}

bool compatible(const T& t,const vector<V>& v,I mm,I bound) {
    for(const V& b:v) for(const V& a:t) {
        I x=a[0]-b[0], y=a[1]-b[1], z=a[2]-b[2];
        if((x*x+y*y+z*z)*mm>=bound) return true;
    }
    return false;
}

Domains compute(const Holes& h,I p,I q) {
    Domains d=initial();
    vector<int> used;
    for(int i=12;i>=1;i--) {
        if(find(h.begin(),h.end(),i)==h.end()) used.push_back(i);
        else d[i].clear();
    }
    insist(used.size()==9);
    for(int depth=0;depth<=6;depth++) {
        if(depth>0) for(int i:used) refine(d[i]);
        bool changed;
        do {
            changed=false;
            for(int i:used) {
                auto v=points(d[i]);
                for(int j:used) if(i!=j) {
                    auto& r=d[j];
                    auto end=remove_if(r.begin(),r.end(),[&](const T& t) {
                        return !compatible(t,v,p*p,2*n*n*q*q);
                    });
                    if(end==r.begin()) return {};
                    if(end!=r.end()) {
                        changed=true;
                        r.erase(end,r.end());
                    }
                }
            }
        } while(changed);
    }
    return d;
}

void verify(Holes h, I l, I u, I q, const vector<array<I,4>>& ranges) {
    Domains d=compute(h,u,q);
    for(auto row:ranges) {
        auto [i,j,lo,hi]=row;
        insist(!d.at(i).empty());
        for(auto& cell:d[i]) for(auto& vertex:cell) {
            I x=vertex.at(j);
            insist(lo*q*n<=100*l*x && 100*u*x<=hi*q*n);
        }
    }
    cout<<"Verified ranges for "<<h[0]<<","<<h[1]<<","<<h[2]<<" without fixing corners.\n";
}

int main() {
    int total=0, left=0;
    for(int i=1;i<=10;i++) for(int j=i+1;j<=11;j++) for(int k=j+1;k<=12;k++) {
        total++;
        auto d=compute({i,j,k},339,100);
        if(any_of(d.begin(),d.end(),[](const D& a){return !a.empty();})) {
            left++;
            cout<<"Retained "<<i<<","<<j<<","<<k<<"\n";
        }
    }
    insist(total==220 && left==45);
    cout<<"All 220 cases at 339/100: 175 excluded, 45 retained.\n";
    verify({2,6,10},3154,3155,1000,{{8,0,0,4},{9,2,0,4},{8,1,210,218},{9,1,210,218},
        {11,0,94,106},{11,2,94,106},{11,1,113,118},{12,1,0,6}});
    verify({2,9,11},32821,32822,10000,{{3,0,0,4},{8,0,0,4},{6,1,0,4},{5,2,0,4},
        {6,0,224,230},{5,0,224,230},{12,0,110,116},{10,0,110,116},{12,1,48,68},{10,2,48,68}});
    for(Holes h:{Holes{2,5,8},Holes{2,5,11}})
        verify(h,3302,3303,1000,{{6,0,224,232},{6,1,0,4},{9,1,224,232},{9,2,0,4},
            {10,0,162,166},{10,1,114,118},{10,2,48,54},{12,0,110,118},{12,1,48,56}});
}
