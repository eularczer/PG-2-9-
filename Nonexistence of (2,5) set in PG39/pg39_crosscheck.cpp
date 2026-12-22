// Optional independent check of the matching computation, using the
// three 26-point representatives. No interpolation or planar search.
// Compile with c++ -std=c++17 -O3 pg39_crosscheck.cpp -o pg39_crosscheck
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Compile with assertions enabled
#endif
using namespace std;
using Vec = array<int,3>;
using Row = array<int,10>;             // a mask of 9 bits on each ray
using Plane = array<bool,91>;
using Key = uint64_t;

const int reps[3][26] = {
 {0,3,4,6,8,16,17,22,23,28,35,37,38,47,49,56,58,64,71,73,74,81,82,83,84,85},
 {0,1,2,5,7,14,16,19,21,28,34,37,38,39,41,43,47,48,58,62,65,66,77,78,81,82},
 {0,1,4,5,6,12,15,21,26,34,35,37,38,48,51,57,62,64,71,73,78,81,82,86,87,89}
};
const vector<int> tests[2][3] = {
 {{63,14,58,36,68,34,52,3},{53,44,57,77,69,39,51},{31,37,69,60,28,67,41}},
 {{24,16,57,87,7,33,30},{81,33,32,3,8,38},{64,6,25,24,80}}
};
Vec P[91]; Plane incidence[91], D[3];
int plusF[9][9], timesF[9][9], inverseF[9], transformMask[9][9][512], total[512];

Vec operator+(Vec u,Vec v) {
    for (int i=0;i<3;i++) u[i]=plusF[u[i]][v[i]];
    return u;
}
Vec operator*(int a,Vec u) {
    for (auto &x:u) x=timesF[a][x];
    return u;
}
int leading(Vec u) {
    for (int x:u) if (x) return x;
    assert(false);
    return 0;
}
int number(Vec u) {
    u=inverseF[leading(u)]*u;
    if (u[0]) return 9*u[1]+u[2];
    if (u[1]) return 81+u[2];
    return 90;
}
void init() {
    // Successive powers of 1+i with i^2=-1 in characteristic 3.
    const int cyclic[8]={1,4,6,7,2,8,3,5};
    for (int a=0;a<8;a++) for (int b=0;b<8;b++)
        timesF[cyclic[a]][cyclic[b]]=cyclic[(a+b)%8];
    for (int a=0;a<9;a++) for (int b=0;b<9;b++) {
        plusF[a][b]=(a%3+b%3)%3+3*((a/3+b/3)%3);
        if (timesF[a][b]==1) inverseF[a]=b;
    }
    for (int mask=0;mask<512;mask++) for (int x=0;x<9;x++) if (mask&(1<<x)) {
        total[mask]=plusF[total[mask]][x];
        for (int a=1;a<9;a++) for (int b=0;b<9;b++)
            transformMask[a][b][mask]|=1<<plusF[timesF[a][x]][b];
    }
    for (int i=0;i<91;i++) {
        if (i<81) P[i]={1,i/9,i%9};
        else if (i<90) P[i]={0,1,i-81};
        else P[i]={0,0,1};
        assert(number(P[i])==i);
    }
    for (int i=0;i<91;i++) for (int j=0;j<91;j++) {
        int x=0;
        for (int t=0;t<3;t++) x=plusF[x][timesF[P[i][t]][P[j][t]]];
        incidence[i][j]=(x==0);
    }
    for (int r=0;r<3;r++) {
        for (auto j:reps[r]) D[r][j]=true;
        for (auto &L:incidence) {
            int n=0;
            for (int j=0;j<91;j++) if (L[j] && D[r][j]) n++;
            assert(n==2 || n==5);
        }
    }
}

// Ordered rays of a plane with basis u,v are u+jv, then v at infinity.
Vec ray(Vec u, Vec v, int j) { return j==9?v:u+j*v; }
int linear(int a,int b,int j) { return j==9?b:plusF[a][timesF[j][b]]; }
int sizeOf(int x) {
    int k=0;
    while (x) { k+=x&1; x>>=1; }
    return k;
}

// Enumerate all projective images in the given chart, modulo the two
// translations. For a fixed p the complement to p has ten directions.
// The images of the two basis vectors have arbitrary independent
// projections there. The omitted p components amount exactly to shifts.
set<Row> catalogue(bool internal, const Row &want) {
    set<Row> out;
    for (auto &T:D) for (int i=0;i<91;i++) if (T[i]==internal) {
        Vec p=P[i];
        int pivot=find(p.begin(),p.end(),1)-p.begin();
        vector<Vec> comp;
        for (auto &u:P) if (!u[pivot]) comp.push_back(u);
        assert(comp.size()==10);
        int masks[91]={};
        for (auto &w:comp) for (int x=0;x<9;x++)
            if (T[number(w+x*p)]) masks[number(w)]|=1<<x;
        for (auto &u:comp) for (auto &v:comp) if (u!=v) {
            if (sizeOf(masks[number(u)])!=want[0] || sizeOf(masks[number(v)])!=want[9])
                continue;
            for (int h=1;h<=8;h++) {
                Row raw;
                bool good=true;
                for (int j=0;j<10;j++) {
                    Vec w=ray(u,h*v,j);
                    raw[j]=transformMask[leading(w)][0][masks[number(w)]];
                    if (sizeOf(raw[j])!=want[j]) { good=false; break; }
                }
                if (!good) continue;
                // Subtract the linear function interpolating the means on
                // the first and last rays. Its coefficients are in F_9.
                int a=timesF[internal?2:1][total[raw[0]]];
                int b=timesF[internal?2:1][total[raw[9]]];
                for (int j=0;j<10;j++)
                    raw[j]=transformMask[1][linear(a,b,j)][raw[j]];
                assert(!total[raw[0]] && !total[raw[9]]);
                for (int c=1;c<=8;c++) {
                    Row tmp;
                    for (int j=0;j<10;j++) tmp[j]=transformMask[c][0][raw[j]];
                    out.insert(tmp);
                }
            }
        }
    }
    if (internal) assert(out.size()==140 || out.size()==122);
    else assert(out.size()==1888);
    return out;
}

struct Step {
    vector<int> oldRays, newRays;
    unordered_map<Key,vector<Key>> allowed;
};
Step steps[8];
long long counts[8];
int assigned[91];
void extend(int i,int n) {
    const Step &s=steps[i];
    Key key=0;
    for (int d:s.oldRays) key=(key<<9)+assigned[d];
    auto it=s.allowed.find(key);
    if (it==s.allowed.end()) return;
    counts[i]+=it->second.size();
    if (i+1==n) return;
    for (Key value:it->second) {
        for (int d:s.newRays) { assigned[d]=value&511; value>>=9; }
        extend(i+1,n);
    }
}

void check(int r,bool internal) {
    const vector<int> &ids=tests[internal][r];
    int n=ids.size();
    Plane seen{};
    for (int i=0;i<n;i++) {
        steps[i]=Step{};
        counts[i]=0;
        Step &s=steps[i];
        vector<int> dirs;
        for (int d=90;d>=0;d--) if (incidence[ids[i]][d]) dirs.push_back(d);
        assert(dirs.size()==10);
        // Choose a different basis from that of the Python program.
        // In plane 2, u must not lie in the first plane.
        if (i==1 && seen[dirs[0]]) swap(dirs[0],dirs[1]);
        Vec u=P[dirs[0]],v=P[dirs[1]];
        Row want,dir,coeff;
        int marked=0;
        for (int j=0;j<10;j++) {
            Vec w=ray(u,v,j);
            int d=dir[j]=number(w);
            coeff[j]=inverseF[leading(w)];
            assert(incidence[ids[i]][d]);
            marked+=D[r][d];
            want[j]=internal?(D[r][d]?1:4):(D[r][d]?5:2);
            if (seen[d]) s.oldRays.push_back(d);
            else {
                for (int l=i+1;l<n;l++) if (incidence[ids[l]][d]) {
                    s.newRays.push_back(d);
                    break;
                }
            }
            seen[d]=true;
        }
        assert(marked==(internal?5:2));
        assert(s.oldRays.size()<=7 && s.newRays.size()<=7);
        auto rows=catalogue(internal,want);
        int actual[91]={};
        for (auto R:rows) {
            if (i==0) {
                bool first=true;
                for (int c=2;c<9;c++) {
                    Row tmp;
                    for (int j=0;j<10;j++) tmp[j]=transformMask[c][0][R[j]];
                    if (tmp<R) first=false;
                }
                if (!first) continue;
            }
            for (int a=0;a<(i<2?1:9);a++) for (int b=0;b<(i==0?1:9);b++) {
                for (int j=0;j<10;j++) {
                    int x=transformMask[1][linear(a,b,j)][R[j]];
                    actual[dir[j]]=transformMask[coeff[j]][0][x];
                }
                Key key=0,value=0;
                for (int d:s.oldRays) key=(key<<9)+actual[d];
                for (auto it=s.newRays.rbegin();it!=s.newRays.rend();++it)
                    value=(value<<9)+actual[*it];
                s.allowed[key].push_back(value);
            }
        }
    }
    extend(0,n);
    cout<<(internal?287:260)<<" "<<char('A'+r);
    for (int i=0;i<n;i++) cout<<" "<<counts[i];
    cout<<endl;
    assert(counts[n-1]==0);
}
int main() {
    init();
    for (bool b:{false,true}) for (int r=0;r<3;r++) check(r,b);
}
