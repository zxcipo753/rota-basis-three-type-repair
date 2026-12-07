// Coefficient of a prescribed type in a product of minors over small finite fields.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using namespace std;
using Key=uint64_t;
struct Ring {
    int p; bool binary;
    array<array<int,16>,16> gf{};
    explicit Ring(int q):p(q),binary(q==16) {
        for(int x=0;x<16;++x) for(int y=0;y<16;++y) {
            int v=x,r=0;
            for(int b=y;b;b>>=1) {if(b&1)r^=v; v<<=1; if(v&16)v^=19;}
            gf[x][y]=r;
        }
    }
    int add(int a,int b)const {return binary?a^b:(a>=p-b?a-(p-b):a+b);}
    int neg(int a)const {return binary||!a?a:p-a;}
    int mul(int a,int b)const {return binary?gf[a][b]:(int)((int64_t)a*b%p);}
    int det(const vector<vector<int>> &a)const {
        const int k=(int)a.size(); vector<int> dp(1<<k);dp[0]=1;
        for(int mask=0;mask+1<(1<<k);++mask) if(dp[mask]) {
            int r=__builtin_popcount((unsigned)mask);
            for(int j=0;j<k;++j)if(!(mask&(1<<j))) {
                int v=mul(dp[mask],a[r][j]);
                if(__builtin_popcount((unsigned)(mask>>(j+1)))%2)v=neg(v);
                int next=mask|(1<<j);dp[next]=add(dp[next],v);
            }
        }return dp.back();
    }
};
struct Term {Key delta;int weight;};
struct Bound{};
struct Job {
    int a,b,c,n,d,seed,pattern,sparsity;Ring K;vector<vector<int>> sets,U;int64_t rng;
    Job(int aa,int bb,int cc,int sd,int mode,int sparse,int q):
      a(aa),b(bb),c(cc),n(aa+bb+cc),d(bb+cc),seed(sd),pattern(mode),sparsity(sparse),K(q),rng(sd+1) {
        if(n>21 || b>7 || d>12)throw invalid_argument("dimension");
        vector<int> units;
        for(int i=1;i<n;++i)if(gcd(i,n)==1)units.push_back(i);
        for(int i=0;i<n;++i){
            vector<int> row, js;
            for(int k=0;k<d;++k){
                rng=rng*16807%2147483647;
                int x;
                if(sparse == 400){
                    const int masks[19]={1027,33,258,22,132,1537,97,12,52,260,513,193,1026,34,772,25,386,10,68};
                    if(n!=19 || b!=3 || c!=8)throw invalid_argument("explicit masks");
                    x=(masks[i]>>k)&1;
                }else if(sparse >= 200){
                    int width=k<b?b:c,g=k<b?k:k-b;
                    int t=k<b ? (seed/7+2)%units.size() : (seed/3+3)%units.size();
                    int shift=k<b ? seed%5 : (seed/11)%n;
                    int r=(units[t]*i+shift)%n;
                    bool on= r*width < (g+1)*n && (r+1)*width > g*n;
                    if((rng/256)%100 < sparse%100)on=true;
                    x=on ? (sparse>=300?1:1+(rng/17)%(K.binary?15:4)) : 0;
                }else if(sparse >= 100){
                    x = rng%3==1 ? 0 : (K.binary ? 1+(rng/31)%15 : 1+(rng/31)%4);
                }else x=K.binary?rng%16:(int)(rng%3)-1;
                if(x<0)x=K.p-1;
                if(sparse<200 && (rng/256)%100<(sparsity%100))x=0;
                row.push_back(x);js.push_back((i+k)%n);
            }U.push_back(row);sets.push_back(js);
        }
        if(pattern && n>=2*d) {
            int l=n/2,r=n-l;
            for(int i=0;i<n;++i)for(int k=0;k<d;++k)
                sets[i][k]=i<l?(i+k)%l:l+(i-l+k)%r;
            for(int k=0;k<pattern;++k){
                int i=k%l,j=l+k%r;
                int h=(2*k)%d; swap(sets[i][h],sets[j][h]);
            }
        }
    }
    vector<Term> terms(const vector<int>& js) {
        vector<Term> out;
        for(unsigned mask=0;mask<(1u<<d);++mask)if(__builtin_popcount(mask)==b){
            vector<vector<int>> A,B; Key delta=0;int inversions=0;
            for(int j=0;j<d;++j){
                const auto &v=U[js[j]];
                if(mask>>j&1){
                    inversions+=B.size();A.emplace_back(v.begin(),v.begin()+b);
                    delta+=Key(1)<<(3*js[j]);
                }else B.emplace_back(v.begin()+b,v.end());
            }
            int w=K.mul(K.det(A),K.det(B));if(inversions%2)w=K.neg(w);
            if(w)out.push_back({delta,w});
        }return out;
    }
    pair<int,int> bounded() {
        const Key one=0x1111111111111111ULL >> (4*(16-n));
        const Key guard=8*one;
        vector<vector<Term>> factors;
        for(const auto &js:sets){
            auto f=terms(js);
            if(f.empty())return {0,0};
            for(auto &t:f){
                Key digits=0;
                for(int j=0;j<n;++j)if(t.delta>>(3*j)&1)digits|=Key(1)<<(4*j);
                t.delta=digits;
            }
            factors.push_back(std::move(f));
        }
        auto start=min_element(factors.begin(),factors.end(),[](const auto &a,const auto &b){return a.size()<b.size();});
        rotate(factors.begin(), start, factors.end());
        vector<int> must(n),could(n);
        vector<pair<Key,Key>> bounds(n);
        for(int i=n-1;i>=0;--i){
            Key lower=0,upper=0,common=factors[i][0].delta,all=0;
            for(auto t:factors[i]){common&=t.delta;all|=t.delta;}
            for(int j=0;j<n;++j){
                if(must[j]>b)return {0,0};
                lower|=Key(max(0,b-could[j]))<<(4*j);upper|=Key(b-must[j])<<(4*j);
                must[j]+=(common>>(4*j))&1;could[j]+=(all>>(4*j))&1;
            }
            bounds[i]={guard-lower,guard+upper};
        }
        unordered_map<Key,int> cur{{0,1}},next;
        size_t peak=0;
        for(int i=0;i<n;++i){
            auto [lo,hi]=bounds[i];
            for(auto [k,v]:cur)if(v)for(auto t:factors[i]){
                Key e=k+t.delta;
                if(((hi-e)&(lo+e)&guard)!=guard)continue;
                int &a=next[e];a=K.add(a,K.mul(t.weight,v));
                if(next.size()>600000)throw Bound();
            }
            cur.swap(next);next.clear();peak=max(peak,cur.size());
        }
        return {cur[one*b],(int)peak};
    }

    pair<int,int> wide_bounds() {
        vector<vector<Term>> factors;
        for(const auto &js:sets){
            auto f=terms(js);
            if(f.empty())return {0,0};
            factors.push_back(std::move(f));
        }
        vector<int> must(n),could(n);
        vector<vector<array<int,3>>> checks(n);
        for(int i=n-1;i>=0;--i){
            Key common=factors[i][0].delta,any=0;
            for(auto t:factors[i]){common&=t.delta;any|=t.delta;}
            for(int j=0;j<n;++j){
                if(must[j]>b)return {0,0};
                checks[i].push_back({3*j,max(0,b-could[j]),b-must[j]});
                must[j]+=(common>>(3*j))&1;could[j]+=(any>>(3*j))&1;
            }
        }
        unordered_map<Key,int> cur{{0,1}},next;
        size_t peak=0;
        for(int i=0;i<n;++i){
            for(auto [k,v]:cur)if(v)for(auto t:factors[i]){
                Key e=k+t.delta;bool valid=true;
                for(const auto &check:checks[i]){
                    int digit=(e>>check[0])&7;
                    if(digit<check[1] || digit>check[2]){valid=false;break;}
                }
                if(!valid)continue;
                auto &x=next[e];x=K.add(x,K.mul(v,t.weight));
                if(next.size()>690000)throw Bound();
            }
            cur.swap(next);next.clear();peak=max(peak,cur.size());
        }
        Key goal=0;for(int j=0;j<n;++j)goal|=Key(b)<<(3*j);
        return {cur[goal],(int)peak};
    }

    pair<int,int> run(){
        if(n>16)return wide_bounds();
        if(n<=16){
            try { return bounded(); } catch(const Bound&) { /* Retry in the original factor order. */ }
        }
        vector<int> seen(n); size_t high=0;
        unordered_map<Key,int> poly,nxt;poly[0]=1;
        for(auto &js:sets){
            auto ts=terms(js); if(ts.empty())return {0,(int)high};
            vector<pair<int,int>> checks;
            for(int j:js) {++seen[j];checks.push_back({3*j,max(0,b-d+seen[j])});}
            // Bound before insertion, including transient zero coefficients.
            for(auto item:poly) if(item.second)for(auto t:ts) {
                Key k=item.first+t.delta;bool ok=true;
                for(auto [shift,lo]:checks){int v=(k>>shift)&7;if(v>b||v<lo){ok=false;break;}}
                if(!ok)continue;
                int &val=nxt[k];val=K.add(val,K.mul(item.second,t.weight));
                if(nxt.size()>850000)throw Bound();
            }
            poly.swap(nxt);nxt.clear();high=max(high,poly.size());
            if(poly.empty())return {0,(int)high};
        }
        Key goal=0;for(int j=0;j<n;++j)goal|=Key(b)<<(3*j);
        return {poly[goal],(int)high};
    }
};
int main(int argc,char**argv) {
    if(argc!=9)return 2;
    int a=atoi(argv[1]),b=atoi(argv[2]),c=atoi(argv[3]),first=atoi(argv[4]),count=atoi(argv[5]);
    int pattern=atoi(argv[6]),sparse=atoi(argv[7]),q=atoi(argv[8]);
    for(int seed=first;seed<first+count;++seed)try{
        Job job(a,b,c,seed,pattern,sparse,q);auto [v,high]=job.run();
        if(v){cout<<a<<" "<<b<<" "<<c<<" "<<seed<<" "<<pattern<<" "<<sparse<<" "<<q<<" "<<v<<" "<<high<<endl;if(q==16)break;}
    }catch(const Bound&){cout<<"CAP "<<seed<<endl;break;}
}
