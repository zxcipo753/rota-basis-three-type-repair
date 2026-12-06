// All binary triples in rank 3, or all binary (2,2) tuples in rank 4.
// Normalize the first basis by a linear isomorphism and the first row by column order.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>

using Vec=std::vector<int>;

int parity(int x) {return __builtin_popcount(static_cast<unsigned>(x))%2;}
struct Survey {
    int n,q,num,states;std::vector<Vec> perms,neighbors,rowpos;
    Vec unit,power,ann;
    long long tuples=0,types=0,total0=0,total1=0,forced=0,need_up=0,need_down=0,unreached=0,frozen=0,both=0;
    std::map<std::string,int> shown;
    explicit Survey(int r):n(r),q(1<<r),unit(r),power(r,1),ann(q) {
        for(int j=0;j<n;++j)unit[j]=1<<j;
        Vec p(n);std::iota(p.begin(),p.end(),0);
        do{perms.push_back(p);}while(std::next_permutation(p.begin(),p.end()));
        num=perms.size();for(int i=1;i<n;++i)power[i]=num*power[i-1];states=power.back();
        for(int x=1;x<q;++x)for(int normal=1;normal<q;++normal)if(!parity(x&normal))ann[x]|=1<<normal;
        neighbors.resize(states);rowpos.resize(states,Vec(n));
        std::vector<Vec> next(num);
        for(int t=0;t<num;++t)for(int i=0;i<n;++i)for(int j=i+1;j<n;++j) {
            Vec a=perms[t];std::swap(a[i],a[j]);
            next[t].push_back(std::lower_bound(perms.begin(),perms.end(),a)-perms.begin());
        }
        for(int t=0;t<states;++t) {
            int z=t;auto &w=rowpos[t];
            for(int r0=1;r0<n;++r0,z/=num)w[r0]=z%num;
            for(int r0=0;r0<n;++r0)for(int a=0;a<(int)next[0].size();++a) {
                int z0=t;
                if(r0) z0+=(next[w[r0]][a]-w[r0])*power[r0-1];
                else for(int u=1;u<n;++u)z0+=(next[w[u]][a]-w[u])*power[u-1];
                neighbors[t].push_back(z0);
            }
        }
    }
    std::vector<Vec> bases() {
        std::vector<Vec> out;
        for(int set=1;set<1<<q;set+=2){ // low bit is a sentinel, labels use bits 1..q-1
            if(__builtin_popcount((unsigned)set)!=n+1)continue;
            Vec b;int a=(1<<q)-2;
            for(int x=1;x<q;++x)if(set>>x&1){b.push_back(x);a&=ann[x];}
            if(!a)out.push_back(b);
        }
        return out;
    }
    int key(const Vec &b,const Vec &p){
        int mask=0;
        for(int v:b){
            int u=0;for(int j=0;j<n;++j)if(v>>j&1) u|=1<<p[j];
            mask|=1<<u;
        }
        return mask;
    }
    void tuple(const std::vector<Vec>& bs,int weight) {
        types++;tuples+=weight;
        bool graphic=true,disjoint=true,no_tight=true;
        for(const auto &b:bs)for(int x:b){int odd=x/(x&-x);if((odd&(odd+1))!=0)graphic=false;}
        if(n==4)for(int x:bs.back())if((x&(x-1))==0)disjoint=false;
        for(int a=1;a<q-1;++a){
            bool all=true;
            for(auto b:bs){int present=0;for(int x:b)if(!(x&~a))++present;
                if(present!=__builtin_popcount((unsigned)a))all=false;}
            if(all)no_tight=false;
        }
        std::vector<int8_t> h(states,0);
        Vec zeros, loads(q,0);
        for(int t=1;t<q;++t)for(auto b:bs)for(int v:b)loads[t]+=parity(t&v);
        for(int t=0;t<states;++t) {
            auto &w=rowpos[t];
            for(int c=0;c<n;++c) {
                int root=(1<<q)-2;
                for(int i=0;i<n;++i)root&=ann[bs[i][perms[w[i]][c]]];
                if(root==0)continue;
                if(h[t]!=0 || (root&(root-1))){h[t]=-1;break;}
                h[t]=__builtin_ctz((unsigned)root);
            }
            if(h[t]==0){zeros.push_back(t);++total0;}else if(h[t]>0)++total1;
        }
        std::vector<unsigned char> red(states,0);
        int single=n*(n-1)/2;
        for(int mode=0;mode<(n==3?4:6);++mode) {
            Vec queue=zeros;
            std::vector<unsigned char> seen(states,0);
            for(int z:zeros)seen[z]=1;
            for(size_t i=0;i<queue.size();++i){
                int a=queue[i],H=h[a],end=mode==4?2*single:n*single;
                for(int j=mode==5?2*single:0;j<end;++j) {
                    int b=neighbors[a][j],G=h[b];if(G<=0 || seen[b])continue;
                    if(H && ((mode==0 && H!=G)||(mode==1 && loads[H]>loads[G])||(mode==2 && loads[H]<loads[G])))continue;
                    seen[b]=1;queue.push_back(b);
                }
            }
            for(int t=0;t<states;++t)if(h[t]>0 && !seen[t]){
                std::string tag;
                if(mode==0){++forced;tag="fixed";}
                if(mode==1){++need_up;tag="rise";}
                if(mode==2){++need_down;tag="fall";}
                if(mode==3){++unreached;tag="L1";}
                if(mode==4){++frozen;red[t]=1;tag="one_group";}
                if(mode==5 && red[t]){++both;tag="both_groups";}
                if(tag.empty())continue;
                if(graphic)tag+="_graphic";
                if(disjoint)tag+="_disjoint";
                if(no_tight)tag+="_no_flat";
                if(n==4 && mode>=4){
                    bool red_simple=true,blue_simple=true;
                    for(int c=0;c<n;++c){
                        auto value=[&](int r){return bs[r][perms[rowpos[t][r]][c]];};
                        if(value(0)==value(1))red_simple=false;
                        if(value(2)==value(3))blue_simple=false;
                    }
                    if(blue_simple)tag+="_blue_simple";
                    if(red_simple)tag+="_red_simple";
                }
                if(shown[tag]++==0){
                    std::cout<<"CASE "<<tag<<" "<<n<<" "<<t<<" normal "<<(int)h[t]<<" load "<<loads[h[t]]<<"\n";
                    for(int i=0;i<n;++i){std::cout<<"row";for(int s:perms[rowpos[t][i]])std::cout<<" "<<bs[i][s];std::cout<<"\n";}
                }
            }
        }
    }
    void run() {
        auto bs=bases();
        if(n==3) {
            for(int i=0;i<(int)bs.size();++i)for(int j=i;j<(int)bs.size();++j)
                tuple({unit,bs[i],bs[j]},(i==j?1:2));
        } else {
            std::set<int> visited;
            for(auto b:bs){
                int k=key(b,perms[0]);if(visited.count(k))continue;
                std::set<int> orbit;
                for(auto p:perms)orbit.insert(key(b,p));
                visited.insert(orbit.begin(),orbit.end());
                tuple({unit,unit,b,b},orbit.size());
            }
        }
        std::cout<<"SUMMARY n "<<n<<" D_choices "<<bs.size()<<" normalized_tuples "<<tuples<<" representatives "<<types<<" states_per "<<states
          <<" zero "<<total0<<" one "<<total1<<" fixed_traps "<<forced<<" need_rise "<<need_up<<" need_fall "<<need_down
          <<" L1_unreached "<<unreached<<" frozen_blue_traps "<<frozen<<" both_frozen_separately_trap "<<both<<"\n";
    }
};
int main(int argc,char** argv){if(argc!=2)return 2;int n=std::atoi(argv[1]);if(n!=3&&n!=4)return 2;Survey s(n);s.run();}
