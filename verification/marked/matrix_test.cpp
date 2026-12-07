// Direct characteristic-two checks of the marked exterior coefficient and of
// its expansion as genuine seven-by-seven determinants of column normals.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using Row=std::array<int,7>;
using Mat=std::array<Row,7>;
constexpr int full=127;
using std::swap;

struct Field {
    int q;
    int mul[64][64]{}, inv[64]{};
    Field(int order,int irreducible):q(order) {
        for(int a=0;a<q;++a)for(int b=0;b<q;++b){
            int x=a,y=b,r=0;
            while(y){if(y&1)r^=x; y>>=1; x<<=1; if(x&q)x^=irreducible;}
            mul[a][b]=r;
            if(r==1)inv[a]=b;
        }
        for(int i=1;i<q;++i)assert(inv[i]);
    }
    int det(Mat a,int size)const {
        int v=1;
        for(int j=0;j<size;++j){
            int r=j;while(r<size && !a[r][j])++r;
            if(r==size)return 0;
            swap(a[j],a[r]);v=mul[v][a[j][j]];
            for(int i=j+1;i<size;++i)if(a[i][j]){
                int u=mul[a[i][j]][inv[a[j][j]]];
                for(int k=j+1;k<size;++k)a[i][k]^=mul[u][a[j][k]];
            }
        }return v;
    }
};
std::vector<Row> dual_support(const Row &target){
    std::map<Row,bool> support;
    Row perm={0,1,2,3,4,5,6};
    do{
        Row out{};bool legal=true;
        for(int j=0;j<7;++j){
            const int b=1<<perm[j];if(target[j]&b){legal=false;break;}
            out[j]=full^target[j]^b;
        }
        if(!legal)continue;
        std::sort(out.begin(),out.begin()+6);
        if(std::adjacent_find(out.begin(),out.begin()+6)==out.begin()+6)
            support[out]=!support[out];
    }while(std::next_permutation(perm.begin(),perm.end()));
    std::vector<Row> words;for(auto &kv:support)if(kv.second)words.push_back(kv.first);
    return words;
}
struct Minors {
    const Field &F;
    int value[128][128]{};
    Minors(const Field &f, const Mat &X):F(f) {
        for(int u=0;u<128;++u)if(__builtin_popcount((unsigned)u)==3)
        for(int v=0;v<128;++v)if(__builtin_popcount((unsigned)v)==3){
            Mat a{};int h=0;
            for(int i=0;i<7;++i)if(u>>i&1){int k=0;for(int j=0;j<7;++j)if(v>>j&1)a[h][k++]=X[i][j];++h;}
            value[u][v]=F.det(a,3);
        }
    }
    int compound(const std::vector<Row>& ys,const Row& x)const {
        int v=0;
        for(const Row& y:ys){
            int scalar=value[y[6]][x[6]];
            if(!scalar)continue;
            Mat six{};for(int i=0;i<6;++i)for(int j=0;j<6;++j)six[i][j]=value[y[i]][x[j]];
            v^=F.mul[scalar][F.det(six,6)];
        }return v;
    }
    int layouts(Row target,const Row& source)const {
        int sum=0;
        do{
            Mat normals{};
            for(int j=0;j<7;++j)for(int k=0;k<7;++k)if(!(target[j]>>k&1))
                normals[j][k]=value[full^target[j]^(1<<k)][source[j]];
            sum^=F.det(normals,7);
        }while(std::next_permutation(target.begin(),target.begin()+6));
        return sum;
    }
};
int main(){
    int n; Row y{};std::cin>>n;
    for(int &v:y)std::cin>>v;
    std::vector<Row> xs(n);for(Row &x:xs)for(int &v:x)std::cin>>v;
    assert(std::cin&&n==12096);
    auto dual=dual_support(y);
    int tests=0,units=0,zeros=0,layout_checks=0;
    for(auto field: {std::pair<int,int>{4,7},{8,11},{16,19},{32,37}}){
        Field f(field.first,field.second);
        int field_units=0,field_zeros=0;
        for(int trial=0;trial<4;++trial){
            Mat X{};int64_t u=1781+7649*trial+field.first;
            for(int r=0;r<7;++r)for(int c=0;c<7;++c){
                u=u*16807%2147483647;X[r][c]=trial==0?(r==c):u%f.q;
            }
            if(trial==1){
                X=Mat{};for(int i=0;i<7;++i)X[i][i]=1;
                for(int h=0;h<85;++h){
                    u=u*16807%2147483647;int i=u%7;
                    u=u*16807%2147483647;int j=(i+1+u%6)%7;
                    u=u*16807%2147483647;int c=1+u%(f.q-1);
                    for(int k=0;k<7;++k)X[i][k]^=f.mul[c][X[j][k]];
                }
            }
            if(trial==3)X[6]=X[0];
            int d=f.det(X,7),expected=f.mul[d][f.mul[d][d]];
            Minors co(f,X);int v=0;
            for(auto &x:xs)v^=co.compound(dual,x);
            assert(v==expected);++tests;
            if(d){++units;++field_units;}else{++zeros;++field_zeros;}
            for(int i: {0,157,941}){
                assert(co.layouts(y,xs[i])==co.compound(dual,xs[i]));++layout_checks;
            }
        }assert(field_units>=2 && field_zeros>=1);
    }
    std::cout<<"{\"matrices\":"<<tests<<",\"invertible\":"<<units<<",\"singular\":"<<zeros
             <<",\"raw_layout_sums\":"<<layout_checks<<",\"terms_per_layout_sum\":720,\"dual_terms\":"<<dual.size()<<"}\n";
}
