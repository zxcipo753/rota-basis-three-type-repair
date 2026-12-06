// All rank-seven cographic pairs, using the dual of the union of two labelled trees.
#include "tree7.hpp"
using Matrix = std::array<Row,n>;
using Network = std::array<Row,28>;

Network signed_paths(const Tree &tree) {
    Network paths{};
    for (int i=0;i<n;++i) {
        Forest f;
        for (int k=0;k<n;++k) if (k!=i) require(f.join(tree[k]),"spanning tree");
        int root=f.root(tree[i].second);
        for (int e=0;e<28;++e) {
            auto [u,v]=edges[e];
            paths[e][i]=int(f.root(v)==root)-int(f.root(u)==root);
        }
    }
    return paths;
}
long long det7(Matrix a) {
    long long b[n][n];
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)b[i][j]=a[i][j];
    long long prev=1,sgn=1;
    for(int k=0;k<n-1;++k) {
        int r=k;
        while(r<n && !b[r][k])++r;
        if(r==n)return 0;
        if(r!=k){std::swap(b[r],b[k]);sgn=-sgn;}
        for(int i=k+1;i<n;++i)for(int j=k+1;j<n;++j) {
            const long long numerator=b[k][k]*b[i][j]-b[i][k]*b[k][j];
            b[i][j]=numerator/prev;
        }
        prev=b[k][k];
    }
    return sgn*b[n-1][n-1];
}
int minor3(const Row &a,const Row &b,const Row &c,int i,int j,int k) {
    return a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i]);
}
bool certificate(const Matrix &columns,const Row &binary,const Template &t) {
    Row piv{};
    for(int j=0;j<n;++j) {
        int mask=t.remaining[j];
        auto idx=t.bindex[j];
        const int *z=compress_to_four[mask];
        int x=expand_four[mask][kernel[z[binary[idx[0]]]][z[binary[idx[1]]]][z[binary[idx[2]]]]];
        while(x) {
            int k=__builtin_ctz(static_cast<unsigned>(x));
            if(!piv[k]) {piv[k]=x;break;}
            x^=piv[k];
        }
        if(!x)return false;
    }
    Matrix normals{};Row countA{},countB{};
    for(int j=0;j<n;++j) {
        const auto &idx=t.bindex[j];
        const auto &a=columns[idx[0]], &b=columns[idx[1]], &c=columns[idx[2]];
        int rem[4],used=0;
        for(int k=0;k<n;++k) {
            if(t.axes[j]&bit(k))++countA[k]; else rem[used++]=k;
            if(t.selected[j]&bit(k))++countB[k];
        }
        require(used==4 && pop(t.selected[j])==3,"multiplicities");
        for(int k=0;k<4;++k) {
            int r[3],w=0;
            for(int q=0;q<4;++q)if(q!=k)r[w++]=rem[q];
            normals[j][rem[k]]=(k%2?-1:1)*minor3(a,b,c,r[0],r[1],r[2]);
        }
        for(int i:idx)
            require(std::inner_product(normals[j].begin(),normals[j].end(),columns[i].begin(),0)==0,"orthogonality");
    }
    for(int i=0;i<n;++i)require(countA[i]==3 && countB[i]==3,"row counts");
    return std::abs(det7(normals))==1;
}
int main() {
    init();
    auto ts=shapes();auto second=labelled_trees();
    require(ts.size()==23 && second.size()==262144,"tree coverage");
    Row ord{};std::iota(ord.begin(),ord.end(),0);
    std::vector<Template> templates;
    do {templates.push_back(make_template(ord));} while(std::next_permutation(ord.begin()+1,ord.end()));
    long long count=0,attempts=0;int longest=0;
    for(const auto &tree:ts) {
        const auto paths=signed_paths(tree);
        for(const auto &word:second) {
            Matrix raw{}; Row bits{},owner{},order{};
            for(int j=0;j<n;++j)for(int i=0;i<n;++i) {
                // The first dual basis consists of the second primal tree.
                raw[i][j]=-paths[word[j]][i];
                if(raw[i][j])bits[i]|=bit(j);
            }
            owner.fill(-1);
            for(int i=0;i<n;++i){int seen=0;require(match(i,bits,owner,seen),"support matching");}
            for(int j=0;j<n;++j)order[owner[j]]=j;
            int tries=0;
            auto works=[&]() {
                Matrix cols{};Row masks{};
                for(int i=0;i<n;++i){cols[i]=raw[order[i]];masks[i]=bits[order[i]];}
                for(const auto &t:templates){++tries;if(certificate(cols,masks,t))return true;}
                return false;
            };
            bool found=works();
            if(!found) {
                std::iota(order.begin(),order.end(),0);
                do {if(works()){found=true;break;}} while(std::next_permutation(order.begin(),order.end()));
            }
            require(found,"missing integral prefix");
            ++count;attempts+=tries;longest=std::max(longest,tries);
        }
    }
    require(count==6029312,"pair count");
    std::cout<<"{\"pairs\":"<<count<<",\"attempts\":"<<attempts<<",\"longest\":"<<longest<<"}\n";
}
