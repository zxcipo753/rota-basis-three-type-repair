// Exact fixed-rank bit-plane convolution for the ordinary (1,5,5) mixed coefficient.
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
#include <bitset>
#include <string>
using Word=uint64_t;
using Vec=std::vector<Word>;
using Planes=std::vector<Vec>;
struct Term { unsigned mask;int val; };
int fieldq;
int mul(int a,int b) {
  int z=0,poly=fieldq==2?3:fieldq==4?7:19;
  while(b){if(b&1)z^=a; b>>=1;a<<=1;if(a&fieldq)a^=poly;}
  return z;
}
int det(std::array<std::array<int,5>,5> a) {
  int z=1;
  for(int j=0;j<5;j++) {
    int k=j;while(k<5&&!a[k][j])k++;
    if(k==5)return 0;
    std::swap(a[k],a[j]);int p=a[j][j],ip=1;
    while(mul(ip,p)!=1)ip++;
    z=mul(z,p);
    for(int i=j+1;i<5;i++){int t=mul(a[i][j],ip);for(int l=j+1;l<5;l++)a[i][l]^=mul(t,a[j][l]);}
  }
  return z;
}
std::array<size_t,10> codes;
size_t encode(unsigned m){size_t s=0;for(int j=0;j<10;j++)if(m>>j&1)s+=codes[j];return s;}
void addshift(Vec& dest,const Vec& src,size_t shift) {
 size_t p=shift/64;int r=shift%64;
 for(size_t i=0;i<src.size();i++)dest[p+i]^=src[i]<<r;
 if(r)for(size_t i=0;i<src.size();i++)dest[p+i+1]^=src[i]>>(64-r);
}
Planes build(const std::vector<std::vector<Term>>& factors,bool reverse,int width) {
 Planes a(width,Vec(1));a[0][0]=1;auto wt=encode(1023);
 for(auto &f:factors){
   size_t maxshift=0;
   for(auto t:f){auto s=encode(t.mask);maxshift=std::max(maxshift,reverse?wt-s:s);}
   Planes b(width,Vec(a[0].size()+(maxshift+63)/64+1));
   for(auto t:f){auto s=encode(t.mask);if(reverse)s=wt-s;
     for(int i=0;i<width;i++){int k=mul(1<<i,t.val);
       for(int j=0;j<width;j++)if(k>>j&1)addshift(b[j],a[i],s);}
   }
   a.swap(b);
 }
 return a;
}
int main(int argc,char**argv) {
 if(argc!=4)return 2;
 fieldq=std::stoi(argv[1]);int start=std::stoi(argv[2]),runs=std::stoi(argv[3]);
 if(fieldq!=2&&fieldq!=4&&fieldq!=16)return 2;
 int width=fieldq==2?1:fieldq==4?2:4;
 codes[0]=1;for(int j=1;j<10;j++)codes[j]=6*codes[j-1];
 for(int seed=start;seed<start+runs;seed++){
   int u[11][10];uint32_t state=1+seed;
   for(auto& row:u)for(int& v:row){state=1664525u*state+1013904223u;v=(state>>16)%fieldq;}
   std::vector<std::vector<Term>> f(11);
   for(int miss=0;miss<11;miss++)for(unsigned s=0;s<2048;s++)if(!(s>>miss&1)&&__builtin_popcount(s)==5){
     std::array<std::array<int,5>,5>L{},R{};int i=0,j=0;
     for(int m=0;m<11;m++)if(m!=miss){if(s>>m&1){for(int k=0;k<5;k++)L[i][k]=u[m][k];i++;}
       else{for(int k=0;k<5;k++)R[j][k]=u[m][5+k];j++;}}
     int z=mul(det(L),det(R));if(z)f[miss].push_back({s,z});
   }
   std::stable_sort(f.begin(),f.end(),[](const auto&a,const auto&b){return a.size()<b.size();});
   std::vector<std::vector<Term>> l,r;
   for(int i=1;i<11;i++)(i%2?l:r).push_back(f[i]);
   auto left=build(l,false,width),right=build(r,true,width);
   size_t size=left[0].size();right[0].reserve(right[0].size()+1);
   for(auto& v:right)v.resize(std::max(size+encode(1023)/64+3,v.size()+2));
   std::vector<Vec> sieves(10,Vec(size));
   for(int j=0;j<10;j++)for(size_t k=0;k<64*size;k+=6*codes[j])
     for(size_t x=k;x<std::min(64*size,k+5*codes[j]);){
       size_t len=std::min<size_t>(64-x%64,std::min(64*size,k+5*codes[j])-x);
       Word bits=len==64?~Word(0):(Word(1)<<len)-1;
       sieves[j][x/64]|=bits<<(x%64);x+=len;
     }
   int out=0;Vec mask(size);
   for(auto t:f[0]) {
     std::fill(mask.begin(),mask.end(),~Word(0));
     for(int j=0;j<10;j++)if(t.mask>>j&1)for(size_t k=0;k<size;k++)mask[k]&=sieves[j][k];
     auto shift=encode(t.mask);int rem=shift%64;size_t off=shift/64;
     for(int i=0;i<width;i++)for(int j=0;j<width;j++){
       Word parity=0;
       for(size_t k=0;k<size;k++){
         Word y=right[j][k+off]>>rem;if(rem)y|=right[j][k+off+1]<<(64-rem);
         parity^=mask[k]&left[i][k]&y;
       }
       if(__builtin_parityll(parity))out^=mul(t.val,mul(1<<i,1<<j));
     }
   }
   std::cout<<"ordinary singleton q="<<fieldq<<" seed="<<seed<<" value="<<out<<std::endl;
   if(out)return 1;
 }
}
