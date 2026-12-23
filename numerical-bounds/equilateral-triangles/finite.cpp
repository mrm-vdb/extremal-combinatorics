// Check the maximum of a sum of local truth tables against forbidden triples.
#include <iostream>
#include <vector>
#include <algorithm>
#include <immintrin.h>
#include <cstdlib>
using namespace std;
using U=unsigned long long;
using I=long long;
constexpr I absent=-(1LL<<60);
struct Term{U mask;vector<I> table;};
int n,C,L,R;
U cover[3];
vector<Term> added[40];
vector<U> violates[40],cross;
vector<I> best[2];
I target,found;
U index_bits(U a,U b){
#ifdef __BMI2__
 return _pext_u64(a,b);
#else
 U i=0,t=1;
 while(b){if(a&(b&(-b)))i+=t;b&=b-1;t*=2;}
 return i;
#endif
}
void search(int i,U x,I val,int side){
 if(i==C && side==-1){
   for(int j=0;j<2;j++){
    fill(best[j].begin(),best[j].end(),absent);
    search(j?C+L:C,x,0,j);
   }
   for(size_t j=0;j<best[0].size();j++)if(best[0][j]!=absent){
    for(size_t k=0;k<best[1].size();k++)if(!(j&k)&&best[1][k]!=absent)
     found=max(found,val+best[0][j]+best[1][k]);
   }
   return;
 }
 if((side==0&&i==C+L)||(side==1&&i==n)){
   U sig=0;
   for(size_t j=0;j<cross.size();j++)
     if(!(cross[j]&~cover[1-side]&~x))sig|=1ULL<<j;
   best[side][sig]=max(best[side][sig],val);
   return;
 }
 for(int b=0;b<=1;b++){
   U y=x|(U(b)<<i);
   if(b)for(auto m:violates[i])if((y&m)==m)return;
   I z=val;
   for(const auto& term:added[i])z+=term.table[index_bits(y,term.mask)];
   search(i+1,y,z,side);
 }
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 for(int z=0;z<3;z++){
   int nt,nf;
   cin>>C>>L>>R>>target>>nt>>nf;
   n=C+L+R;
   cover[0]=((1ULL<<L)-1)<<C;cover[1]=((1ULL<<R)-1)<<(C+L);
   for(int i=0;i<n;++i){added[i].clear();violates[i].clear();}
   cross.clear();
   for(int i=0;i<nt;++i){
    U m;int k;cin>>m>>k;
    if((m&cover[0])&&(m&cover[1]))abort();
    Term t{m,vector<I>(1ULL<<__builtin_popcountll(m))};
    for(int j=0;j<k;j++){int a;I b;cin>>a>>b;t.table.at(a)=b;}
    added[63-__builtin_clzll(m)].push_back(move(t));
   }
   for(int i=0;i<nf;i++){
    U m;cin>>m;
    if((m&cover[0])&&(m&cover[1]))cross.push_back(m);
    else violates[63-__builtin_clzll(m)].push_back(m);
   }
   if(!cin || cross.size()>12)abort();
   for(auto& row:best)row.resize(1ULL<<cross.size());
   found=absent;
   search(0,U(0),I(0),-1);
   cout<<"Probe "<<z<<" maximum "<<found<<" expected "<<target<<endl;
   if(found!=target)return 1;
 }
}

