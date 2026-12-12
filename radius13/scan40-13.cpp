#include<bits/stdc++.h>
#include<immintrin.h>
#include<omp.h>
using namespace std;using W=uint32_t;
alignas(64) W a[656];
int main(int argc,char**argv){
 ifstream f("../codes/far40.hex");for(int i=0;i<646;i++)assert(f>>hex>>a[i]);sort(a,a+646);
 for(int i=646;i<656;i++)a[i]=~0u;
 for(int i=0;i<646;i++){
 assert(popcount(a[i])==15);for(int j=0;j<i;j++)assert(popcount(a[i]^a[j])>=12);}
 int K=argc>1?atoi(argv[1]):12;assert(K>=7&&K<=32);
 vector<vector<W>> lo(21);for(W x=0;x<(1<<20);x++)lo[popcount(x)].push_back(x);
 long long N=0; vector<W> keep; double start=omp_get_wtime();
 #pragma omp parallel reduction(+:N)
 {
 vector<W> found;
 #pragma omp for schedule(dynamic,4)
 for(int h=0;h<4096;h++){
  const auto& L=lo[15-popcount((W)h)];N+=L.size();for(W low:L){
   W x=low|(h<<20);auto xx=_mm512_set1_epi32(x);int deg=0;
   for(int i=0;i<656;i+=16){
    auto k=_mm512_popcnt_epi32(_mm512_xor_si512(xx,_mm512_load_si512(a+i)));
    deg+=popcount((unsigned)_mm512_cmplt_epi32_mask(k,_mm512_set1_epi32(12)));if(deg>K)break;
   }
   if(deg<=K&&!binary_search(a,a+646,x))found.push_back(x);
  }
 }
 #pragma omp critical
 keep.insert(keep.end(),found.begin(),found.end());
 }
 assert(N==565722720);sort(keep.begin(),keep.end());vector<int>hist(K+1);ofstream out("far40ext13.hex");vector<W>control;
 for(W x:keep){
  int d=0;for(int i=0;i<646;i++)d+=popcount(a[i]^x)<12;
  assert(d<=K);hist[d]++;
  out<<hex<<setw(8)<<setfill('0')<<x<<'\n';
 }
 ifstream old("../target648/global-near.tsv");vector<W>orig;string s;
 for(W x;old>>hex>>x;){orig.push_back(x);getline(old,s);}
 sort(orig.begin(),orig.end());
 cout<<"all "<<N<<" hist";for(auto n:hist)cout<<" "<<n;
 cout<<" total "<<keep.size()<<" sec "<<omp_get_wtime()-start<<endl;
}
