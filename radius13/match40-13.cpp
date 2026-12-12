#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using W=uint32_t;using U=uint64_t;
constexpr int M=646, mx=14;
struct Ent {W w;uint8_t d;uint16_t b[13];};
vector<Ent> E;
W a[M];
int K,lim,lo; 
struct Row{
 vector<int> n; int count[mx]{};
};
Row indiv[M],joint[M*(M-1)/2];
inline int pairidx(int x,int y){if(x<y)swap(x,y); return x*(x-1)/2+y;}
struct Search{
 int root;bool used[M]{};int occ[M]{};int arr[mx]{};int path[mx+1];
 long long nodes=0,opts=0,leaves=0; 
 bool okay(int id,int t){
  for(int i=0;i<t;i++)if(popcount(E[path[i]].w ^ E[id].w)<12)return false;
  return true;
 }
 void dfs(int t,int m){
  nodes++;if(t>m){
   vector<W>code; for(int i=0;i<M;i++)if(!occ[i])code.push_back(a[i]);for(int i=0;i<t;i++)code.push_back(E[path[i]].w);
   sort(code.begin(),code.end());assert((int)code.size()>M);for(int i=0;i<(int)code.size();i++){assert(popcount(code[i])==15);for(int j=0;j<i;j++)assert(popcount(code[i]^code[j])>=12);}
   #pragma omp critical
   {
    ofstream f("hit.hex");for(W w:code)f<<hex<<setfill('0')<<setw(8)<<w<<'\n';f.close();cout<<"FOUND "<<code.size()<<endl;exit(0);
   }
  }
  int pivot=-1,score=INT_MAX;int r=K-m,md=E[root].d,threshold=min(md,r+1);
  for(int i=0;i<m;i++)if(!used[arr[i]]){
   int b=arr[i];int s=indiv[b].count[threshold]*32+indiv[b].count[md];
   if(s<score){score=s;pivot=b;}
  }
  assert(pivot>=0);used[pivot]=1;int z=0;
  auto tryadd=[&](int id,int fst){
    opts++; const auto& x=E[id];int add=0;
    for(int j=0;j<x.d;j++){
      int y=x.b[j];
      if(!occ[y]){if(++add>r)return;}
      else if(fst>=0&&y!=pivot){if(fst!=y)return; fst=-1;}
    }
    if(!okay(id,t))return;
    z++;
    int n=m;
    for(int j=0;j<x.d;j++)if(!occ[x.b[j]]++)arr[n++]=x.b[j];
    path[t]=id;dfs(t+1,n);
    for(int j=0;j<x.d;j++)--occ[x.b[j]];
  };
  const auto& S=indiv[pivot];
  bool pairmode=(m>1&&S.count[md]-S.count[threshold]>200);
  int n=S.count[pairmode?threshold:md];for(int j=0;j<n;j++){
    int id=S.n[j];if(id>=root)break;tryadd(id,-1);
  }
  if(pairmode)for(int i=0;i<m;i++)if(arr[i]!=pivot){
    const auto& Q=joint[pairidx(arr[i],pivot)];
    for(int j=Q.count[threshold];j<Q.count[md];j++){
     int id=Q.n[j];if(id>=root)break;tryadd(id,arr[i]);
    }
  }
  if(!z)leaves++;
  used[pivot]=0;
 }
 void run(int id){
  root=id;path[0]=id;auto& x=E[id];
  for(int i=0;i<x.d;i++)occ[arr[i]=x.b[i]]=1;
  dfs(1,x.d);
  for(int i=0;i<x.d;i++)occ[x.b[i]]=0;
 }
};
int main(int argc,char**argv){
 double start=omp_get_wtime();K=atoi(argv[1]);lim=argc>2?atoi(argv[2]):K;lo=argc>3?atoi(argv[3]):1;
 assert(K>=1&&lim<=K&&K<=13);
 ifstream f("../codes/far40.hex");for(W& w:a)assert(f>>hex>>w);sort(a,a+M);
 ifstream g("far40ext13.hex");vector<vector<Ent>> buck(lim+1);
 for(W w;g>>hex>>w;){
  Ent x{}; x.w=w; for(int i=0;i<M;i++)if(popcount(w^a[i])<12){if(x.d==lim){x.d=255;break;}x.b[x.d++]=i;}
  assert(x.d>0); if(x.d<=lim)buck[x.d].push_back(x);
 }
 vector<int> border(lim+1);
 for(int d=1;d<=lim;d++){
   for(auto& x:buck[d]){
    int id=E.size();E.push_back(x);
    for(int j=0;j<d;j++){
     indiv[x.b[j]].n.push_back(id);
     if(d>=2)for(int l=0;l<j;l++)joint[pairidx(x.b[j],x.b[l])].n.push_back(id);
    }
   }
   border[d]=E.size();for(auto&r:indiv)r.count[d]=r.n.size();for(auto&r:joint)r.count[d]=r.n.size();
 }
 double prev=omp_get_wtime();cout<<"K "<<K<<" loaded "<<E.size()<<" sec "<<prev-start<<endl;
 for(int d=lo;d<=lim;d++){
  long long nodes=0,leaves=0,opts=0;
  #pragma omp parallel reduction(+:nodes,leaves,opts)
  {
    Search s;
    #pragma omp for schedule(dynamic,32)
    for(int i=border[d-1];i<border[d];i++)s.run(i);
    nodes+=s.nodes;leaves+=s.leaves;opts+=s.opts;
  }
  cout<<"maxdeg "<<d<<" roots "<<border[d]-border[d-1]<<" nodes "<<nodes<<" leaves "<<leaves<<" options "<<opts<<" sec "<<omp_get_wtime()-prev<<" nohit"<<endl;
  prev=omp_get_wtime();
 }
}
