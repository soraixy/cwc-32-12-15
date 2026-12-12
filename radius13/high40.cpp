#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
constexpr int N=646;
using W=uint32_t;using ll=long long;
struct Ent{W w; uint8_t d; uint16_t b[13];};
int C3(int a,int b,int c){return a*(a-1)*(a-2)/6+b*(b-1)/2+c;}
long long total=0; W a[N];vector<Ent>E;vector<int>sm;
vector<int> H, nxt;int mode;
atomic<bool> hit{false};
void witness(int i,std::vector<int> const& fixed){
 #pragma omp critical
 if(!hit.exchange(true)){
  bitset<N> D;vector<W> out{E[i].w};for(int t=0;t<E[i].d;t++)D[E[i].b[t]]=1;
  for(int j:fixed){out.push_back(E[j].w);for(int t=0;t<E[j].d;t++)D[E[j].b[t]]=1;}
  for(int j=0;j<N;j++)if(!D[j])out.push_back(a[j]);
  assert(out.size()>N);sort(out.begin(),out.end());
  for(int k=0;k<(int)out.size();k++){
   assert(popcount(out[k])==15);
   for(int j=0;j<k;j++)assert(popcount(out[k]^out[j])>=12);
  }
  ofstream f("hit-high.hex");for(W w:out)f<<hex<<setfill('0')<<setw(8)<<w<<"\n";
  cout<<"FOUND "<<out.size()<<endl;
 }
}
void test(int root,vector<int> const& x,int k){
 if((int)x.size()<k)return;
 vector<int> y;bool OK=false;function<void(vector<int>const&)> rec=[&](vector<int>const&p){
  int n=p.size();
  if((int)y.size()==k){witness(root,y);OK=true;return;}
  for(int i=0;i<n&&int(y.size())+n-i>=k&&!OK;i++){
   y.push_back(p[i]);vector<int> q;
   for(int j=i+1;j<n;j++)if(popcount(E[p[j]].w^E[p[i]].w)>=12)q.push_back(p[j]);
   rec(q);y.pop_back();
  }
 };
 rec(x);
}
int main(int argc,char**argv){
 assert(argc==2);mode=atoi(argv[1]);assert(mode==12||mode==13);
 ifstream f("../codes/far40.hex");
 for(W& w:a)assert(f>>hex>>w);sort(a,a+N);
 ifstream g("far40ext13.hex");
 vector<int> roots;
 H.resize(C3(N,0,0)+1,-1);
 E.reserve(4431170);nxt.reserve(mode==12?8000000:4500000);
 for(W w;g>>hex>>w;){
  Ent x{};x.w=w;
  for(int i=0;i<N;i++)if(popcount(w^a[i])<12){
   if(x.d==mode){x.d=255;break;}x.b[x.d++]=i;
  }
  if(x.d>mode)continue;
  int i=E.size();E.push_back(x);if(x.d==mode)roots.push_back(i);
  if(mode==12&&x.d<4){sm.push_back(i);continue;}
  if(mode==13&&x.d<3){sm.push_back(i);continue;}
  if(mode==13){
   int& h=H[C3(x.b[2],x.b[1],x.b[0])];assert(int(nxt.size())<=i);
   nxt.resize(i);nxt.push_back(h);h=i;
  } else for(int t=0;t<4;t++){
   int b[3],n=0;for(int j=0;j<4;j++)if(j!=t)b[n++]=x.b[j];
   auto &h=H[C3(b[2],b[1],b[0])];assert(int(nxt.size())%4==0||t);
   assert(int(nxt.size())/4<=i);
   // Preserve i*4 addressing even for small rows that were not indexed.
   nxt.resize(i*4+t);nxt.push_back(h);h=i*4+t;
  }
 }
 assert((mode==12&&roots.size()==1119763)||(mode==13&&roots.size()==2572956));
 if(mode==12)assert(E.size()==1858214);else assert(E.size()==4431170);
 cout<<"mode "<<mode<<" roots "<<roots.size()<<" rows "<<E.size()<<" tiny "<<sm.size()<<endl;
 ll hist[50]{},closed=0,necessary=0;
 #pragma omp parallel reduction(+:hist[:50],closed,necessary)
 {
 bool here[N]{};vector<int> common;vector<int> extra[N];vector<int> active;
 #pragma omp for schedule(dynamic,128)
 for(int id:roots){
  if(hit.load(memory_order_relaxed))continue;
  const auto& r=E[id];for(int t=0;t<r.d;t++)here[r.b[t]]=true;
  auto visit=[&](int i,int canon){
   const auto& x=E[i];int z=-1;
   for(int j=x.d-1;j>=0;j--)if(!here[x.b[j]]){
    if(mode==13||z>=0)return;
    z=x.b[j];
   }
   if(mode==12&&canon>=0){
    // If one of first four is absent, only the triple omitting it
    // can be visited. Otherwise pick the first three.
    if((z<0||z>x.b[3])&&canon!=3)return;
   }
   if(popcount(x.w^r.w)<12)return;
   if(z<0)common.push_back(i);else{if(extra[z].empty())active.push_back(z);extra[z].push_back(i);}
  };
  for(int i:sm)visit(i,-1);
  for(int i=2;i<r.d;i++)for(int j=1;j<i;j++)for(int k=0;k<j;k++)
   for(int q=H[C3(r.b[i],r.b[j],r.b[k])];q>=0;q=nxt[q]){
    if(mode==13)visit(q,-1);else visit(q/4,q%4);
   }
  int h=common.size();test(id,common,mode);if(h>=mode)necessary++;
  for(int z:active){
   int v=common.size()+extra[z].size();h=max(h,v);
   if(v>=13&&!hit){
    vector<int> c=common;c.insert(c.end(),extra[z].begin(),extra[z].end());necessary++;
    test(id,c,13);
   }
   extra[z].clear();
  }
  common.clear();active.clear();for(int t=0;t<r.d;t++)here[r.b[t]]=false;
  hist[min(h,49)]++;closed++;
 }
 }
 cout<<"closed "<<closed<<" necessary "<<necessary<<" max histogram";
 for(int i=0;i<50;i++)if(hist[i])cout<<" "<<i<<":"<<hist[i];
 cout<<endl;if(!hit)assert(closed==ll(roots.size()));
}
