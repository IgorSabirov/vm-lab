// Earliest arrival on each whole uninterrupted line. Times are infima of open intervals.
#include <algorithm>
#include <vector>
#include <cmath>
using namespace std;
extern "C" int arrival(int n,int L,int K,int nh,int cap,const int*line,const int*key,
  const double*left,const double*right,const int*init,const int*goal,const int*sorted_idx,
  double start,double delay,double*time,int*prev,int*num){
  const double INF=1.e9;
  vector<vector<int>> tab(nh);
  for(int p=0;p<n;++p){
    int i=sorted_idx[p];
    for(int k=0;k<K;++k)tab[key[i*K+k]].push_back(i);
  }
  for(int i=0;i<L;++i)time[i]=init[i]?start-delay:INF;
  for(int m=0;m<cap;++m){
    int cnt=0;
    for(int i=0;i<L;++i)if(goal[i]&&time[i]<INF)++cnt;
    num[m]=cnt;if(cnt)return m;
    double *next=time+L;
    copy(time,time+L,next);
    bool changed=false;
    for(int i=0;i<n;++i){
      int u=line[i];
      if(m>0&&time[u]>=time[u-L])continue;
      double lo=max(left[i],time[u]+delay),hi=right[i];
      if(lo>=hi)continue;
      for(int k=0;k<K;++k){
        for(int j:tab[key[i*K+k]]){
          if(left[j]>=hi)break;
          int v=line[j];double z=max(lo,left[j]);
          if(right[j]>z && next[v]>z){next[v]=z;prev[v]=u;changed=true;}
        }
      }
    }
    if(!changed)return -1;
    time=next;prev+=L;
  }
  return -2;
}
