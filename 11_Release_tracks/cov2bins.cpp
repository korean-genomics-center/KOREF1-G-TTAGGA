// HMM-Flagger .cov (run-length, 1-based closed) -> mean depth per bin. Usage: cov2bins BIN PREFIX < file.cov
// Writes PREFIX.all.tsv and PREFIX.mapq10.tsv: contig, start, end, mean depth.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <iostream>
using namespace std;
int main(int c,char**v){ long B=atol(v[1]); string p=v[2]; FILE*f[2]={fopen((p+".all.tsv").c_str(),"w"),fopen((p+".mapq10.tsv").c_str(),"w")};
 ios::sync_with_stdio(false); string l,ctg; long len=0; vector<double> b[2];
 auto flush=[&]{ if(ctg.empty())return; for(int k=0;k<2;k++)for(size_t i=0;i<b[k].size();i++){ long s=i*B,e=min(len,s+B); fprintf(f[k],"%s\t%ld\t%ld\t%.2f\n",ctg.c_str(),s,e,b[k][i]/(e-s)); } };
 while(getline(cin,l)){ if(l.empty()||l[0]=='#')continue;
  if(l[0]=='>'){ flush(); size_t q=l.find(' '); ctg=l.substr(1,q-1); len=atol(l.c_str()+q+1); for(auto&x:b)x.assign((len+B-1)/B,0); continue; }
  char*e; long s=strtol(l.c_str(),&e,10)-1,t=strtol(e,&e,10); double d[2]; d[0]=strtod(e,&e); d[1]=strtod(e,&e);
  for(long x=s;x<t;){ long i=x/B,y=min(t,(i+1)*B); for(int k=0;k<2;k++)b[k][i]+=d[k]*(y-x); x=y; } }
 flush(); fclose(f[0]); fclose(f[1]); }
