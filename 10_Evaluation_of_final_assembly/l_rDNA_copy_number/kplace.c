// kplace: report, for every read, the positions of marker 31-mers (canonical) it contains.
// markers file: one per line "kmer<TAB>id" (id = integer marker index). Reads: FASTA (plain or via stdin).
// output (stdout): read_name <TAB> read_len <TAB> n_hits <TAB> comma list of marker_id:read_pos:orient
//   orient = 1 if the k-mer occurs in the read in the same orientation as the canonical marker string, else 0
// build: gcc -O3 -o kplace kplace.c ; usage: zcat reads.fa.gz | ./kplace markers.tsv > hits.tsv
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define K 31
static uint64_t *keys; static int32_t *vals; static uint64_t cap;
static inline uint64_t h64(uint64_t x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static void put(uint64_t k,int32_t v){uint64_t i=h64(k)&(cap-1);while(vals[i]>=0&&keys[i]!=k)i=(i+1)&(cap-1);keys[i]=k;vals[i]=v;}
static inline int32_t get(uint64_t k){uint64_t i=h64(k)&(cap-1);while(vals[i]>=0){if(keys[i]==k)return vals[i];i=(i+1)&(cap-1);}return -1;}
static int enc(int c){switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;}return -1;}
static uint64_t encs(const char*s){uint64_t x=0;for(int i=0;i<K;i++)x=(x<<2)|enc(s[i]);return x;}

static char *seq=NULL; static size_t slen=0, scap=0; static char name[4096];
static char *out=NULL; static size_t ocap=0;
static void flush_read(void){
  if(!name[0])return;
  uint64_t mask=(K==32)?~0ULL:((1ULL<<(2*K))-1), f=0, r=0; int l=0; size_t n=0, olen=0;
  if(!out){ocap=1<<20;out=malloc(ocap);} out[0]=0;
  for(size_t i=0;i<slen;i++){
    int c=enc(seq[i]); if(c<0){l=0;f=r=0;continue;}
    f=((f<<2)|c)&mask; r=(r>>2)|((uint64_t)(3-c)<<(2*(K-1))); l++;
    if(l>=K){uint64_t can=f<r?f:r; int32_t v=get(can);
      if(v>=0){ if(olen+64>ocap){ocap*=2;out=realloc(out,ocap);} olen+=sprintf(out+olen,"%s%d:%zu:%d",n?",":"",v,i+1-K,f<=r?1:0); n++; }}
  }
  if(n) printf("%s\t%zu\t%zu\t%s\n",name,slen,n,out);
}
int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage: kplace markers.tsv < reads.fa\n");return 1;}
  FILE*m=fopen(argv[1],"r"); if(!m){perror("markers");return 1;}
  size_t nm=0; char line[256]; while(fgets(line,sizeof line,m))nm++; rewind(m);
  cap=1; while(cap<nm*3)cap<<=1; keys=malloc(cap*8); vals=malloc(cap*4); memset(vals,0xff,cap*4);
  while(fgets(line,sizeof line,m)){char km[64]; int id; if(sscanf(line,"%63s %d",km,&id)==2&&strlen(km)==K) put(encs(km),id);}
  fclose(m); fprintf(stderr,"loaded %zu markers\n",nm);
  char *buf=NULL; size_t bcap=0; ssize_t len; name[0]=0;
  while((len=getline(&buf,&bcap,stdin))>0){
    if(buf[len-1]=='\n')buf[--len]=0;
    if(buf[0]=='>'){flush_read(); char*p=buf+1; size_t j=0; while(p[j]&&p[j]!=' '&&p[j]!='\t'&&j<4095){name[j]=p[j];j++;} name[j]=0; slen=0;}
    else { if(slen+len+1>scap){scap=(slen+len+1)*2; seq=realloc(seq,scap);} memcpy(seq+slen,buf,len); slen+=len; }
  }
  flush_read(); return 0;
}
