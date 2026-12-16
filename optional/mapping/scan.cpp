#include <bits/stdc++.h>
#include <zlib.h>
using namespace std;
int32_t integer(const char*p){int32_t v;memcpy(&v,p,4);return v;}
int readint(gzFile f){char s[4];if(gzread(f,s,4)!=4)throw runtime_error("truncated header");return integer(s);}
struct Gene{string name;int a,b;long n=0;};
int main(int argc,char**argv){
 if(argc!=3) return 1;
 gzFile f=gzopen(argv[1],"rb");if(!f)return 2;string out=argv[2];ofstream counts(out+".counts"),reads(out+".reads"),meta(out+".meta");
 if(readint(f)!=21840194)throw runtime_error("BAM magic");int len=readint(f);string hdr(len,0);gzread(f,hdr.data(),len);meta<<hdr;int refs=readint(f);vector<string> ref(refs);vector<vector<Gene>> genes(refs);
 for(auto &s:ref){int l=readint(f);s.resize(l);gzread(f,s.data(),l);s.pop_back();readint(f);}
 ifstream gf("data/mapping/features.tsv");if(!gf)return 4;string r,g;int a,b;while(gf>>r>>g>>a>>b){auto it=find(ref.begin(),ref.end(),r);if(it!=ref.end())genes[it-ref.begin()].push_back({g,a,b});}
 vector<long> byref(refs);long primary=0,uniqueReads=0,missingNH=0,mapped=0;char size[4];vector<char> buf;
 while(true){int got=gzread(f,size,4);if(!got)break;if(got!=4)throw runtime_error("size");int n=integer(size);buf.resize(n);if(gzread(f,buf.data(),n)!=n)throw runtime_error("record");char*p=buf.data();int flag=integer(p+12)>>16;if(flag&(256|2048))continue;++primary;int rid=integer(p),pos=integer(p+4),mq=(unsigned char)p[9];if(flag&4)continue;++mapped;if(flag&(512|1024)||mq<30||mq==255)continue;
 int lq=integer(p+16),nc=integer(p+12)&65535;char*cig=p+32+(unsigned char)p[8],*seq=cig+4*nc,*qual=seq+(lq+1)/2,*tag=qual+lq;int nh=-1;
 while(tag<p+n){char t=tag[2];bool wanted=tag[0]=='N'&&tag[1]=='H';tag+=3;int k=(t=='i'||t=='I'||t=='f')?4:(t=='S'||t=='s')?2:1;if(t=='Z'||t=='H')k=strlen(tag)+1;else if(t=='B')throw runtime_error("array tag");if(wanted)nh=k==4?integer(tag):k==2?(unsigned short)(unsigned char)tag[0]+256*(unsigned char)tag[1]:(unsigned char)*tag;tag+=k;}
 if(nh<0)++missingNH;if(nh!=1)continue;++uniqueReads;++byref[rid];
 int ro=pos,qo=0;vector<pair<int,int>> blocks;string bases;bool save=pos<1650 && pos>=0;for(int j=0;j<nc;j++){int v=integer(cig+4*j),op=v&15,l=v>>4;if(op==0||op==7||op==8){blocks.push_back({ro,ro+l});if(save)for(int k=qo;k<qo+l;k++){int u=(unsigned char)seq[k/2];bases+=((unsigned char)qual[k]>=30)?"=ACMGRSVTWYHKDBN"[(k%2)?u&15:u>>4]:'N';}ro+=l;qo+=l;}else if(op==1||op==4)qo+=l;else if(op==2||op==3){if(save&&l<3000)bases.append(l,'-');else save=false;ro+=l;}}
 int best=0,hit=-1;for(int j=0;j<(int)genes[rid].size();j++){auto &gene=genes[rid][j];int overlap=0;for(auto bl:blocks)overlap+=max(0,min(bl.second,gene.b)-max(bl.first,gene.a));if(overlap>best){hit=j;best=overlap;}else if(overlap==best)hit=-1;}if(hit>=0){genes[rid][hit].n++;if(save&&genes[rid][hit].name=="cox1")reads<<ref[rid]<<"\t"<<pos<<"\t"<<bases<<"\t"<<(p+32)<<"\t"<<(flag&128)<<"\n";}
 }for(int i=0;i<refs;i++)for(auto &v:genes[i])counts<<ref[i]<<"\t"<<v.name<<"\t"<<v.n<<"\n";for(int i=0;i<refs;i++)meta<<"UNIQUE "<<ref[i]<<" "<<byref[i]<<"\n";meta<<"COUNTS "<<primary<<" "<<mapped<<" "<<uniqueReads<<" "<<missingNH<<"\n";if(gzclose(f)!=Z_OK)return 3;
}
