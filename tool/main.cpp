#include "bam.hpp"
#include <mutex>
#include <memory_resource>
using namespace std;

// Read buffers use a single tile-local arena. Keep names only when
// overlapping mates might need to be collapsed into a single observation.
struct Read {
    int start, end, mq, flag, len;
    int errors=0,clipped=0;
    struct Cigar {
        const u32 *ptr;
        int n;
        const u32 *begin() const {return ptr;}
        const u32 *end() const {return ptr+n;}
    } ops;
    string_view seq, qual, name;
    bool rev() const { return flag&16; }
    int q(int i) const { return (byte_t)qual[i]; }
    Read(const byte_t *b,int offset,Tech tech,pmr::memory_resource &mem,const string &ref) {
        start=int(word(b+4))-offset;
        mq=b[9];
        flag=word(b+12)>>16;
        len=word(b+16);
        int n=word(b+12)&65535;
        int qn=0;
        if(tech==ILLUMINA && (flag&1) && abs((long long)int(word(b+28)))<len*2+80)
            qn=b[8];
        auto op=b+32+b[8];
        auto buf=(char*)mem.allocate(4*n+len*2+qn,4);
        ops={(u32*)buf,n};
        memcpy(buf,op,4*n);
        end=start;
        for(u32 c:ops) {
            int op=c&15;
            if(op==0 || op==2 || op==3 || op==7 || op==8) end+=c>>4;
        }
        auto packed=op+n*4;
        buf+=4*n;
        static constexpr char letters[]="=ACNGNNNTNNNNNNN";
        for(int i=0;i+1<len;i+=2) {
            byte_t b=packed[i/2];
            buf[i]=letters[b>>4];
            buf[i+1]=letters[b&15];
        }
        if(len%2) buf[len-1]=letters[packed[len/2]>>4];
        // BAM permits zero nibbles to encode a base equal to the
        // reference. Expand these in aligned sections before voting.
        if(memchr(buf,'=',len)) {
            int p=start,q=0;
            for(u32 c:ops) {
                int op=c&15,n=c>>4;
                if(op==0 || op==7 || op==8) {
                    for(int i=0;i<n;++i) if(buf[q+i]=='=')
                        buf[q+i]=p+i>=0 && p+i<int(ref.size())?ref[p+i]:'N';
                    p+=n;q+=n;
                } else if(op==1 || op==4) {
                    replace(buf+q,buf+q+n,'=','N');
                    q+=n;
                } else if(op==2 || op==3) p+=n;
            }
        }
        seq=string_view(buf,len);
        buf+=len;
        if(packed[(len+1)/2]==255) memset(buf,tech==ONT?18:30,len);
        else memcpy(buf,packed+(len+1)/2,len);
        qual=string_view(buf,len);
        if(qn) {
            memcpy(buf+len,b+32,qn);
            name=string_view(buf+len,qn);
        }
    }
};

struct Call {
    int pos;
    string ref, alt, gt;
    int dp;
    bool operator<(const Call& b) const {
        return tie(pos,ref,alt,gt)<tie(b.pos,b.ref,b.alt,b.gt);
    }
};
struct Base {
    int dp=0,hq=0,left=0,right=0,rev=0;
    int alt[4]={};
};
int code(char c) { return (c>>1)&3; }
constexpr char bases[]="ACTG";

struct Gap {
    int pos;
    int del;
    string ins;
    int support=1,reverse=0;
    bool operator<(const Gap& b) const {
        return tie(pos,del,ins)<tie(b.pos,b.del,b.ins);
    }
};

struct Tile {
    const Input &data;
    Tech tech;
    int offset,L,R,sz;
    string ref;
    pmr::monotonic_buffer_resource arena;
    vector<Read> reads;
    vector<Base> pile;
    vector<Gap> gaps;
    vector<Call> calls;
    int minQ;

    Tile(const Input &d,int a,int b):data(d),tech(d.tech) {
        int pad=tech==ILLUMINA?1024:16384;
        offset=max(0,a-pad);
        sz=min(data.fa.n,b+pad)-offset;
        L=a-offset; R=b-offset;
        ref=data.fa.get(offset,offset+sz);
        pile.resize(sz);
        minQ=tech==ILLUMINA?15:tech==HIFI?8:7;
        reads.reserve(tech==ILLUMINA?sz/3:1024);
        BamStream stream(data.bam);
        stream.seek(data.offsets[offset>>14]);
        while(const auto *record=stream.record()) {
            if(int(word(record))!=data.tid || int(word(record+4))>=offset+sz) break;
            int flag=word(record+12)>>16;
            if(flag&(4|256|512|1024|2048) || record[9]<10 || !word(record+16)) continue;
            reads.emplace_back(record,offset,tech,arena,ref);
            if(reads.back().end<=0) reads.pop_back();
        }
    }

    void addGap(int p,int d,string s,bool rev) {
        if(p<1 || p+d>=sz || (tech==ILLUMINA && (p<L-400 || p>R+400))) return;
        int floor=max(1,p-400);
        if(d) {
            while(p>floor && ref[p-1]==ref[p+d-1]) --p;
        } else {
            int end=p;
            int k=s.size();
            while(p>floor && ref[p-1]==s[k-1-((end-p)%k)]) --p;
            int shift=(end-p)%k;
            if(shift) rotate(s.begin(),s.end()-shift,s.end());
        }
        gaps.push_back({p-1,d,move(s),1,int(rev)});
    }
    void scan() {
        for(auto &read:reads) {
            int p=read.start,j=0;
            for(u32 c:read.ops) {
                int n=c>>4,op=c&15;
                if(n==0) continue;
                if(op==0||op==7||op==8) {
                    int last=min(n,sz-p);
                    for(int t=max(0,-p);t<last;++t) {
                        Base &b=pile[p+t];
                        char x=read.seq[j+t];
                        ++b.dp;
                        b.rev+=read.rev();
                        if(read.q(j+t)>=minQ && x!='N') {
                            ++b.hq;
                            if(x!=ref[p+t]) { ++b.alt[code(x)]; ++read.errors; }
                        }
                    }
                    j+=n;p+=n;
                } else if(op==1) {
                    if(n<=150) addGap(p,0,string(read.seq.substr(j,n)),read.rev());
                    j+=n;
                } else if(op==2) {
                    if(n<=150) addGap(p,n,"",read.rev());
                    p+=n;
                } else if(op==3) p+=n;
                else if(op==4) {
                    if(p>=0 && p<sz && n>=8) {
                        if(j==0) ++pile[p].left;
                        else ++pile[p].right;
                    }
                    read.clipped+=n;
                    j+=n;
                }
            }
        }
        sort(gaps.begin(),gaps.end());
        int k=0;
        for(int i=0;i<(int)gaps.size();++i) {
            if(k && !(gaps[k-1]<gaps[i])) {
                ++gaps[k-1].support;
                gaps[k-1].reverse+=gaps[i].reverse;
            }
            else { if(k!=i) gaps[k]=move(gaps[i]); ++k; }
        }
        gaps.resize(k);
    }
    vector<Call> run();
};

#include "local.hpp"
#include "long.hpp"
vector<Call> Tile::run() {
    scan();
    if(tech==ILLUMINA) Local(*this).shortReads();
    else LongReads(*this).run();
    sort(calls.begin(),calls.end());
    calls.erase(unique(calls.begin(),calls.end(),[](const Call &a,const Call &b) {
        return a.pos==b.pos && a.ref==b.ref && a.alt==b.alt && a.gt==b.gt;
    }),calls.end());
    return move(calls);
}

int main(int argc,char **argv) try {
    check(argc==5,"Usage: run.sh reads.bam ref.fa out.vcf threads");
    Input data(argv[1],argv[2]);
    int threads=max(1,min(64,stoi(argv[4])));
    int width=data.tech==ILLUMINA?65536:131072;
    int start=data.tech==ILLUMINA?max(0,((data.first-2048)/width)*width+1024):data.first/width*width;
    if(start>data.first) start=0;
    vector<pair<int,int>> jobs;
    for(int a=start;a<data.end;a+=width) jobs.emplace_back(a,min(data.end,a+width));
    vector<vector<Call>> results(jobs.size());
    vector<thread> workers;
    atomic<size_t> index{0};
    mutex guard;
    exception_ptr error;
    auto worker=[&]() {
        try {
            for(size_t i;(i=index++)<jobs.size();) {
                auto [a,b]=jobs[i];
                results[i]=Tile(data,a,b).run();
            }
        } catch(...) {
            lock_guard<mutex> locked(guard);
            error=current_exception();
        }
    };
    for(int i=1;i<min(threads,int(jobs.size()));++i) workers.emplace_back(worker);
    worker();
    for(auto &t:workers)t.join();
    if(error) rethrow_exception(error);
    ofstream out(argv[3]);
    out<<"##fileformat=VCFv4.2\n##source=RillDip\n##contig=<ID="<<data.fa.name<<",length="<<data.fa.n<<">\n"
       <<"##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
       <<"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
       <<"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Number of usable observations\">\n"
       <<"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
    int n=0;
    for(auto &v:results) for(auto &c:v) {
        out<<data.fa.name<<'\t'<<c.pos+1<<"\t.\t"<<c.ref<<'\t'<<c.alt<<"\t.\tPASS\t.\tGT:DP\t"<<c.gt<<':'<<c.dp<<'\n';
        ++n;
    }
    if(!n) out<<data.fa.name<<"\t1\t.\t"<<data.fa.get(0,1)<<"\t.\t.\t.\t.\tGT\t0/0\n";
    out.close();
    check(bool(out),"Could not write VCF");
    return 0;
} catch(const exception& e) {
    cerr<<"RillDip: "<<e.what()<<'\n';
    return 1;
}
