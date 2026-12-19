#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <stdexcept>
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

using namespace std;
using byte_t = unsigned char;
using u32 = uint32_t;
using u64 = uint64_t;

inline void check(bool ok, const string& why) {
    if (!ok) throw runtime_error(why);
}
inline u32 word(const byte_t *p) {
    u32 result;
    memcpy(&result,p,4);
    return result;
}

// Minimal system zlib I/O interface. The supplied compiler has the runtime
// shared object but no development header. Only raw DEFLATE is used.
extern "C" {
struct InflateBuffer {
    byte_t *in;
    unsigned ni;
    unsigned long consumed;
    byte_t *out;
    unsigned no;
    unsigned long written;
    char *message;
    void *state;
    void *(*allocate)(void*,unsigned,unsigned);
    void (*release)(void*,void*);
    void *user;
    int type;
    unsigned long checksum, reserved;
};
const char *zlibVersion();
int inflateInit2_(InflateBuffer*,int,const char*,int);
int inflateReset(InflateBuffer*);
int inflate(InflateBuffer*,int);
int inflateEnd(InflateBuffer*);
}

struct File {
    const byte_t *data;
    size_t size;
    File(const string &name) {
        int fd=open(name.c_str(),O_RDONLY);
        check(fd>=0,"Can't open "+name);
        size=lseek(fd,0,SEEK_END);
        data=(const byte_t*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);
        close(fd);
        check(data!=MAP_FAILED,"Can't map "+name);
    }
    ~File() { munmap((void*)data,size); }
};

struct Fasta {
    File file;
    string name;
    int n,cols,stride;
    u64 start;
    explicit Fasta(string path): file(path) {
        ifstream index(path+".fai");
        check(bool(index>>name>>n>>start>>cols>>stride) && cols>0 && n>0,"Bad FASTA index");
    }
    // Decode only the section needed, in zero-based coordinates.
    string get(int a,int b) const {
        string result(b-a,'N');
        for(int i=max(0,a);i<min(n,b);) {
            int count=min(min(n,b)-i,cols-i%cols);
            u64 p=start+u64(i/cols)*stride+i%cols;
            if (p+count>file.size) throw runtime_error("Short FASTA");
            for(int j=0;j<count;++j) result[i-a+j]=file.data[p+j]&0xdf;
            i+=count;
        }
        return result;
    }
};

struct BamStream {
    const File& f;
    InflateBuffer z{};
    size_t next=0;
    unsigned at=0,filled=0;
    byte_t buf[65536];
    vector<byte_t> extra;

    explicit BamStream(const File& file): f(file) {
        check(inflateInit2_(&z,-15,zlibVersion(),sizeof z)==0,"zlib initialization failed");
    }
    ~BamStream() { inflateEnd(&z); }
    bool load(size_t b) {
        at=filled=0;
        if(b>=f.size) return false;
        if(b+26>f.size) throw runtime_error("Short BGZF block");
        const auto *p=f.data+b;
        int bytes=(word(p+16)&65535)+1;
        if (bytes<26 || b+bytes>f.size) throw runtime_error("Invalid BGZF length");
        next=b+bytes;
        inflateReset(&z);
        z.in=const_cast<byte_t*>(p+18);
        z.ni=bytes-18;
        z.out=buf;
        z.no=sizeof(buf);
        if(inflate(&z,4)!=1 || z.written!=word(p+bytes-4)) throw runtime_error("BGZF decompression failed");
        filled=z.written;
        return filled!=0;
    }
    void seek(u64 vo) {
        load(vo>>16);
        at=vo&65535;
        check(at<=filled,"Invalid virtual offset");
    }
    const byte_t *take(unsigned n) {
        if(n<=filled-at) { at+=n; return buf+at-n; }
        if(at==filled && !load(next)) return nullptr;
        if(n<=filled-at) { at+=n; return buf+at-n; }
        extra.resize(n);
        for(unsigned i=0;i<n;) {
            if(at==filled && !load(next)) throw runtime_error("Unexpected end of BAM");
            int m=min(n-i,filled-at);
            memcpy(extra.data()+i,buf+at,m);
            at+=m; i+=m;
        }
        return extra.data();
    }
    const byte_t *record() {
        auto sz=take(4);
        if(!sz) return nullptr;
        u32 len=word(sz);
        if(len<32 || len>(1u<<28)) throw runtime_error("Bad BAM record size");
        return take(len);
    }
    int number() {
        auto p=take(4);
        if(!p) throw runtime_error("Missing BAM header");
        return int(word(p));
    }
};

enum Tech {ILLUMINA,HIFI,ONT};
struct Input {
    Fasta fa;
    File bam;
    int tid=-1, first=0, end=0;
    vector<u64> offsets;
    Tech tech=ILLUMINA;
    explicit Input(string reads,string ref):fa(ref),bam(reads) {
        BamStream in(bam);
        auto magic=in.take(4);
        check(magic && memcmp(magic,"BAM\1",4)==0,"Bad BAM magic");
        int len=in.number();
        check(len>=0,"Invalid BAM header length");
        istringstream header(string((const char*)in.take(len),len));
        string line, platform;
        int groups=0,declared=0;
        while(getline(header,line)) {
            if(line.compare(0,4,"@RG\t")!=0) continue;
            ++groups;
            bool seen=false;
            istringstream tags(line);
            string tag;
            while(getline(tags,tag,'\t')) if(tag.substr(0,3)=="PL:") {
                check(!seen,"Duplicate platform tag");
                seen=true;
                string value=tag.substr(3);
                if(!value.empty() && value.back()=='\r') value.pop_back();
                for(char &c:value) c=toupper((unsigned char)c);
                check(value=="ILLUMINA"||value=="PACBIO"||value=="ONT","Unknown read technology");
                check(!declared || platform==value,"Mixed platforms");
                platform=value;
                ++declared;
            }
        }
        check(declared==0 || declared==groups,"Missing read group platform");
        if(platform=="ONT") tech=ONT;
        if(platform=="PACBIO") tech=HIFI;
        int n=in.number();
        for(int i=0;i<n;++i) {
            int m=in.number();
            string name((const char*)in.take(m),m-1);
            in.number();
            if(name==fa.name) tid=i;
        }
        check(tid>=0,"Reference not in BAM");
        ifstream bai(reads+".bai",ios::binary);
        if(!bai && reads.size()>4) bai.open(reads.substr(0,reads.size()-4)+".bai",ios::binary);
        auto val=[&]() {u32 v=0; bai.read((char*)&v,4); return int(v);};
        check(bai && val()==0x01494142 && val()>tid,"Bad BAM index");
        for(int i=0;i<=tid;++i) {
            int bins=val();
            for(int j=0;j<bins;++j) {
                val();
                int chunks=val();
                bai.seekg(16LL*chunks,ios::cur);
            }
            int intervals=val();
            check(bai && intervals>=0 && intervals<1000000,"Bad BAI linear index");
            if(i==tid) {
                offsets.resize(intervals);
                bai.read((char*)offsets.data(),8LL*intervals);
            } else bai.seekg(8LL*intervals,ios::cur);
        }
        check(bool(bai),"Truncated BAM index");
        u64 last=0;
        for(auto &o:offsets) { if(!o) o=last; last=o; }
        auto p=find_if(offsets.begin(),offsets.end(),[](u64 a){return a!=0;});
        if(p==offsets.end()) return;
        in.seek(*p);
        auto r=in.record();
        if(!r || int(word(r))!=tid) return;
        first=max(0,int(word(r+4)));
        end=min(fa.n,int(offsets.size())*16384);
        fill(offsets.begin(),p,*p);
    }
};
