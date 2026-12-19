#pragma once

// All interval endpoints use zero-based half-open reference coordinates.
// An insertion occupies the empty interval at a boundary.
struct Region {
    int lo, hi;
    bool gap, clip=false;
};

struct Local {
    Tile &t;
    const string &ref;
    const vector<Base> &pile;
    const vector<Read> &reads;
    size_t first=0;
    explicit Local(Tile &tile): t(tile),ref(t.ref),pile(t.pile),reads(t.reads) {}

    int rightEnd(const Gap &g) const {
        int p=g.pos+1;
        int r=p+g.del;
        while(r<t.sz && r-p<250 &&
            ref[r]==(g.del ? ref[r-g.del] : g.ins[(r-p)%g.ins.size()])) ++r;
        return r;
    }
    // Trim all three sequences together so alternate repeat lengths share
    // an anchor, including changes on opposite chromosomes.
    void emit(int p,string r,string a,string b,int dp) {
        if((r==a && r==b) || r.find('N')!=string::npos ||
            a.find('N')!=string::npos || b.find('N')!=string::npos) return;
        if(a.size()==r.size() && b.size()==r.size() && r.size()>1) {
            for(int i=0;i<(int)r.size();++i)
                if(a[i]!=r[i] || b[i]!=r[i]) emit(p+i,r.substr(i,1),a.substr(i,1),b.substr(i,1),dp);
            return;
        }
        while(!r.empty()&&!a.empty()&&!b.empty()&&r.back()==a.back()&&a.back()==b.back()) {
            r.pop_back(); a.pop_back(); b.pop_back();
        }
        if(r.empty()||a.empty()||b.empty()) {
            if(p==0) return;
            --p; r=ref[p]+r; a=ref[p]+a; b=ref[p]+b;
            while(p>0 && r.back()==a.back() && a.back()==b.back()) {
                --p;
                for(string *v:{&r,&a,&b}) {v->pop_back(); *v=ref[p]+*v;}
            }
        }
        size_t shift=0;
        while(shift+1<min({r.size(),a.size(),b.size()}) &&
            r[shift]==a[shift] && a[shift]==b[shift]) ++shift;
        p+=shift;
        if(p<t.L || p>=t.R) return;
        if(shift) { r.erase(0,shift); a.erase(0,shift); b.erase(0,shift); }
        string gt;
        if(a==b) gt="1/1";
        else if(r==a || r==b) { if(r==a) swap(a,b); gt="0/1"; }
        else { if(b<a) swap(a,b); a+=","+b; gt="1/2"; }
        t.calls.push_back({p+t.offset,move(r),move(a),gt,dp});
    }
    // Map an interbase reference coordinate to a query boundary. Take
    // insertions on the inside of the requested interval.
    static int cursor(const Read &r,int site,bool right) {
        int p=r.start,j=0;
        for(u32 c:r.ops) {
            int op=c&15,n=c>>4;
            if(op==0||op==7||op==8) {
                if(site<p+n || (!right && site==p+n)) return j+site-p;
                j+=n;p+=n;
            } else if(op==1) {
                if(site==p && !right) return j;
                j+=n;
            } else if(op==2||op==3) {
                if(site<p+n) return j;
                p+=n;
            } else if(op==4) {
                if(j>0) break;
                j+=n;
            }
        }
        return j+site-p;
    }

    struct Obs {
        const Read *read;
        int x,y;
        double w;
        string_view seq() const {return string_view(read->seq).substr(x,y-x);}
    };

    // Use an exact flank to recover the other end of a partly clipped
    // allele. Multiple placements are resolved by proximity to the CIGAR.
    int anchor(const Read &r,int i,int p,bool right) const {
        int k=9;
        if(p-k<0 || p+k>t.sz) return -1;
        // A short match inside a tandem repeat cannot anchor a clipped
        // read. Require enough context to identify the repeat boundary.
        string_view context(ref);
        int start=max(0,p-75);
        auto neighborhood=context.substr(start,p+75-start);
        string_view key;
        for(;;++k) {
            if(k>26 || (right ? p+k>t.sz : p<k)) return -1;
            key=context.substr(right?p:p-k,k);
            size_t match=neighborhood.find(key);
            if(match!=string::npos && neighborhood.find(key,match+1)==string::npos) break;
        }
        int best=-1,distance=91;
        string_view seq(r.seq);
        for(auto j=seq.find(key); j!=string::npos;j=seq.find(key,j+1)) {
            int candidate=int(j)+(right?0:k);
            if(abs(candidate-i)<distance) best=candidate,distance=abs(candidate-i);
        }
        return best;
    }
    bool span(const Region& window,const Read& r,Obs& o) const {
        int l=window.lo,h=window.hi;
        int x=cursor(r,l,false),y=cursor(r,h,true);
        double w=min(1.,(r.mq+5.)/35.);
        if(window.gap) {
            int flank=window.clip?5:3;
            bool left=l-r.start<flank || x<flank || x>r.len;
            bool right=r.end-h<flank || r.len-y<flank || y<0;
            if(left&&right) return false;
            if(!left && l>=flank && ref.compare(l-flank,flank,r.seq,x-flank,flank)!=0) left=true;
            if(!right && h+flank<=t.sz && ref.compare(h,flank,r.seq,y,flank)!=0) right=true;
            if(left) {
                int i=anchor(r,x,l,false);
                if(i>=0) x=i;
                else if(x<flank || l<r.start+flank) return false;
                else w*=.7;
            }
            if(right) {
                int i=anchor(r,y,h,true);
                if(i>=0) y=i;
                else if(y>r.len-flank || h>r.end-flank) return false;
                else w*=.7;
            }
        } else {
            if(l<r.start||h>r.end || x<0 || y>r.len) return false;
            if(min(l-r.start,r.end-h)<3) w*=.65;
            if(r.clipped>9) w*=.25;
        }
        if(x<0 || y<x || y>r.len || y-x>300) return false;
        if(r.errors>5) w*=.4;
        if(h-l==1 && y-x==1) {
            if(r.q(x)<13) w*=.25;
            else if(r.q(x)<22) w*=.75;
        }
        o={&r,x,y,w};
        return true;
    }
    struct Allele {
        string seq;
        int count=0;
        double weight=0;
        int strand[2]={};
        int good=0;
        void add(const Obs& o) {
            ++count;
            weight+=o.w;
            ++strand[o.read->rev()];
            if(o.w>=.6) ++good;
        }
    };
    static bool better(const Allele &a,const Allele &b) {
        if(a.weight!=b.weight) return a.weight>b.weight;
        return a.seq<b.seq;
    }

    void decide(Region window, vector<Obs>& obs) {
        int l=window.lo,h=window.hi;
        string target=ref.substr(l,h-l);
        // Treat mates as a single fragment. For a disagreement retain
        // stronger evidence, or neither if the two votes have equal weight.
        int count=0;
        for(auto &o:obs) {
            bool drop=false;
            if(!o.read->name.empty()) {
                for(int j=0;j<count;++j) {
                    Obs &u=obs[j];
                    if(u.read->name==o.read->name) {
                        if(o.w>u.w) u=o;
                        else if(o.w==u.w && o.seq()!=u.seq()) u=obs[--count];
                        drop=true;
                        break;
                    }
                }
            }
            if(!drop) obs[count++]=o;
        }
        obs.resize(count);
        vector<Allele> alleles{{target}};
        auto lookup=[&](string_view s)->Allele& {
            for(auto &a:alleles) if(a.seq==s) return a;
            alleles.push_back({string(s)});
            return alleles.back();
        };
        double total=0;
        for(auto &o:obs) {
            lookup(o.seq()).add(o);
            total+=o.w;
        }
        if(alleles.size()==1) return;
        // In longer gap windows pool sparse error sequences with the
        // unique common haplotype of that length, when close enough.
        // Also consider a pure continuation of a tandem repeat.
        if(window.gap && h-l>=6 && alleles.size()<100) {
            int period=0;
            for(int k=1;k<=min(12,(h-l)/2);++k)
                if(target.compare(k,string::npos,target,0,target.size()-k)==0) {period=k;break;}
            for(auto &a:alleles) if(a.seq!=target && a.count==1) {
                Allele *hit=nullptr;
                for(auto &b:alleles) {
                    if(&a==&b || a.seq.size()!=b.seq.size()) continue;
                    if(b.seq!=target && b.count<2) {
                        if(!period || b.count==0 || b.seq.size()<size_t(period) ||
                            b.seq.compare(0,period,target,0,period)!=0 ||
                            b.seq.compare(period,string::npos,b.seq,0,b.seq.size()-period)!=0) continue;
                    }
                    int n=0,limit=1+int(a.seq.size())/28;
                    for(int k=0;k<(int)a.seq.size() && n<=limit;++k) n+=a.seq[k]!=b.seq[k];
                    if(n<=limit) {
                        if(hit) {hit=nullptr;break;}
                        hit=&b;
                    }
                }
                if(hit) {
                    ++hit->count; hit->weight+=.9*a.weight; hit->good+=a.good;
                    for(int j=0;j<2;++j) hit->strand[j]+=a.strand[j];
                    a.weight=0; a.count=0;
                }
            }
        }
        sort(alleles.begin(),alleles.end(),better);
        auto &x=alleles[0],&y=alleles[1];
        double d=x.weight+y.weight;
        bool gap=x.seq.size()!=target.size() || y.seq.size()!=target.size();
        double frac=gap?.16:.155;
        if(d<16) frac=gap?.14:.135;
        int delta=abs(int(x.seq.size())-int(y.seq.size()));
        bool run=target.size()>=12 && target.find_first_not_of(target.front())==string::npos;
        // A one-unit slip is more plausible in a long homopolymer.
        // A length difference of multiple bases is stronger evidence.
        if(run && delta==1) frac=.19;
        if(delta>=3 && !run) frac=.12;
        bool both=y.weight>=d*frac && y.count>=2;
        if(y.seq==target && y.count==1 && y.weight>=.95 && !run &&
            ((delta==0 && x.count<=7) || (delta>=2 && x.count<=9))) both=true;
        if(y.seq!=target) {
            bool distinct=delta>=2 || (delta==1 && x.seq!=target);
            bool weakPair=y.count==2 && (d>(distinct?16:13.5) ||
                y.weight<(distinct?1.6:1.9) || y.weight<.12*obs.size());
            if(weakPair || y.good<2 || y.weight<1.6) both=false;
        }
        bool accept=x.count>=3 && x.weight>=2.4 && x.good>=2 && d>=.55*total;
        if(x.count==2 && both && gap && x.good==2 && y.good>=2 && d>=3.5 && d>=.8*total)
            accept=true;
        if(x.seq==target && !both) accept=false;
        if(x.seq==target && y.weight<.27*d && y.weight<.5*y.count) accept=false;
        if(!gap && both) {
            for(int side=0;side<2;++side) {
                if(y.seq!=target && !y.strand[side] &&
                   x.strand[side]>=4 && (y.weight<y.count*.8 ||
                   (x.strand[side]*5>=x.count*4 && x.count>=8)))
                    accept=false;
            }
        }
        if(accept) emit(l,target,x.seq,both?y.seq:x.seq,obs.size());
    }

    vector<Region> seeds() {
        vector<Region> s;
        for(int p=0;p<t.sz;++p) {
            auto &b=pile[p];
            if(b.dp<3 || ref[p]=='N') continue;
            int a=*max_element(b.alt,b.alt+4);
            if(a>=2 && a>=b.hq*.105) s.push_back({p,p+1,false});
        }
        for(auto &g:t.gaps) {
            if((g.support>=2 || g.del>=3 || g.ins.size()>=3) && g.support>=pile[g.pos].dp*.05)
                s.push_back({g.pos+1,rightEnd(g),true});
        }
        // Opposed clipping peaks can mark an event with no gapped
        // alignment. Anchor extension will test it with the read sequence.
        for(int p=1;p<t.sz-1;++p) {
            if(pile[p].right<3) continue;
            int best=-1,score=0;
            for(int q=max(1,p-50);q<min(t.sz,p+90);++q) {
                int x=pile[q].left;
                if(x>=2 && x*10-abs(p-q)/4>score) best=q,score=x*10-abs(p-q)/4;
            }
            if(best>0) {
                int lo=min(p,best),hi=max(p,best);
                bool covered=false;
                for(auto &r:s)
                    if(r.gap && lo<=r.hi+5 && hi>=r.lo-5) covered=true;
                if(!covered) s.push_back({lo,hi,true,true});
            }
        }
        sort(s.begin(),s.end(),[](auto &a,auto &b){return tie(a.lo,a.hi)<tie(b.lo,b.hi);});
        return s;
    }
    void shortReads() {
        vector<Region> regions;
        for(Region s:seeds()) {
            if(regions.empty() || s.lo>regions.back().hi+5 ||
                (s.lo>regions.back().hi && s.hi-regions.back().lo>85)) regions.push_back(s);
            else {
                auto &r=regions.back();
                r.hi=max(r.hi,s.hi);
                r.gap|=s.gap;
                r.clip|=s.clip;
            }
        }
        vector<Obs> obs;
        for(auto &w:regions) {
            if(w.hi-w.lo>220) continue;
            while(first<reads.size() && reads[first].end<w.lo-40) ++first;
            obs.clear();
            for(size_t k=first;k<reads.size() && reads[k].start<=w.hi+40;++k) {
                auto &r=reads[k];
                if(r.end<w.lo-40) continue;
                Obs o;
                if(span(w,r,o)) obs.push_back(o);
            }
            if(obs.size()>=3) decide(w,obs);
        }
    }
};
