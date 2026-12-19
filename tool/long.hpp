#pragma once
#include "runs.hpp"

// Long molecules can link otherwise ambiguous alleles to well-supported
// heterozygotes elsewhere in the same tile. The phase is local to each
// decision and is deliberately not written to the VCF.
struct LongReads : Local {
    bool ont;
    Runs runs;
    struct Match { int start,end,q; };
    struct Tag { int read, sign; };
    struct Marker { int site; vector<Tag> labels; };
    struct Sample {
        int id,x,y;
        int phase=0;
    };
    vector<vector<Match>> tracks;
    vector<vector<int>> bins;
    vector<Marker> markers;
    vector<int> snps,slot;
    vector<Sample> observations;
    vector<bool> masked;
    explicit LongReads(Tile &tile):Local(tile),ont(t.tech==ONT),runs(t),
        tracks(reads.size()),bins((t.sz+255)/256),slot(reads.size(),-1),masked(t.sz) {
        for(int id=0;id<(int)reads.size();++id) {
            auto &r=reads[id];
            int p=r.start,q=0;
            auto &v=tracks[id];
            v.reserve(r.ops.n/2+1);
            for(u32 c:r.ops) {
                int n=c>>4,op=c&15;
                if(op==0 || op==7 || op==8) {
                    if(p+n>0 && p<t.sz) v.push_back({p,p+n,q});
                    p+=n;q+=n;
                } else if(op==1 || op==4) q+=n;
                else if(op==2 || op==3) p+=n;
            }
            if(v.empty()) continue;
            for(int k=max(0,r.start)/256;k<=(min(t.sz,r.end)-1)/256;++k) bins[k].push_back(id);
        }
    }
    // CIGAR projections using an index of query-consuming match spans.
    int aligned(int id,int site) const {
        auto &v=tracks[id];
        auto it=lower_bound(v.begin(),v.end(),site,
            [](const Match &m,int x){return m.end<=x;});
        if(it==v.end() || site<it->start) return -1;
        return it->q+site-it->start;
    }
    void discover() {
        for(int p=0;p<t.sz;++p) {
            auto &b=pile[p];
            if(b.hq<3 || ref[p]=='N') continue;
            int a=0,others=0;
            for(int c=0;c<4;++c) {
                if(b.alt[c]>b.alt[a]) a=c;
                others+=b.alt[c];
            }
            int n=b.alt[a],m=b.hq-others;
            if(n<2 || n<b.hq*(ont?.13:.09) || n<b.dp*(ont?.055:.045)) continue;
            snps.push_back(p);
            if(n<3 || m<3 || min(n,m)<.22*b.hq || n+m<.86*b.hq ||
                min(n,m)<(ont?.14:.18)*b.dp) continue;
            Marker mark{p,{}};
            int strands[2][2]={};
            for(int id:bins[p>>8]) {
                int j=aligned(id,p);
                const Read &r=reads[id];
                if(j<0 || r.q(j)<(ont?10:12) || r.mq<20) continue;
                char base=r.seq[j];
                if(base!=ref[p] && base!=bases[a]) continue;
                bool alt=base!=ref[p];
                mark.labels.push_back({id,alt?1:-1});
                ++strands[alt][r.rev()];
            }
            int a0=strands[0][0],a1=strands[0][1],b0=strands[1][0],b1=strands[1][1];
            int x=a0+a1,y=b0+b1;
            if(min(x,y)<3 || min(x,y)<.21*(x+y)) continue;
            if(ont && (min(b0,b1)==0 || (x>=7 && min(a0,a1)==0))) continue;
            if(!markers.empty() && p-markers.back().site<8) continue;
            markers.push_back(move(mark));
        }
    }

    void phase(int lo,int hi) {
        auto &obs=observations;
        if(markers.empty() || obs.size()<5) return;
        for(int i=0;i<(int)obs.size();++i) slot[obs[i].id]=i;
        int middle=lower_bound(markers.begin(),markers.end(),lo,
            [](const Marker &m,int p){return m.site<p;})-markers.begin();
        int pivot=-1;
        double strength=0;
        vector<int> chosen;
        // Choose the nearby SNP splitting the largest balanced subset.
        for(int k=max(0,middle-22);k<min((int)markers.size(),middle+22);++k) {
            auto &m=markers[k];
            int distance=max(lo-m.site,m.site-hi);
            if(distance<16 || distance>50000) continue;
            int n=0,r=0;
            for(auto z:m.labels) if(slot[z.read]>=0) {
                if(z.sign>0) ++n; else ++r;
            }
            if(min(n,r)<2) continue;
            chosen.push_back(k);
            double weight=(n+r+min(n,r))/(1+distance/40000.);
            if(weight>strength) strength=weight,pivot=k;
        }
        if(pivot>=0) {
            vector<int> votes(obs.size());
            for(auto z:markers[pivot].labels)
                if(slot[z.read]>=0) votes[slot[z.read]]=z.sign;
            // Propagate orientation only across consistent overlaps.
            stable_sort(chosen.begin(),chosen.end(),[&](int a,int b) {
                return abs(a-pivot)<abs(b-pivot);
            });
            for(int k:chosen) if(k!=pivot) {
                int sum=0,n=0;
                for(auto z:markers[k].labels) {
                    int i=slot[z.read];
                    if(i<0 || !votes[i]) continue;
                    sum+=(votes[i]>0?1:-1)*z.sign;
                    ++n;
                }
                if(n<3 || abs(sum)<.68*n) continue;
                for(auto z:markers[k].labels) {
                    int i=slot[z.read];
                    if(i>=0) votes[i]+=(sum>0?1:-1)*z.sign;
                }
            }
            for(int j=0;j<(int)obs.size();++j) obs[j].phase=(votes[j]>0)-(votes[j]<0);
        }
        for(auto &o:obs) slot[o.id]=-1;
    }

    struct Evidence {
        int allele=0,n=0,rev=0,pos=0,neg=0,good=0;
        double w=0,quality=0;
        void add(const Read& r,const Sample &s,double weight,int q) {
            ++n;
            rev+=r.rev();
            pos+=s.phase>0;
            neg+=s.phase<0;
            good+=weight>=.6;
            w+=weight;
            quality+=q;
        }
        int strands() const {return min(rev,n-rev);}
        int linked() const {return pos+neg;}
    };
    static bool stronger(const Evidence &a,const Evidence &b) {
        return a.w==b.w ? a.allele<b.allele : a.w>b.w;
    }
    // Choose between a dominant allele, a pair, or no reliable decision.
    int choose(Evidence x,Evidence y,int target,double total,bool gap) const {
        double d=x.w+y.w;
        if(x.n<2 || x.good<2 || d<2.4 || d<total*(ont?.51:.64)) return 0;
        int linked=x.linked()+y.linked();
        int agree=max(x.pos+y.neg,x.neg+y.pos);
        int split=min(x.pos+y.pos,x.neg+y.neg);
        bool coupled=min(x.linked(),y.linked())>=2 && linked>=6 && split>=2 &&
                     agree>=.84*linked && agree>=linked/2+3;
        bool discord=linked>=10 && linked>=.5*(x.n+y.n) && split>=3 && agree<.7*linked;
        double minor=y.w/max(.1,d);
        double low=ont?(gap?.285:.225):(gap?.155:.145);
        if(ont && gap && abs(x.allele-y.allele)>=2) low=.19;
        if(coupled) low=ont?.13:.085;
        if(discord) low=ont?.42:.29;
        bool both=y.n>=2 && y.good>=2 && minor>=low;
        if(y.n>0 && y.allele!=target && !coupled) {
            if(y.n<3 && (ont || d>=12)) both=false;
            if(ont && y.strands()==0 && y.n>=3 && x.strands()>=2) both=false;
            if(ont && y.good*2<y.n) both=false;
            if(ont && !gap && y.quality/y.n+7<x.quality/x.n && minor<.36) both=false;
            if(!ont && y.strands()==0 && x.n>=10) {
                int opposite=y.rev?x.n-x.rev:x.rev;
                if((opposite>=3 && minor<.21) || opposite>=x.n*.75) both=false;
            }
        }
        if(x.allele==target && !both) return 0;
        if(x.allele!=target) {
            if(x.n<3 && !coupled) return 0;
            if(ont && !coupled) {
                if(x.strands()==0 && y.strands()>=2) return 0;
                if(x.good*2<x.n || (x.n<5 && x.strands()==0)) return 0;
                if(!both && x.w<total*.51) return 0;
            }
        }
        if(ont && both && discord && x.n+y.n<.8*observations.size()) return 0;
        return both?2:1;
    }
    double qualWeight(int q) const {
        if(ont) return q<5?.15:q<8?.4:q<11?.7:q<14?.9:1.;
        return q<5?.20:q<10?.55:q<15?.85:1.;
    }
    void snp(int p) {
        if(p<t.L || p>=t.R || masked[p]) return;
        observations.clear();
        for(int id:bins[p>>8]) {
            int j=aligned(id,p);
            if(j>=0 && reads[id].seq[j]!='N') observations.push_back({id,j,j+1});
        }
        if(observations.size()<3) return;
        phase(p,p+1);
        array<Evidence,4> ev{};
        for(int k=0;k<4;++k) ev[k].allele=k;
        double total=0;
        for(auto &o:observations) {
            auto &r=reads[o.id];
            int c=code(r.seq[o.x]),q=r.q(o.x);
            double w=qualWeight(q)*min(1.,(r.mq+5.)/30.);
            ev[c].add(r,o,w,q);
            total+=w;
        }
        sort(ev.begin(),ev.end(),stronger);
        int copies=choose(ev[0],ev[1],code(ref[p]),total,false);
        if(!copies) return;
        auto &alt=ev[ev[0].allele==code(ref[p])];
        if(ont && (alt.n<.105*pile[p].dp || alt.w<.10*pile[p].dp)) return;
        if(alt.w<.12*pile[p].dp && alt.good<.12*pile[p].dp) return;
        emit(p,ref.substr(p,1),string(1,bases[ev[0].allele]),
             string(1,bases[ev[copies-1].allele]),observations.size());
    }
    vector<Region> windows() const {
        vector<Region> v;
        for(size_t i=0,j;i<t.gaps.size();i=j) {
            int p=t.gaps[i].pos+1;
            int support=0,top=0,hi=p;
            for(j=i;j<t.gaps.size() && t.gaps[j].pos==p-1;++j) {
                auto &g=t.gaps[j];
                top=max(top,g.support);
                support+=g.support;
            }
            if(p<t.L-350 || p>=t.R+350) continue;
            int d=pile[p-1].dp;
            if(support<2 || support<(ont?.135:.075)*d || (top<2 && support<d*.24)) continue;
            for(size_t k=i;k<j;++k) {
                auto &g=t.gaps[k];
                if(g.support>=top*.28 && (g.support==top || g.support>=2))
                    hi=max(hi,rightEnd(g));
            }
            int lo=p;
            if(!ont || support>=.26*d) {
                // Include adjacent substitutions that could have changed
                // the alignment of either end of a gap.
                for(auto it=lower_bound(snps.begin(),snps.end(),p-2);
                    it!=snps.end() && *it<=hi+1 && *it<p+255;++it) {
                    auto &b=pile[*it];
                    if(*max_element(b.alt,b.alt+4)<.24*b.hq) continue;
                    lo=min(lo,*it);hi=max(hi,*it+1);
                }
            }
            if(!v.empty() && (lo<v.back().hi || lo==v.back().lo)) {
                v.back().lo=min(lo,v.back().lo);
                v.back().hi=max(hi,v.back().hi);
            } else v.push_back({lo,hi,true});
        }
        return v;
    }
    // If both boundaries enclose a simple mononucleotide tract, estimate
    // its length pair directly. Leave interrupted runs to sequence voting.
    bool homopolymer(int l,int h) {
        if(h-l<2 || h-l>100) return false;
        char c=ref[l];
        for(int p=l+1;p<h;++p) if(ref[p]!=c) return false;
        vector<Runs::Measurement> measurements;
        int altered=0;
        for(auto &o:observations) {
            auto &r=reads[o.id];
            if(r.seq.substr(o.x,o.y-o.x).find_first_not_of(c)==string::npos) {
                measurements.push_back({o.y-o.x,code(c)^(r.rev()?2:0),o.phase});
                altered+=o.y-o.x!=h-l;
            }
        }
        int noisy=observations.size()-measurements.size();
        if(noisy>.22*observations.size() && noisy>=altered) return false;
        auto [a,b]=runs.infer(l,h-l,measurements);
        if(a!=h-l || b!=h-l) {
            emit(l,ref.substr(l,h-l),string(a,c),string(b,c),measurements.size());
            fill(masked.begin()+l,masked.begin()+h,true);
        }
        return true;
    }

    // Build a consensus within a selected length class. Quality-weighted
    // column votes repair isolated mismatches in otherwise agreeing reads.
    string consensus(int length,string_view target) const {
        vector<array<double,4>> votes(length);
        for(auto &o:observations) if(o.y-o.x==length) {
            auto &r=reads[o.id];
            for(int i=0;i<length;++i) {
                int j=o.x+i;
                if(r.seq[j]!='N') votes[i][code(r.seq[j])]+=qualWeight(r.q(j));
            }
        }
        string s(length,'N');
        for(int i=0;i<length;++i) {
            auto &v=votes[i];
            int best=max_element(v.begin(),v.end())-v.begin();
            double total=accumulate(v.begin(),v.end(),0.);
            if(v[best]<total*.44 || v[best]<.75) return "?";
            s[i]=bases[best];
            if(length==int(target.size()) && v[code(target[i])]>=v[best]*.8) s[i]=target[i];
        }
        return s;
    }

    void gap(int l,int h) {
        if(l<1 || h>=t.sz || h-l>240 || string_view(ref).substr(l,h-l).find('N')!=string::npos) return;
        observations.clear();
        for(int id:bins[l>>8]) {
            auto &r=reads[id];
            if(r.start>l-3 || r.end<h+3) continue;
            int x=aligned(id,l-1),y=aligned(id,h);
            if(x<0 || y<x+1 || y-x>320) continue;
            observations.push_back({id,x+1,y});
        }
        if(observations.size()<3) return;
        phase(l,h);
        if(homopolymer(l,h)) return;
        int target=h-l;
        vector<Evidence> ev(1);
        ev[0].allele=target;
        double total=0;
        for(auto &o:observations) {
            auto &r=reads[o.id];
            int n=o.y-o.x;
            int k=0;
            while(k<(int)ev.size() && ev[k].allele!=n) ++k;
            if(k==(int)ev.size()) ev.push_back({n});
            double w=min(1.,(r.mq+5.)/30.);
            if(r.seq[o.x-1]!=ref[l-1]) w*=.8;
            if(r.seq[o.y]!=ref[h]) w*=.8;
            if(n>0 && target==0 && n<4) {
                int q=0;
                for(int i=o.x;i<o.y;++i) q+=r.q(i);
                w*=.45+.55*qualWeight(q/n);
            }
            ev[k].add(r,o,w,0);
            total+=w;
        }
        if(ev.size()==1) return;
        sort(ev.begin(),ev.end(),stronger);
        int copies=choose(ev[0],ev[1],target,total,true);
        if(!copies) return;
        string s=ref.substr(l,target);
        string a=consensus(ev[0].allele,s);
        string b=copies==2?consensus(ev[1].allele,s):a;
        if(a=="?" || b=="?") return;
        emit(l,s,a,b,observations.size());
        fill(masked.begin()+l,masked.begin()+h,true);
    }

    void run() {
        discover();
        for(auto w:windows()) gap(w.lo,w.hi);
        for(int p:snps) snp(p);
    }
};
