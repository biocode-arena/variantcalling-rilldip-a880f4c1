#pragma once
// Empirical repeat length channel for long reads. Counts are local to a
// reference tile. Reverse reads contribute to the complementary base.
struct Runs {
    static constexpr int N=16, K=6;
    struct Hist {
        double total=0, q[K*2+1]={};
        void add(int delta,double count) {
            if(abs(delta)<=K) q[K+delta]+=count;
        }
    };
    static constexpr int F=4;
    static int fold(int p) { return (p>>8)%F; }
    double prob[F][N+1][4][K*2+1]={};
    bool ont;

    // Use disjoint sites to estimate the background for a given locus.
    // Longer runs are sparse. Pool adjacent lengths and shrink their
    // error rates toward the shorter, better observed part of the curve.
    struct Background {
        Hist raw[N+1][4], pooled[N+1];
    };
    void calibrate(int f,const Background &bg) {
        const auto &pool=bg.pooled;
        // Estimate a typical error fraction at length four using the
        // more frequent short tracts in this background sample.
        double changes=ont?3.:.5,trials=100;
        for(int n=3;n<=5;++n) {
            changes+=max(0.,pool[n].total-pool[n].q[K]);
            trials+=pool[n].total*pow(1.55,n-4);
        }
        double rate=clamp(changes/trials,.0006,.3);
        for(int n=1;n<=N;++n) for(int c=0;c<4;++c) {
            double total=0;
            auto &out=prob[f][n][c];
            const auto &v=bg.raw[n][c];
            double noise=min(ont?.67:.22,rate*pow(1.55,n-4));
            if(n>=7) {
                double previous=0;
                for(int b=0;b<4;++b) previous+=1-prob[f][n-1][b][K];
                noise=.5*noise+.5*min({.78,noise*1.75,.25*previous*(n<11?1.52:1.18)});
            }
            for(int d=-K;d<=K;++d) {
                double prior=d==0?1-noise:.37*noise*pow(.26,abs(d)-1);
                double p=prior*(n<7?65:180);
                for(int j=max(1,n-2);j<=min(N,n+1);++j) {
                    auto &u=pool[j];
                    double wt=(j==n?150.:45./abs(n-j))*min(1.,u.total/350.);
                    if(u.total>0) p+=wt*u.q[K+d]/u.total;
                }
                out[K+d]=v.q[K+d]+p;
                total+=out[K+d];
            }
            for(double &x:out) x/=total;
        }
    }

    explicit Runs(Tile &t):ont(t.tech==ONT) {
        Background bg[F]{};
        const string &s=t.ref;
        size_t idx=0;
        for(int p=1,h;p<t.sz;p=h) {
            h=p+1;
            while(h<t.sz && s[h]==s[p]) ++h;
            int n=h-p;
            if(n>N || s[p]=='N' || t.pile[p-1].dp<5) continue;
            while(idx<t.gaps.size() && t.gaps[idx].pos<p-1) ++idx;
            int rev=t.pile[p-1].rev,fwd=t.pile[p-1].dp-rev;
            int c=code(s[p]),errors=0;
            Hist a,b;
            for(size_t k=idx;k<t.gaps.size() && t.gaps[k].pos==p-1;++k) {
                auto &g=t.gaps[k];
                int delta=int(g.ins.size())-g.del;
                if(g.del>n || g.ins.find_first_not_of(s[p])!=string::npos || abs(delta)>K) continue;
                a.add(delta,g.support-g.reverse);
                b.add(delta,g.reverse);
                errors+=g.support;
            }
            // Limit influence of likely true polymorphisms on the
            // background. Long noisy runs allow more off-length reads.
            double limit=ont ? min(.96,.40+n*.045) : min(.65,.27+.022*n);
            if(errors>limit*(rev+fwd)) continue;
            double peak=0;
            for(int k=0;k<=K*2;++k) peak=max(peak,a.q[k]+b.q[k]);
            if(peak>(ont?.56:.35)*(rev+fwd)) continue;
            auto update=[&](Hist &hist,int dp,int base) {
                hist.total=dp;
                hist.add(0,max(0.,dp-accumulate(hist.q,hist.q+2*K+1,0.)));
                for(int f=0;f<F;++f) if(f!=fold(p))
                  for(Hist *x:{&bg[f].raw[n][base],&bg[f].pooled[n]}) {
                    x->total+=dp;
                    for(int i=0;i<=2*K;++i) x->q[i]+=hist.q[i];
                }
            };
            update(a,fwd,c);
            update(b,rev,c^2);
        }
        for(int f=0;f<F;++f) calibrate(f,bg[f]);
    }
    double likelihood(int f,int n,int obs,int c) const {
        if(n==0) return obs==0?.98:.01*pow(.12,obs-1);
        int delta=obs-n;
        const auto &row=prob[f][min(N,n)][c];
        double v=row[clamp(delta,-K,K)+K];
        if(abs(delta)>K) v*=pow(.25,abs(delta)-K);
        return max(1e-7,v);
    }

    struct Measurement { int len,base,phase; };
    // Compare oriented diploid pairs. Phase +/-1 indicates the group
    // inferred from flanking heterozygotes. Zero marginalizes over both.
    pair<int,int> infer(int site,int r,const vector<Measurement>& obs) const {
        int depth=obs.size(),f=fold(site);
        if(depth<3) return {r,r};
        map<int,int> count;
        int phased=0;
        for(auto &z:obs) {
            ++count[z.len];
            phased+=z.phase!=0;
        }
        vector<int> states{r};
        for(auto [n,k]:count) if(n!=r && k>=(depth>=14?3:2) && n<=150 && k>=depth*.055) states.push_back(n);
        if(states.size()==1) return {r,r};
        if(states.size()>8) {
            stable_sort(states.begin()+1,states.end(),[&](int a,int b){return count[a]>count[b];});
            states.resize(8);
        }
        vector<double> background,alt;
        for(auto &z:obs) background.push_back(likelihood(f,r,z.len,z.base));
        for(int n:states) for(auto &z:obs) alt.push_back(likelihood(f,n,z.len,z.base));
        double best=0;
        pair<int,int> result{r,r};
        for(size_t i=0;i<states.size();++i) for(size_t j=0;j<states.size();++j) {
            int a=states[i],b=states[j];
            if((!i&&!j) || (!phased && j<i)) continue;
            double score=0;
            int strand[2]={}, concord=0,discord=0;
            for(int k=0;k<depth;++k) {
                auto &z=obs[k];
                double w=.5+.46*z.phase;
                double v=w*alt[i*depth+k]+(1-w)*alt[j*depth+k];
                score+=log(v/background[k]);
                if(z.len!=r && (z.len==a || z.len==b)) ++strand[z.base>>1];
                if(z.phase && a!=b) {
                    concord+=(z.len==(z.phase>0?a:b));
                    discord+=(z.len==(z.phase>0?b:a));
                }
            }
            // Discount very deep evidence for systematic run errors.
            double limit=ont?(concord>=discord+5?52.:30.):65.;
            score*=min(1.,limit/depth);
            double prior=clamp(10.0-.86*r,2.25,9.5);
            if(ont && r>=5) prior+=.7;
            if(!ont && r<=5) prior+=.6;
            if(a!=r && b!=r && a!=b) prior+=max(1.5,prior*.65);
            if(a==b) prior+=.6;
            if(a!=b && phased>=6 && concord>=discord+4) prior-=1;
            if(ont && depth>=12 && min(strand[0],strand[1])==0) prior+=4;
            if(score-prior>best) {
                best=score-prior;
                result={a,b};
            }
        }
        return result;
    }
};
