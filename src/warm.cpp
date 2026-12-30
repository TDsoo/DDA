#include "warm.hpp"
#include "backend.hpp"
#include "timer.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

namespace warm {
using Clock=da::ComputeClock;
static constexpr double inf=std::numeric_limits<double>::infinity();
static double ms(Clock::time_point a,Clock::time_point b) {return std::chrono::duration<double,std::milli>(b-a).count();}
static bool close(double a,double b) {return a==b || (std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=2e-10*std::max({1.,std::abs(a),std::abs(b)}));}
struct Pair { int user,rate,n,m,off; double u; };
struct Value {double f=0,left=0,right=0;};
struct Context {
    da::Instance in;
    int I,L,R,P=0;
    std::vector<Pair> pair;
    std::vector<std::vector<int>> incidence;
    std::vector<int> supportCount,minimum,remaining,done,order,fixedOrder,cursor,group;
    std::vector<double> utility,pa,ps,p,beta,h,pi,bestH,bestPi,trialH,trialPi,zeroH,zeroPi,endpointH,endpointPi;
    std::vector<long double> sums;
    std::vector<double> base,move,fixed;
    std::vector<long double> prefix,movePrefix,fixedPrefix;
    std::vector<int> affected,marked,ma,mb;
    std::vector<double> outside;
    da::Allocation greedy;
    double zero=0,pSum=0,constantSum=0,movingSum=0;
    int activeGroup=-1;
    explicit Context(const da::Instance& a):in(a),I(a.users),L(a.channels),R(a.rates),incidence(L) {
        supportCount.assign(I*R,0);minimum.resize(I*R);utility.resize(I*R);
        for(int i=0;i<I;++i)for(int r=0;r<R;++r) {
            int ir=i*R+r;utility[ir]=in.weight[i]*in.rate[r];
            double n=std::ceil(in.demand[i]/in.rate[r]);minimum[ir]=n>L?L+1:int(n);
            for(int l=0;l<L;++l)supportCount[ir]+=in.maxRate[i*L+l]>r;
        }
        int size=0;
        for(int i=0;i<I;++i)for(int r=0;r<R;++r) {
            int ir=i*R+r,m=supportCount[ir];
            if(m>0&&m>=minimum[ir]) {
                int k=int(pair.size());pair.push_back({i,r,minimum[ir],m,size,utility[ir]});size+=m+1;
                for(int l=0;l<L;++l)if(in.maxRate[i*L+l]>r)incidence[l].push_back(k);
            }
        }
        P=int(pair.size());base.resize(size);prefix.resize(size);
        // Space for the worst affected set, reused by every coordinate search.
        move.resize(size);fixed.resize(size);movePrefix.resize(size);fixedPrefix.resize(size);
        ma.resize(P);mb.resize(P);marked.resize(P);affected.reserve(P);outside.resize(I);
        h.resize(P);bestH.resize(P);trialH.resize(P);pi.resize(I);bestPi.resize(I);trialPi.resize(I);
        order.resize(L);fixedOrder.resize(L);cursor.resize(P);group.resize(L);endpointH.resize(P);endpointPi.resize(I);
        pa.resize(L);ps.resize(L);p.resize(L);beta.resize(L);
        remaining.resize(I*R);done.resize(I);greedy.rateByUser.resize(I);greedy.userByChannel.resize(L);
        sums.resize(P);std::fill(beta.begin(),beta.end(),0.);zero=generic(beta,h,pi).f;zeroH=h;zeroPi=pi;
    }
    Value generic(const std::vector<double>& b,std::vector<double>& hh,std::vector<double>& pp) {
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int x,int y){return b[x]<b[y]||(b[x]==b[y]&&x<y);});
        std::fill(pp.begin(),pp.end(),-inf);std::fill(cursor.begin(),cursor.end(),0);
        std::fill(hh.begin(),hh.end(),0.);
        // Global order makes the first n entries precisely the n cheapest supports.
        std::fill(sums.begin(),sums.end(),0.);
        for(int l:order)for(int k:incidence[l]) {
            const auto& q=pair[k];int rank=cursor[k]++;
            if(rank<q.n||b[l]<q.u)sums[k]+=static_cast<long double>(q.u)-b[l];
        }
        for(int k=0;k<P;++k){hh[k]=double(sums[k]);pp[pair[k].user]=std::max(pp[pair[k].user],hh[k]);}
        long double total=0.;for(double x:b)total+=x;
        for(int i=0;i<I;++i){if(!std::isfinite(pp[i])){if(in.demand[i]>0)throw std::runtime_error("No feasible rate");pp[i]=0.;}total+=pp[i];}
        return {double(total),0,0};
    }
    void runGreedy() {
        remaining=supportCount;std::fill(done.begin(),done.end(),0);
        std::fill(greedy.rateByUser.begin(),greedy.rateByUser.end(),-1);
        std::fill(greedy.userByChannel.begin(),greedy.userByChannel.end(),-1);
        greedy.objective=0;greedy.feasible=false;
        int pending=0;for(double d:in.demand)pending+=d>0;
        auto assign=[&](int i,int r,int l){greedy.userByChannel[l]=i;greedy.objective+=utility[i*R+r];
            // All supported rates, including individually infeasible MRR rates,
            // are updated to preserve the original greedy's exact selection policy.
            for(int k:incidence[l])--remaining[pair[k].user*R+pair[k].rate];};
        while(pending>0) {
            int bi=-1,br=-1,bn=L+1;double bu=-1.;
            for(int i=0;i<I;++i)if(in.demand[i]>0&&!done[i]) {
                bool found=false;for(int r=0;r<R;++r){int ir=i*R+r;
                    if(minimum[ir]>remaining[ir])continue;found=true;
                    if(minimum[ir]<bn||(minimum[ir]==bn&&utility[ir]>bu)){bi=i;br=r;bn=minimum[ir];bu=utility[ir];}}
                if(!found)return;
            }
            if(bi<0)return;greedy.rateByUser[bi]=br;int need=bn;
            for(int l=0;l<L&&need>0;++l)if(greedy.userByChannel[l]<0&&in.maxRate[bi*L+l]>br){assign(bi,br,l);--need;}
            done[bi]=1;--pending;
        }
        for(;;){int bi=-1,br=-1;double bs=0.;
            for(int i=0;i<I;++i){int first=greedy.rateByUser[i],last=first<0?R:first+1;if(first<0)first=0;
                for(int r=first;r<last;++r){double s=utility[i*R+r]*remaining[i*R+r];if(s>bs){bs=s;bi=i;br=r;}}}
            if(bi<0)break;greedy.rateByUser[bi]=br;
            for(int l=0;l<L;++l)if(greedy.userByChannel[l]<0&&in.maxRate[bi*L+l]>br)assign(bi,br,l);
        }
        greedy.feasible=true;
    }
    void prepareRay() {
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int x,int y){return p[x]<p[y]||(p[x]==p[y]&&x<y);});
        std::fill(cursor.begin(),cursor.end(),0);for(const auto&q:pair)prefix[q.off]=0.;
        for(int l:order)for(int k:incidence[l]){const auto&q=pair[k];int j=cursor[k]++;base[q.off+j]=p[l];prefix[q.off+j+1]=prefix[q.off+j]+p[l];}
        pSum=0;for(double x:p)pSum+=x;
    }
    int threshold(const std::vector<double>& b,int off,int n,double factor,double u,bool strict=false) const {
        int lo=0,hi=n;while(lo<hi){int md=lo+(hi-lo)/2;double x=factor*b[off+md];
            if(strict?x<u:x<=u)lo=md+1;else hi=md;}return lo;
    }
    Value ray(double t) {
        std::fill(trialPi.begin(),trialPi.end(),-inf);
        for(int k=0;k<P;++k){const auto&q=pair[k];int take=std::max(q.n,threshold(base,q.off,q.m,t,q.u));
            long double v=static_cast<long double>(take)*q.u-static_cast<long double>(t)*prefix[q.off+take];
            trialH[k]=q.n==0?std::max(0.,double(v)):double(v);trialPi[q.user]=std::max(trialPi[q.user],trialH[k]);}
        long double total=static_cast<long double>(t)*pSum;
        for(int i=0;i<I;++i){if(trialPi[i]==-inf)trialPi[i]=0.;total+=trialPi[i];}
        auto v=slopes(t,trialH,trialPi);v.f=double(total);return v;
    }
    Value slopes(double t,const std::vector<double>&hh,const std::vector<double>&pp) {
        long double left=pSum,right=pSum;
        // Near ties are included conservatively in the slope interval. We always
        // retain the best evaluated objective; slopes never certify global DA optimality.
        std::fill(outside.begin(),outside.end(),inf);std::fill(pi.begin(),pi.end(),-inf);
        for(int k=0;k<P;++k){const auto&q=pair[k];double tol=32*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(pp[q.user]));
            if(pp[q.user]-hh[k]>tol)continue;
            int kl=std::max(q.n,threshold(base,q.off,q.m,t,q.u));int kr=std::max(q.n,threshold(base,q.off,q.m,t,q.u,true));
            outside[q.user]=std::min(outside[q.user],-double(prefix[q.off+kl]));pi[q.user]=std::max(pi[q.user],-double(prefix[q.off+kr]));}
        for(int i=0;i<I;++i){if(outside[i]!=inf)left+=outside[i];if(pi[i]!=-inf)right+=pi[i];}
        return {0.,double(left),double(right)};
    }
    void prepareCoordinate(int g) {
        activeGroup=g;std::fill(marked.begin(),marked.end(),0);affected.clear();
        for(int l=0;l<L;++l)if(group[l]==g)for(int k:incidence[l])if(!marked[k]){marked[k]=1;affected.push_back(k);}
        std::fill(outside.begin(),outside.end(),-inf);
        for(int k=0;k<P;++k)if(!marked[k])outside[pair[k].user]=std::max(outside[pair[k].user],bestH[k]);
        for(int k:affected){ma[k]=mb[k]=0;movePrefix[pair[k].off]=fixedPrefix[pair[k].off]=0.;}
        // Moving lists use the common base ordering, which never changes.
        for(int l:order)if(group[l]==g)for(int k:incidence[l]){const auto&q=pair[k];int j=ma[k]++;move[q.off+j]=p[l];movePrefix[q.off+j+1]=movePrefix[q.off+j]+p[l];}
        // A single global sort also supplies every fixed complement's order.
        std::iota(fixedOrder.begin(),fixedOrder.end(),0);
        std::sort(fixedOrder.begin(),fixedOrder.end(),[&](int x,int y){return beta[x]<beta[y]||(beta[x]==beta[y]&&x<y);});
        for(int l:fixedOrder)if(group[l]!=g)for(int k:incidence[l])if(marked[k]){const auto&q=pair[k];int j=mb[k]++;fixed[q.off+j]=beta[l];fixedPrefix[q.off+j+1]=fixedPrefix[q.off+j]+beta[l];}
        long double a=0,b=0;for(int l=0;l<L;++l)if(group[l]==g)b+=p[l];else a+=beta[l];constantSum=double(a);movingSum=double(b);
    }
    double coordinate(double t) {
        trialPi=outside;trialH=bestH;
        for(int k:affected){const auto&q=pair[k];int a=threshold(move,q.off,ma[k],t,q.u),b=threshold(fixed,q.off,mb[k],1.,q.u);
            int count=a+b;long double sum=0.;
            if(count>=q.n)sum=static_cast<long double>(t)*movePrefix[q.off+a]+fixedPrefix[q.off+b];
            else {count=q.n;int lo=std::max(0,count-mb[k]),hi=std::min(count,ma[k]);
                for(;;){a=lo+(hi-lo)/2;b=count-a;
                    if(a>0&&b<mb[k]&&t*move[q.off+a-1]>fixed[q.off+b])hi=a-1;
                    else if(b>0&&a<ma[k]&&fixed[q.off+b-1]>t*move[q.off+a])lo=a+1;
                    else break;
                    if(lo>hi)throw std::logic_error("Two-list partition failed");
                }
                sum=static_cast<long double>(t)*movePrefix[q.off+a]+fixedPrefix[q.off+b];
            }
            long double v=static_cast<long double>(count)*q.u-sum;
            trialH[k]=q.n==0?std::max(0.,double(v)):double(v);trialPi[q.user]=std::max(trialPi[q.user],trialH[k]);
        }
        long double total=constantSum+static_cast<long double>(t)*movingSum;
        for(int i=0;i<I;++i){if(trialPi[i]==-inf)trialPi[i]=0.;total+=trialPi[i];}return double(total);
    }
};
Context* create(const da::Instance& in){return new Context(in);}
void destroy(Context*c){delete c;}
const da::Allocation& greedyAllocation(const Context*c){return c->greedy;}
da::DualResult initialDual(const Context*c){
    da::DualResult out;out.beta=c->beta;out.pi=c->bestPi;
    out.rateValue.assign(c->I*c->R,-inf);
    for(int k=0;k<c->P;++k){const auto&q=c->pair[k];out.rateValue[q.user*c->R+q.rate]=c->bestH[k];}
    long double value=0;for(double b:out.beta)value+=b;for(double p:out.pi)value+=p;
    out.objective=double(value);return out;
}
const da::Allocation& greedyOnly(Context*c){c->runGreedy();return c->greedy;}
static const std::vector<double>& initializeImpl(Context*c,const Config& cfg,Metrics& m,const da::Allocation* supplied) {
    m=Metrics{};m.zeroObjective=c->zero;m.initialObjective=c->zero;
    std::fill(c->beta.begin(),c->beta.end(),0.);
    if(!cfg.enabled)return c->beta;
    auto t=Clock::now();
    if(!supplied)c->runGreedy();else if(supplied!=&c->greedy)c->greedy=*supplied;
    auto now=Clock::now();m.greedyMs=ms(t,now);
    m.greedyFeasible=c->greedy.feasible;m.greedyObjective=c->greedy.objective;t=now;
    std::fill(c->pa.begin(),c->pa.end(),0.);std::fill(c->ps.begin(),c->ps.end(),0.);
    std::fill(c->group.begin(),c->group.end(),-1);
    for(int i=0;i<c->I;++i){bool served=false;for(int l=0;l<c->L;++l)served|=c->greedy.userByChannel[l]==i;if(!served)continue;++m.served;
        int r=c->greedy.rateByUser[i];double u=c->utility[i*c->R+r];
        for(int l=0;l<c->L;++l){if(c->greedy.userByChannel[l]==i){c->pa[l]=u;c->group[l]=i;}if(c->in.maxRate[i*c->L+l]>r)c->ps[l]=std::max(c->ps[l],u);}}
    double best=c->zero,endpoint=inf;int which=-1;c->bestH=c->zeroH;c->bestPi=c->zeroPi;
    for(int v=0;v<2;++v){const auto& p=v?c->ps:c->pa;if(v&&c->ps==c->pa)continue;
        if(std::none_of(p.begin(),p.end(),[](double x){return x>0;}))continue;
        double f=c->generic(p,c->h,c->pi).f;++m.evaluations;
        if(f<endpoint){endpoint=f;which=v;c->endpointH=c->h;c->endpointPi=c->pi;}
        if(f<best){best=f;c->beta=p;c->bestH=c->h;c->bestPi=c->pi;}}
    m.priceMs=ms(t,Clock::now());
    if(which<0||cfg.commonEvaluations==0){m.initialObjective=best;return c->beta;}
    c->p=which?c->ps:c->pa;
    // Scalar search includes both known endpoints. Never discard beta=0.
    double bestTheta=endpoint< c->zero?1.:0.;
    t=Clock::now();c->prepareRay();m.commonPreparationMs=ms(t,Clock::now());
    t=Clock::now();double lo=0.,hi=1.;
    // Endpoint objective/H are cached already. Check its left slope without
    // recomputing F(1); convexity can avoid every interior trial.
    const bool endpointOptimal=c->slopes(1.,c->endpointH,c->endpointPi).left<=0.;
    for(int j=0;!endpointOptimal&&j<cfg.commonEvaluations;++j){double theta=(lo+hi)*.5;Value v=c->ray(theta);++m.evaluations;++m.commonTrials;
        if(v.f<best){best=v.f;bestTheta=theta;c->bestH=c->trialH;c->bestPi=c->trialPi;}
        if(v.left<=0.&&v.right>=0.)break;if(v.right<0.)lo=theta;else hi=theta;}
    for(int l=0;l<c->L;++l)c->beta[l]=bestTheta*c->p[l];
    m.commonSearchMs=ms(t,Clock::now());m.theta=bestTheta;
    if(cfg.coordinateEvaluations>0){std::vector<double> factors(c->I,bestTheta);
        for(int g=0;g<c->I;++g){if(std::none_of(c->group.begin(),c->group.end(),[&](int x){return x==g;}))continue;
            t=Clock::now();c->prepareCoordinate(g);m.coordinatePreparationMs+=ms(t,Clock::now());t=Clock::now();
            double factor=factors[g],f0=best;int used=0;std::vector<double> xs{factor},ys{best};
            auto evaluate=[&](double x){for(std::size_t j=0;j<xs.size();++j)if(xs[j]==x)return ys[j];
                double f=c->coordinate(x);++used;++m.coordinateTrials;++m.evaluations;xs.push_back(x);ys.push_back(f);
                if(f<best){best=f;factor=x;c->h=c->trialH;c->pi=c->trialPi;}return f;};
            c->h=c->bestH;c->pi=c->bestPi;
            if(used<cfg.coordinateEvaluations)evaluate(0.);if(used<cfg.coordinateEvaluations)evaluate(1.);
            double a=0.,b=1.,gold=.6180339887498948482,x1=b-gold*(b-a),x2=a+gold*(b-a),y1=inf,y2=inf;
            if(used<cfg.coordinateEvaluations)y1=evaluate(x1);if(used<cfg.coordinateEvaluations)y2=evaluate(x2);
            while(used<cfg.coordinateEvaluations){if(y1<=y2){b=x2;x2=x1;y2=y1;x1=b-gold*(b-a);y1=evaluate(x1);}else{a=x1;x1=x2;y1=y2;x2=a+gold*(b-a);y2=evaluate(x2);}}
            if(best<f0){for(int l=0;l<c->L;++l)if(c->group[l]==g)c->beta[l]=factor*c->p[l];c->bestH=c->h;c->bestPi=c->pi;factors[g]=factor;}
            m.coordinateSearchMs+=ms(t,Clock::now());
        }
    }
    m.initialObjective=best;return c->beta;
}
const std::vector<double>& initialize(Context*c,const Config& cfg,Metrics&m){return initializeImpl(c,cfg,m,nullptr);}
const std::vector<double>& initializeFromAllocation(Context*c,const Config&cfg,Metrics&m,const da::Allocation&a){return initializeImpl(c,cfg,m,&a);}
}
