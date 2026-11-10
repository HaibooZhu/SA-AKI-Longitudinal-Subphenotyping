#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace Rcpp;

// Small positive-definite matrices; independent of mixAK's density-domain floor.
double chol_lower(std::vector<double>& a, int d) {
  double logdet=0.0;
  for(int i=0;i<d;++i) {
    for(int j=0;j<=i;++j) {
      double v=a[i*d+j];
      for(int z=0;z<j;++z)v-=a[i*d+z]*a[j*d+z];
      if(i==j) {
        if(!(v>0.0) || !std::isfinite(v))stop("Non-positive Gaussian integration factor");
        a[i*d+j]=std::sqrt(v);logdet+=2*std::log(a[i*d+j]);
      } else a[i*d+j]=v/a[j*d+j];
    }
  }
  return logdet;
}
void solve_chol(const std::vector<double>& l,const std::vector<double>& b,std::vector<double>& v,int d) {
  for(int i=0;i<d;++i){double x=b[i];for(int j=0;j<i;++j)x-=l[i*d+j]*v[j];v[i]=x/l[i*d+i];}
  for(int i=d-1;i>=0;--i){double x=v[i];for(int j=i+1;j<d;++j)x-=l[j*d+i]*v[j];v[i]=x/l[i*d+i];}
}

// [[Rcpp::export]]
List gaussian_marginal_score_cpp(NumericMatrix sufficient, NumericMatrix weights,
  NumericMatrix means, NumericMatrix covariance, NumericMatrix sigma, bool keep_subject_draws=false,
  bool keep_component_draws=false) {
  const int n=sufficient.nrow(),p=sigma.ncol(),d=2*p,k=weights.ncol(),mmax=weights.nrow(),lt=d*(d+1)/2;
  if(sufficient.ncol()!=6*p || means.ncol()!=k*d || covariance.ncol()!=k*lt ||
     means.nrow()!=mmax || covariance.nrow()!=mmax || sigma.nrow()!=mmax)stop("Gaussian scorer dimension mismatch");
  NumericVector dev(mmax),capped(mmax),underflow(mmax),pred_max(n,R_NegInf),pred_sum(n,0.0);
  NumericMatrix subj(keep_subject_draws?n:0,keep_subject_draws?mmax:0);
  NumericMatrix comp(keep_component_draws?mmax:0,keep_component_draws?n*k:0);
  std::vector<std::vector<double>> precision(k,std::vector<double>(d*d)),scale(k,std::vector<double>(d));
  std::vector<double> prior_logdet(k),H(d*d),u(d),v(d),basis(d),sol(d),logcomponent(k),noise(p),mu(d);
  const double log2pi=std::log(2*M_PI),logfloor=std::log(1e-305);
  for(int m=0;m<mmax;++m) {
    if(m%50==0)checkUserInterrupt();
    double sw=0;for(int g=0;g<k;++g)sw+=weights(m,g);
    if(std::abs(sw-1.0)>1e-8)stop("Invalid mixture weights");
    for(int j=0;j<p;++j){noise[j]=sigma(m,j)*sigma(m,j);if(!(noise[j]>0))stop("Invalid residual variance");}
    for(int g=0;g<k;++g) {
      int z=0;
      for(int col=0;col<d;++col)for(int row=col;row<d;++row){double x=covariance(m,g*lt+z++);H[row*d+col]=H[col*d+row]=x;}
      for(int i=0;i<d;++i){if(!(H[i*d+i]>0))stop("Invalid covariance diagonal");scale[g][i]=std::sqrt(H[i*d+i]);}
      for(int i=0;i<d;++i)for(int j=0;j<d;++j)H[i*d+j]/=scale[g][i]*scale[g][j];
      prior_logdet[g]=chol_lower(H,d);
      for(int j=0;j<d;++j){std::fill(basis.begin(),basis.end(),0.0);basis[j]=1;solve_chol(H,basis,sol,d);
        for(int i=0;i<d;++i)precision[g][i*d+j]=sol[i];}
    }
    double total=0,ctotal=0;int nf=0;
    for(int i=0;i<n;++i) {
      double obs_n=0,logdet_noise=0;
      for(int j=0;j<p;++j){obs_n+=sufficient(i,6*j);logdet_noise+=sufficient(i,6*j)*std::log(noise[j]);}
      for(int g=0;g<k;++g) {
        if(weights(m,g)<=0){logcomponent[g]=R_NegInf;continue;}
        H=precision[g];std::fill(u.begin(),u.end(),0.0);double residual_quad=0;
        for(int j=0;j<p;++j) {
          const int a=2*j,b=a+1;
          double nn=sufficient(i,6*j),st=sufficient(i,6*j+1),stt=sufficient(i,6*j+2),
            sy=sufficient(i,6*j+3),sty=sufficient(i,6*j+4),syy=sufficient(i,6*j+5);
          double b0=means(m,g*d+a),b1=means(m,g*d+b),iv=1/noise[j],qa=scale[g][a],qb=scale[g][b];
          H[a*d+a]+=nn*iv*qa*qa;H[b*d+b]+=stt*iv*qb*qb;
          H[a*d+b]+=st*iv*qa*qb;H[b*d+a]+=st*iv*qa*qb;
          u[a]=(sy-b0*nn-b1*st)*iv*qa;u[b]=(sty-b0*st-b1*stt)*iv*qb;
          residual_quad+=(syy-2*b0*sy-2*b1*sty+b0*b0*nn+2*b0*b1*st+b1*b1*stt)*iv;
        }
        double ld=chol_lower(H,d);solve_chol(H,u,v,d);double adjust=0;
        for(int j=0;j<d;++j)adjust+=u[j]*v[j];
        double quad=residual_quad-adjust;
        if(quad < -1e-5 || !std::isfinite(quad))stop("Unstable Gaussian quadratic calculation");
        logcomponent[g]=std::log(weights(m,g))-.5*(obs_n*log2pi+logdet_noise+prior_logdet[g]+ld+quad);
      }
      double mx=*std::max_element(logcomponent.begin(),logcomponent.end()),ss=0;
      for(int g=0;g<k;++g)ss+=std::exp(logcomponent[g]-mx);
      double ll=mx+std::log(ss);if(!std::isfinite(ll))stop("Non-finite marginal log likelihood");
      if(keep_component_draws)for(int g=0;g<k;++g)comp(m,i*k+g)=std::exp(logcomponent[g]-ll);
      total+=ll;ctotal+=std::max(ll,logfloor);if(ll<logfloor)++nf;
      if(ll>pred_max[i]){pred_sum[i]=pred_sum[i]*std::exp(pred_max[i]-ll)+1;pred_max[i]=ll;}
      else pred_sum[i]+=std::exp(ll-pred_max[i]);
      if(keep_subject_draws)subj(i,m)=ll;
    }
    dev[m]=-2*total;capped[m]=-2*ctotal;underflow[m]=nf;
  }
  NumericVector lpd(n);for(int i=0;i<n;++i)lpd[i]=pred_max[i]+std::log(pred_sum[i])-std::log((double)mmax);
  return List::create(_["deviance"]=dev,_["package_floor_prediction"]=capped,
    _["underflow_subject_counts"]=underflow,_["posterior_predictive_log_mean"]=lpd,_["subject_loglik"]=subj,
    _["component_probabilities"]=comp);
}
