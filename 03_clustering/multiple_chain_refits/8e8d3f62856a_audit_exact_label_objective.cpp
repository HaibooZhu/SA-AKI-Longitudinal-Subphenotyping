#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
using namespace Rcpp;
// Check whether the saved label permutation is stationary for exact probabilities.
// This is an objective audit, not a proof of a global optimum.
// [[Rcpp::export]]
List audit_exact_label_objective(NumericMatrix p, NumericMatrix q, double relative_tolerance=1e-10) {
  int M=p.nrow(), N=q.nrow(), K=q.ncol();
  if(p.ncol()!=N*K || K<2 || K>4) stop("Invalid probability layout");
  NumericMatrix cost(M,K*K);
  for(int i=0;i<N;i++)for(int j=0;j<K;j++)for(int k=0;k<K;k++) {
    double lq=std::log(std::max(q(i,k),1e-300));
    for(int m=0;m<M;m++)cost(m,j*K+k)-=p(m,i*K+j)*lq;
  }
  IntegerMatrix order(M,K);NumericVector improvement(M);IntegerVector ties(M);
  for(int m=0;m<M;m++) {
    std::vector<int> perm(K);std::iota(perm.begin(),perm.end(),0);
    double current=0;for(int j=0;j<K;j++)current+=cost(m,j*K+j);
    double best=current;for(int j=0;j<K;j++)order(m,j)=j+1;
    double tol=relative_tolerance*(1+std::abs(current));
    do {
      double v=0;for(int k=0;k<K;k++)v+=cost(m,perm[k]*K+k);
      if(v<best-tol){best=v;for(int k=0;k<K;k++)order(m,k)=perm[k]+1;}
    }while(std::next_permutation(perm.begin(),perm.end()));
    std::iota(perm.begin(),perm.end(),0);
    do {double v=0;for(int k=0;k<K;k++)v+=cost(m,perm[k]*K+k);
      if(std::abs(v-best)<=tol)ties[m]++;
    }while(std::next_permutation(perm.begin(),perm.end()));
    improvement[m]=current-best;
  }
  return List::create(_["per_draw_new_to_old_order"]=order,_["objective_improvement"]=improvement,
    _["optimal_permutation_count"]=ties,_["global_optimum_proven"]=false);
}

// Reorder only labels; every numerical value is preserved within each draw.
// [[Rcpp::export]]
NumericMatrix reorder_draw_blocks(NumericMatrix x, IntegerMatrix order, int K, bool patient_major=false) {
  int M=x.nrow(), C=x.ncol();
  if(order.nrow()!=M || order.ncol()!=K || C%K) stop("Invalid relabel shape");
  NumericMatrix y(M,C);int width=C/K;
  for(int m=0;m<M;m++) {
    std::vector<int> seen(K,0);
    for(int k=0;k<K;k++) {
      int old=order(m,k)-1;
      if(old<0 || old>=K || seen[old]++) stop("Non-permutation order");
      for(int i=0;i<width;i++) {
        if(patient_major)y(m,i*K+k)=x(m,i*K+old);
        else y(m,k*width+i)=x(m,old*width+i);
      }
    }
  }
  return y;
}
