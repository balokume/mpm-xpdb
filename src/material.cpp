#include "hybrid_sim/material.hpp"
#include "hybrid_sim/errors.hpp"
#include <cmath>
#include <array>

namespace hybrid_sim {

std::pair<double,double> lame_parameters(double youngs, double poisson){
  if (!(youngs>0) || !(poisson>-1) || !(poisson<0.5)) {
    throw SimulationError(ErrorCode::invalid_argument, "invalid youngs/poisson");
  }
  double mu = youngs / (2.0 * (1.0 + poisson));
  double lam = youngs * poisson / ((1.0 + poisson)*(1.0 - 2.0*poisson));
  return {mu, lam};
}

// Simple 3x3 SVD via Jacobi for polar decomposition - minimal for reg-log corotated
// For brevity, use iterative polar decomposition: R = F * inv(sqrt(F^T F)) via Newton
// We'll implement polar via SVD using standard 3x3 method (McAdams et al simplified)

Mat3 ElasticMaterial::closest_rotation(const Mat3& F) const {
  // Compute polar decomposition via SVD: use simple iterative: R = F * inv(sqrt(F^T F))
  // For 3x3, we can use SVD via jacobi of F^T F
  // Compute A = F^T F symmetric
  Mat3 Ft = F.transpose();
  Mat3 A = Ft * F;
  // Eigen decomposition of A via Jacobi (symmetric)
  Mat3 V = Mat3::identity();
  Mat3 D = A;
  const int max_iter=20;
  for(int iter=0; iter<max_iter; ++iter){
    // find max off-diagonal
    double max_off=0; int p=0,q=1;
    for(int i=0;i<3;i++) for(int j=i+1;j<3;j++){
      double v = std::abs(D(i,j));
      if(v>max_off){ max_off=v; p=i; q=j; }
    }
    if(max_off<1e-12) break;
    double app = D(p,p), aqq = D(q,q), apq = D(p,q);
    double theta = 0.5*std::atan2(2*apq, aqq-app);
    double c = std::cos(theta), s = std::sin(theta);
    // rotate D
    for(int i=0;i<3;i++){
      double dip = D(i,p), diq = D(i,q);
      D(i,p) = c*dip - s*diq;
      D(i,q) = s*dip + c*diq;
    }
    for(int i=0;i<3;i++){
      double dpi = D(p,i), dqi = D(q,i);
      D(p,i) = c*dpi - s*dqi;
      D(q,i) = s*dpi + c*dqi;
    }
    // rotate V
    for(int i=0;i<3;i++){
      double vip = V(i,p), viq = V(i,q);
      V(i,p) = c*vip - s*viq;
      V(i,q) = s*vip + c*viq;
    }
    D(p,q)=D(q,p)=0;
  }
  // D now diag eigenvalues = sigma^2
  // sqrt
  Mat3 SigmaInv = Mat3::identity();
  for(int i=0;i<3;i++){
    double ev = D(i,i);
    if(ev<1e-12) ev=1e-12;
    double sigma = std::sqrt(ev);
    SigmaInv(i,i) = 1.0/sigma;
  }
  // sqrt(A)^{-1} = V * SigmaInv * V^T
  Mat3 sqrtInv = V * SigmaInv * V.transpose();
  Mat3 R = F * sqrtInv;
  // fix det<0
  if(R.det()<0){
    // flip last column of V? approximate flip R
    Mat3 V2=V;
    for(int i=0;i<3;i++) V2(i,2)*=-1;
    Mat3 SigmaInv2=SigmaInv;
    SigmaInv2(2,2)*=-1;
    sqrtInv = V2 * SigmaInv2 * V2.transpose();
    R = F * sqrtInv;
  }
  return R;
}

ElasticMaterial::ElasticMaterial(const ElasticMaterialParameters& params): params_(params){
  if(!(params.youngs_modulus>0) || !(params.poisson_ratio>-1) || !(params.poisson_ratio<0.5)){
    throw SimulationError(ErrorCode::invalid_argument, "invalid elastic params");
  }
  auto [mu, lam] = lame_parameters(params.youngs_modulus, params.poisson_ratio);
  mu_=mu; lam_=lam;
}

std::unique_ptr<MaterialModel> ElasticMaterial::clone() const {
  return std::make_unique<ElasticMaterial>(params_);
}

double ElasticMaterial::energy_density(const MaterialSample& sample) const {
  const Mat3& F = sample.deformation_gradient;
  if(!F.is_finite()) throw SimulationError(ErrorCode::numerical_failure, "non-finite F");
  double J = F.det();
  if(J <= 1e-12) throw SimulationError(ErrorCode::numerical_failure, "singular J");
  Mat3 R = closest_rotation(F);
  Mat3 FmR = F - R;
  double frob2=0; for(int i=0;i<9;i++) frob2+=FmR.value[i]*FmR.value[i];
  double logJ = std::log(J);
  return mu_*frob2 + 0.5*lam_*logJ*logJ;
}

Mat3 ElasticMaterial::first_piola(const MaterialSample& sample) const {
  const Mat3& F = sample.deformation_gradient;
  if(!F.is_finite()) throw SimulationError(ErrorCode::numerical_failure, "non-finite F");
  double J = F.det();
  if(J <= 1e-12) throw SimulationError(ErrorCode::numerical_failure, "singular J");
  Mat3 R = closest_rotation(F);
  // compute FinvT
  double det = F.det();
  // compute inverse via adjugate / det
  Mat3 inv;
  inv.value[0] = (F(1,1)*F(2,2)-F(1,2)*F(2,1))/det;
  inv.value[1] = (F(0,2)*F(2,1)-F(0,1)*F(2,2))/det;
  inv.value[2] = (F(0,1)*F(1,2)-F(0,2)*F(1,1))/det;
  inv.value[3] = (F(1,2)*F(2,0)-F(1,0)*F(2,2))/det;
  inv.value[4] = (F(0,0)*F(2,2)-F(0,2)*F(2,0))/det;
  inv.value[5] = (F(0,2)*F(1,0)-F(0,0)*F(1,2))/det;
  inv.value[6] = (F(1,0)*F(2,1)-F(1,1)*F(2,0))/det;
  inv.value[7] = (F(0,1)*F(2,0)-F(0,0)*F(2,1))/det;
  inv.value[8] = (F(0,0)*F(1,1)-F(0,1)*F(1,0))/det;
  Mat3 FinvT = inv.transpose();
  double logJ = std::log(J);
  Mat3 term1 = (F - R) * (2.0*mu_);
  Mat3 term2 = FinvT * (lam_ * logJ);
  return term1 + term2;
}

}


