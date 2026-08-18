#include "hybrid_sim/grid.hpp"
#include "hybrid_sim/errors.hpp"
#include <cmath>
namespace hybrid_sim {
bool GridSpec::is_valid() const noexcept {
  if (!bounds.is_valid()) return false;
  if (!(spacing>0 && std::isfinite(spacing))) return false;
  for(int i=0;i<3;i++) if(resolution[i]<1) return false;
  double eps=1e-9;
  double ex = bounds.min.x + spacing * resolution[0];
  double ey = bounds.min.y + spacing * resolution[1];
  double ez = bounds.min.z + spacing * resolution[2];
  if (std::abs(ex - bounds.max.x) > eps) return false;
  if (std::abs(ey - bounds.max.y) > eps) return false;
  if (std::abs(ez - bounds.max.z) > eps) return false;
  return true;
}
}


