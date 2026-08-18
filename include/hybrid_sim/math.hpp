#pragma once
#include "hybrid_sim/errors.hpp"
#include <array>
#include <cmath>
#include <algorithm>

namespace hybrid_sim {

struct Vec3 {
  double x{};
  double y{};
  double z{};
  Vec3() = default;
  Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
  Vec3 operator+(const Vec3& o) const { return {x+o.x, y+o.y, z+o.z}; }
  Vec3 operator-(const Vec3& o) const { return {x-o.x, y-o.y, z-o.z}; }
  Vec3 operator*(double s) const { return {x*s, y*s, z*s}; }
  Vec3 operator/(double s) const { return {x/s, y/s, z/s}; }
  Vec3& operator+=(const Vec3& o){ x+=o.x; y+=o.y; z+=o.z; return *this; }
  Vec3& operator-=(const Vec3& o){ x-=o.x; y-=o.y; z-=o.z; return *this; }
  double dot(const Vec3& o) const { return x*o.x + y*o.y + z*o.z; }
  Vec3 cross(const Vec3& o) const { return {y*o.z - z*o.y, z*o.x - x*o.z, x*o.y - y*o.x}; }
  double norm() const { return std::sqrt(x*x + y*y + z*z); }
  double norm2() const { return x*x + y*y + z*z; }
  bool is_finite() const { return std::isfinite(x) && std::isfinite(y) && std::isfinite(z); }
};

inline Vec3 operator*(double s, const Vec3& v){ return v*s; }

struct Mat3 {
  std::array<double,9> value{};
  Mat3() = default;
  static Mat3 identity() noexcept {
    Mat3 m; m.value = {1,0,0, 0,1,0, 0,0,1}; return m;
  }
  double& operator()(int r,int c){ return value[r*3+c]; }
  double operator()(int r,int c) const { return value[r*3+c]; }
  Mat3 operator+(const Mat3& o) const { Mat3 r; for(int i=0;i<9;i++) r.value[i]=value[i]+o.value[i]; return r; }
  Mat3 operator-(const Mat3& o) const { Mat3 r; for(int i=0;i<9;i++) r.value[i]=value[i]-o.value[i]; return r; }
  Mat3 operator*(double s) const { Mat3 r; for(int i=0;i<9;i++) r.value[i]=value[i]*s; return r; }
  Mat3 operator*(const Mat3& o) const {
    Mat3 r; for(int i=0;i<3;i++) for(int j=0;j<3;j++){ double sum=0; for(int k=0;k<3;k++) sum+=(*this)(i,k)*o(k,j); r(i,j)=sum; } return r;
  }
  Vec3 operator*(const Vec3& v) const {
    return {(*this)(0,0)*v.x+(*this)(0,1)*v.y+(*this)(0,2)*v.z,
            (*this)(1,0)*v.x+(*this)(1,1)*v.y+(*this)(1,2)*v.z,
            (*this)(2,0)*v.x+(*this)(2,1)*v.y+(*this)(2,2)*v.z};
  }
  Mat3 transpose() const { Mat3 r; for(int i=0;i<3;i++) for(int j=0;j<3;j++) r(i,j)=(*this)(j,i); return r; }
  double det() const {
    return value[0]*(value[4]*value[8]-value[5]*value[7]) - value[1]*(value[3]*value[8]-value[5]*value[6]) + value[2]*(value[3]*value[7]-value[4]*value[6]);
  }
  bool is_finite() const { for(auto v: value) if(!std::isfinite(v)) return false; return true; }
};

struct Quat {
  double w{1.0}, x{}, y{}, z{};
  Quat() = default;
  Quat(double w_, double x_, double y_, double z_): w(w_), x(x_), y(y_), z(z_) {}
  double norm() const { return std::sqrt(w*w+x*x+y*y+z*z); }
  Quat normalized() const {
    double n = norm(); if(n<1e-12) throw SimulationError(ErrorCode::invalid_argument, "zero quat"); return {w/n,x/n,y/n,z/n};
  }
  bool is_finite() const { return std::isfinite(w)&&std::isfinite(x)&&std::isfinite(y)&&std::isfinite(z); }
};

struct Bounds3 {
  Vec3 min, max;
  bool is_finite() const noexcept { return min.is_finite() && max.is_finite(); }
  bool is_valid() const noexcept { return min.x<max.x && min.y<max.y && min.z<max.z && is_finite(); }
};

}


