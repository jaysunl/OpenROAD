// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cmath>
#include <cstdint>

#include "TimingGraph.h"

#ifdef __CUDACC__
#define OPT_HD __host__ __device__
#else
#define OPT_HD
#endif

// Delay calculation of the CPU and GPU timers. Follows dmp_ceff_elmore of
// OpenSTA (DmpCeff.cc) to match its slacks.
namespace opt {

constexpr float kNoValue = 1e30f;

OPT_HD inline float initValue(bool is_max)
{
  return is_max ? -kNoValue : kNoValue;
}

OPT_HD inline float merge(bool is_max, float a, float b)
{
  return (is_max ? a > b : a < b) ? a : b;
}

OPT_HD inline int axisIndex(const float* axis, int size, float value)
{
  if (size <= 1 || value <= axis[0]) {
    return 0;
  }
  if (value >= axis[size - 1]) {
    return size - 2;
  }
  int lower = 0;
  int upper = size - 1;
  while (upper - lower > 1) {
    const int mid = (lower + upper) >> 1;
    if (value >= axis[mid]) {
      lower = mid;
    } else {
      upper = mid;
    }
  }
  return lower;
}

// Table value and derivatives at (x1, x2).
struct TableSlope
{
  double value;
  double d1;
  double d2;
};

OPT_HD inline TableSlope lookupSlope(const TimingTable& table,
                                     const float* data,
                                     float x1,
                                     float x2)
{
  const float* axis1 = data + table.offset;
  const float* axis2 = axis1 + table.size1;
  const float* values = axis2 + table.size2;
  const int i = axisIndex(axis1, table.size1, x1);
  const int j = axisIndex(axis2, table.size2, x2);
  const float* v = values + i * table.size2 + j;
  double f1 = 0.0, f2 = 0.0, w1 = 1.0, w2 = 1.0;
  int next1 = 0;
  int next2 = 0;
  if (table.size1 > 1) {
    w1 = static_cast<double>(axis1[i + 1]) - axis1[i];
    f1 = (static_cast<double>(x1) - axis1[i]) / w1;
    next1 = table.size2;
  }
  if (table.size2 > 1) {
    w2 = static_cast<double>(axis2[j + 1]) - axis2[j];
    f2 = (static_cast<double>(x2) - axis2[j]) / w2;
    next2 = 1;
  }
  const double v00 = v[0], v10 = v[next1], v01 = v[next2],
               v11 = v[next1 + next2];
  return {
      (1 - f1) * ((1 - f2) * v00 + f2 * v01) + f1 * ((1 - f2) * v10 + f2 * v11),
      ((1 - f2) * (v10 - v00) + f2 * (v11 - v01)) / w1,
      ((1 - f1) * (v01 - v00) + f1 * (v11 - v10)) / w2};
}

OPT_HD inline float lookup(const TimingTable& table,
                           const float* data,
                           float x1,
                           float x2)
{
  const float* axis1 = data + table.offset;
  const float* axis2 = axis1 + table.size1;
  const float* values = axis2 + table.size2;
  const int i = axisIndex(axis1, table.size1, x1);
  const int j = axisIndex(axis2, table.size2, x2);
  double d1 = 0.0;
  double d2 = 0.0;
  int next1 = 0;
  int next2 = 0;
  if (table.size1 > 1) {
    d1 = (static_cast<double>(x1) - axis1[i])
         / (static_cast<double>(axis1[i + 1]) - axis1[i]);
    next1 = table.size2;
  }
  if (table.size2 > 1) {
    d2 = (static_cast<double>(x2) - axis2[j])
         / (static_cast<double>(axis2[j + 1]) - axis2[j]);
    next2 = 1;
  }
  const float* v = values + i * table.size2 + j;
  return (1 - d1) * (1 - d2) * v[0] + d1 * (1 - d2) * v[next1]
         + d1 * d2 * v[next1 + next2] + (1 - d1) * d2 * v[next2];
}

// Value and derivatives to N variables.
template <int N>
struct Dual
{
  double v = 0.0;
  double d[N] = {};

  Dual() = default;
  OPT_HD Dual(double value) : v(value) {}
  OPT_HD static Dual variable(double value, int index)
  {
    Dual x(value);
    x.d[index] = 1.0;
    return x;
  }

  // f(v) with derivative df.
  OPT_HD Dual chain(double f, double df) const
  {
    Dual r(f);
    for (int i = 0; i < N; i++) {
      r.d[i] = df * d[i];
    }
    return r;
  }
  OPT_HD Dual operator-() const { return chain(-v, -1.0); }

  OPT_HD friend Dual operator+(const Dual& a, const Dual& b)
  {
    return combine(a.v + b.v, a, 1.0, b, 1.0);
  }
  OPT_HD friend Dual operator-(const Dual& a, const Dual& b)
  {
    return combine(a.v - b.v, a, 1.0, b, -1.0);
  }
  OPT_HD friend Dual operator*(const Dual& a, const Dual& b)
  {
    return combine(a.v * b.v, a, b.v, b, a.v);
  }
  OPT_HD friend Dual operator/(const Dual& a, const Dual& b)
  {
    const double q = a.v / b.v;
    return combine(q, a, 1.0 / b.v, b, -q / b.v);
  }
  OPT_HD friend Dual operator+(const Dual& a, double b)
  {
    return a.chain(a.v + b, 1.0);
  }
  OPT_HD friend Dual operator+(double a, const Dual& b) { return b + a; }
  OPT_HD friend Dual operator-(const Dual& a, double b) { return a + -b; }
  OPT_HD friend Dual operator-(double a, const Dual& b)
  {
    return b.chain(a - b.v, -1.0);
  }
  OPT_HD friend Dual operator*(const Dual& a, double b)
  {
    return a.chain(a.v * b, b);
  }
  OPT_HD friend Dual operator*(double a, const Dual& b) { return b * a; }
  OPT_HD friend Dual operator/(const Dual& a, double b)
  {
    return a.chain(a.v / b, 1.0 / b);
  }
  OPT_HD friend Dual operator/(double a, const Dual& b)
  {
    const double q = a / b.v;
    return b.chain(q, -q / b.v);
  }

 private:
  OPT_HD static Dual combine(double value,
                             const Dual& a,
                             double da,
                             const Dual& b,
                             double db)
  {
    Dual r(value);
    for (int i = 0; i < N; i++) {
      r.d[i] = da * a.d[i] + db * b.d[i];
    }
    return r;
  }
};

OPT_HD inline double value(double x)
{
  return x;
}
template <int N>
OPT_HD double value(const Dual<N>& x)
{
  return x.v;
}

OPT_HD inline double squareRoot(double x)
{
  return sqrt(x);
}
template <int N>
OPT_HD Dual<N> squareRoot(const Dual<N>& x)
{
  const double root = sqrt(x.v);
  return x.chain(root, 0.5 / root);
}

OPT_HD inline double expApprox(double x)
{
  if (x < -12.0) {
    return 0.0;
  }
  double y = 1.0 + x / 4096.0;
  for (int i = 0; i < 12; i++) {
    y *= y;
  }
  return y;
}
template <int N>
OPT_HD Dual<N> expApprox(const Dual<N>& x)
{
  const double y = expApprox(x.v);
  return x.chain(y, y / (1.0 + x.v / 4096.0));
}

struct GateTables
{
  const TimingTable* tables;
  const float* data;
  ArcModel model;

  OPT_HD float delay(float in_slew, float cap) const
  {
    return model.delay < 0 ? 0.0f
                           : lookup(tables[model.delay], data, in_slew, cap);
  }
  OPT_HD float slew(float in_slew, float cap) const
  {
    const float slew = model.slew < 0
                           ? 0.0f
                           : lookup(tables[model.slew], data, in_slew, cap);
    return slew < 0.0f ? 0.0f : slew;
  }

  OPT_HD TableSlope delaySlope(float in_slew, float cap) const
  {
    if (model.delay < 0) {
      return {0.0, 0.0, 0.0};
    }
    return lookupSlope(tables[model.delay], data, in_slew, cap);
  }
  OPT_HD TableSlope slewSlope(float in_slew, float cap) const
  {
    if (model.slew < 0) {
      return {0.0, 0.0, 0.0};
    }
    const TableSlope slope
        = lookupSlope(tables[model.slew], data, in_slew, cap);
    return slope.value < 0.0 ? TableSlope{0.0, 0.0, 0.0} : slope;
  }

  OPT_HD double delay(double in_slew, double cap) const
  {
    return delay(static_cast<float>(in_slew), static_cast<float>(cap));
  }
  OPT_HD double slew(double in_slew, double cap) const
  {
    return slew(static_cast<float>(in_slew), static_cast<float>(cap));
  }
  template <int N>
  OPT_HD Dual<N> delay(const Dual<N>& in_slew, const Dual<N>& cap) const
  {
    return apply(delaySlope(in_slew.v, cap.v), in_slew, cap);
  }
  template <int N>
  OPT_HD Dual<N> slew(const Dual<N>& in_slew, const Dual<N>& cap) const
  {
    return apply(slewSlope(in_slew.v, cap.v), in_slew, cap);
  }

  // Driver resistance from the slope of the delay table.
  OPT_HD double resistance(double in_slew, double cap, double vth) const
  {
    const float cap1 = cap;
    const float cap2 = cap1 + 1e-15;
    const float d1 = delay(static_cast<float>(in_slew), cap1);
    const float d2 = delay(static_cast<float>(in_slew), cap2);
    return static_cast<float>(-log(vth) * fabsf(d1 - d2) / (cap2 - cap1));
  }
  template <int N>
  OPT_HD Dual<N> resistance(const Dual<N>& in_slew,
                            const Dual<N>& cap,
                            double vth) const
  {
    // The two caps can fall in different table cells.
    const float cap1 = cap.v;
    const float cap2 = cap1 + 1e-15;
    const TableSlope s1 = delaySlope(in_slew.v, cap1);
    const TableSlope s2 = delaySlope(in_slew.v, cap2);
    const double scale
        = (s2.value < s1.value ? 1.0 : -1.0) * log(vth) / (cap2 - cap1);
    const TableSlope slope{resistance(in_slew.v, cap.v, vth),
                           scale * (s2.d1 - s1.d1),
                           scale * (s2.d2 - s1.d2)};
    return apply(slope, in_slew, cap);
  }

 private:
  template <int N>
  OPT_HD static Dual<N> apply(const TableSlope& s,
                              const Dual<N>& x1,
                              const Dual<N>& x2)
  {
    Dual<N> r(s.value);
    for (int i = 0; i < N; i++) {
      r.d[i] = s.d1 * x1.d[i] + s.d2 * x2.d[i];
    }
    return r;
  }
};

// Bisection guarded Newton search. func(t, y, dy).
template <class Func>
OPT_HD bool findRoot(const Func& func,
                     double x1,
                     double x2,
                     double tolerance,
                     double& root)
{
  constexpr int kMaxIterations = 20;
  double y1, y2, y, dy;
  func(x1, y1, dy);
  func(x2, y2, dy);
  if ((y1 > 0.0 && y2 > 0.0) || (y1 < 0.0 && y2 < 0.0)) {
    return false;
  }
  if (y1 == 0.0) {
    root = x1;
    return true;
  }
  if (y2 == 0.0) {
    root = x2;
    return true;
  }
  if (y1 > 0.0) {
    const double tmp = x1;
    x1 = x2;
    x2 = tmp;
  }
  root = (x1 + x2) * 0.5;
  double dx_prev = fabs(x2 - x1);
  double dx = dx_prev;
  func(root, y, dy);
  for (int i = 0; i < kMaxIterations; i++) {
    if (((root - x2) * dy - y) * ((root - x1) * dy - y) > 0.0
        || fabs(2.0 * y) > fabs(dx_prev * dy)) {
      dx_prev = dx;
      dx = (x2 - x1) * 0.5;
      root = x1 + dx;
    } else {
      dx_prev = dx;
      dx = y / dy;
      root -= dx;
    }
    if (fabs(dx) <= tolerance * fabs(root)) {
      return true;
    }
    func(root, y, dy);
    if (y < 0.0) {
      x1 = root;
    } else {
      x2 = root;
    }
  }
  return false;
}

enum class NetKind : uint8_t
{
  kLumped,  // the wire resistance can be ignored
  kZeroC2,
  kPi
};

// Solution of the driver equations of one arc.
struct GateSolution
{
  double t0;
  double dt;
  double ceff;
  double wave_delay;
  float delay;
  float slew;
  NetKind kind;
  // The loads use the driver waveform for their delays.
  bool has_wave;
  // No convergence, so use the table with ceff.
  bool failed;
};

// Dartu/Menezes/Pileggi effective capacitance of a gate driving a pi model. T =
// Dual also computes derivatives to the inputs.
template <class T>
class DmpGate
{
 public:
  OPT_HD DmpGate(const GateTables& gate,
                 const WaveThresholds& thresholds,
                 const T& in_slew,
                 const T& c2,
                 const T& rpi,
                 const T& c1)
      : gate_(gate),
        th_(thresholds),
        in_slew_(in_slew),
        c2_(c2),
        rpi_(rpi),
        c1_(c1)
  {
    rd_ = gate_.resistance(in_slew_, c1_ + c2_, th_.vth);
    const double rd = value(rd_);
    const double cap1 = value(c1_);
    const double cap2 = value(c2_);
    const double r = value(rpi_);
    if (rd < 1e-2 || r < rd * 1e-3 || cap1 == 0.0 || cap1 < cap2 * 1e-3
        || r == 0.0) {
      kind_ = NetKind::kLumped;
    } else if (cap2 < cap1 * 1e-3) {
      kind_ = NetKind::kZeroC2;
    } else {
      kind_ = NetKind::kPi;
    }
    findPoles();
  }

  OPT_HD NetKind kind() const { return kind_; }

  OPT_HD void setDriver(const T& t0, const T& dt, const T& ceff)
  {
    t0_ = t0;
    dt_ = dt;
    ceff_ = ceff;
  }

  OPT_HD T tableDelay(const T& cap) const { return gate_.delay(in_slew_, cap); }
  OPT_HD T tableSlew(const T& cap) const { return gate_.slew(in_slew_, cap); }
  OPT_HD T totalCap() const { return c1_ + c2_; }
  OPT_HD const T& c1() const { return c1_; }

  // Match vl and vth crossings of the table waveform and the driver model, and
  // the charge of ceff and the pi model.
  OPT_HD void residuals(const T& t0, const T& dt, const T& ceff, T* f) const
  {
    T t_vth, t_vl, slew;
    tableCrossings(ceff, t_vth, t_vl, slew);
    f[0] = rampResponse(t_vl, t0, dt, ceff) - th_.vl;
    f[1] = rampResponse(t_vth, t0, dt, ceff) - th_.vth;
    if (kind_ != NetKind::kPi) {
      return;
    }
    const T rc = rd_ * ceff;
    const T ramp = slew / (th_.vh - th_.vl);
    const T dt_limit = 1.4 * dt;
    const T tc = value(ramp) < value(dt_limit) ? ramp : dt_limit;
    const T ipi = A_ * tc + (B_ / p1_) * (1.0 - expApprox(-p1_ * tc))
                  + (D_ / p2_) * (1.0 - expApprox(-p2_ * tc));
    const T iceff = rc * tc - rc * rc * (1.0 - expApprox(-tc / rc));
    f[2] = (ipi - iceff) / (rd_ * tc * dt);
  }

  // Response of the driver pin, or of a load with elmore = 1 / p3.
  OPT_HD void driverResponse(const T& t, T& v, T& dv) const
  {
    response<false>(t, T(0.0), v, dv);
  }
  OPT_HD void loadResponse(const T& t, const T& p3, T& v, T& dv) const
  {
    response<true>(t, p3, v, dv);
  }

  OPT_HD double upperBound() const
  {
    const double cap = value(c1_) + (kind_ == NetKind::kPi ? value(c2_) : 0.0);
    return value(t0_) + value(dt_) + cap * (value(rd_) + value(rpi_)) * 2.0;
  }

  // Crossing times of vth and vl, and the measured slew.
  OPT_HD void tableCrossings(const T& cap, T& t_vth, T& t_vl, T& slew) const
  {
    t_vth = tableDelay(cap);
    slew = tableSlew(cap) * th_.slew_derate;
    t_vl = t_vth - slew * ((th_.vth - th_.vl) / (th_.vh - th_.vl));
  }

  // Response to a unit ramp driving a cap through rd.
  OPT_HD T unitRamp(const T& t, const T& cap) const
  {
    const T rc = rd_ * cap;
    return t - rc * (1.0 - expApprox(-t / rc));
  }

 protected:
  OPT_HD T rampResponse(const T& t,
                        const T& t0,
                        const T& dt,
                        const T& cap) const
  {
    const T t1 = t - t0;
    if (value(t1) <= 0.0) {
      return T(0.0);
    }
    if (value(t1) <= value(dt)) {
      return unitRamp(t1, cap) / dt;
    }
    return (unitRamp(t1, cap) - unitRamp(t1 - dt, cap)) / dt;
  }

  OPT_HD void findPoles()
  {
    if (kind_ == NetKind::kZeroC2) {
      const T z1 = 1.0 / (rpi_ * c1_);
      p1_ = 1.0 / (c1_ * (rd_ + rpi_));
      k0_ = p1_ / z1;
      k2_ = 1.0 / k0_;
      k1_ = (p1_ - z1) / (p1_ * p1_);
      k3_ = -k1_;
    } else if (kind_ == NetKind::kPi) {
      const T z1 = 1.0 / (rpi_ * c1_);
      k0_ = 1.0 / (rd_ * c2_);
      const T a = rpi_ * rd_ * c1_ * c2_;
      const T b = rd_ * (c1_ + c2_) + rpi_ * c1_;
      const T root = squareRoot(b * b - 4.0 * a);
      p1_ = (b + root) / (2.0 * a);
      p2_ = (b - root) / (2.0 * a);
      const T p1p2 = p1_ * p2_;
      k2_ = z1 / p1p2;
      k1_ = (1.0 - k2_ * (p1_ + p2_)) / p1p2;
      k4_ = (k1_ * p1_ + k2_) / (p2_ - p1_);
      k3_ = -k1_ - k4_;
      const T z = (c1_ + c2_) / (rpi_ * c1_ * c2_);
      A_ = z / p1p2;
      B_ = (z - p1_) / (p1_ * (p1_ - p2_));
      D_ = (z - p2_) / (p2_ * (p2_ - p1_));
    }
  }

  OPT_HD void unitDriver(const T& t, T& v, T& dv) const
  {
    const T e1 = expApprox(-p1_ * t);
    v = k1_ + k2_ * t + k3_ * e1;
    dv = k2_ - k3_ * p1_ * e1;
    if (kind_ == NetKind::kPi) {
      const T e2 = expApprox(-p2_ * t);
      v = v + k4_ * e2;
      dv = dv - k4_ * p2_ * e2;
    }
    v = k0_ * v;
    dv = k0_ * dv;
  }

  OPT_HD void unitLoad(const T& t, const T& p3, T& v, T& dv) const
  {
    const T a3 = p3 * k3_ / (p1_ - p3);
    const T d3 = -k0_ * a3;
    const T e1 = expApprox(-p1_ * t);
    const T e3 = expApprox(-p3 * t);
    T d5 = k2_ / p3 - k1_ + a3;
    v = k0_ * (k1_ - k2_ / p3) + t + d3 * e1;
    dv = 1.0 - d3 * p1_ * e1;
    if (kind_ == NetKind::kPi) {
      const T a4 = p3 * k4_ / (p2_ - p3);
      const T d4 = -k0_ * a4;
      const T e2 = expApprox(-p2_ * t);
      d5 = d5 + a4;
      v = v + d4 * e2;
      dv = dv - d4 * p2_ * e2;
    }
    d5 = k0_ * d5;
    v = v + d5 * e3;
    dv = dv - d5 * p3 * e3;
  }

  template <bool is_load>
  OPT_HD void unitResponse(const T& t, const T& p3, T& v, T& dv) const
  {
    if constexpr (is_load) {
      unitLoad(t, p3, v, dv);
    } else {
      unitDriver(t, v, dv);
    }
  }

  template <bool is_load>
  OPT_HD void response(const T& t, const T& p3, T& v, T& dv) const
  {
    const T t1 = t - t0_;
    if (value(t1) <= 0.0) {
      v = T(0.0);
      dv = T(0.0);
      return;
    }
    unitResponse<is_load>(t1, p3, v, dv);
    if (value(t1) > value(dt_)) {
      T v2, dv2;
      unitResponse<is_load>(t1 - dt_, p3, v2, dv2);
      v = v - v2;
      dv = dv - dv2;
    }
    v = v / dt_;
    dv = dv / dt_;
  }

  GateTables gate_;
  WaveThresholds th_;
  T in_slew_, c2_, rpi_, c1_;
  T rd_;
  NetKind kind_;
  T t0_ = 0.0, dt_ = 0.0, ceff_ = 0.0;
  T p1_ = 0.0, p2_ = 0.0;
  T k0_ = 0.0, k1_ = 0.0, k2_ = 0.0, k3_ = 0.0, k4_ = 0.0;
  T A_ = 0.0, B_ = 0.0, D_ = 0.0;
};

struct Crossings
{
  double vth;
  double vl;
  double vh;
};

// Solve the driver equations and find waveform crossings.
class DmpSolver : public DmpGate<double>
{
 public:
  OPT_HD DmpSolver(const GateTables& gate,
                   const WaveThresholds& thresholds,
                   double in_slew,
                   double c2,
                   double rpi,
                   double c1,
                   double tolerance)
      : DmpGate<double>(gate, thresholds, in_slew, c2, rpi, c1),
        tolerance_(tolerance)
  {
  }

  OPT_HD GateSolution solve()
  {
    GateSolution s{};
    s.kind = kind_;
    s.ceff = kind_ == NetKind::kZeroC2 ? c1_ : c1_ + c2_;
    if (kind_ != NetKind::kLumped) {
      ceff_ = s.ceff;
      s.failed = !findDriverParams(s.ceff)
                 && (kind_ != NetKind::kPi || !findDriverParams(c2_));
      if (!s.failed) {
        s.t0 = t0_;
        s.dt = dt_;
        s.ceff = ceff_;
      }
    }
    s.delay = tableDelay(s.ceff);
    s.slew = tableSlew(s.ceff);
    Crossings t;
    if (kind_ != NetKind::kLumped && !s.failed && driverCrossings(t)) {
      s.has_wave = true;
      s.wave_delay = t.vth;
      s.slew = (t.vh - t.vl) / th_.slew_derate;
      if (kind_ == NetKind::kZeroC2) {
        s.delay = t.vth;
      }
    }
    return s;
  }

  OPT_HD bool driverCrossings(Crossings& t) const
  {
    return findCrossings<false>(0.0, upperBound(), t);
  }
  OPT_HD bool loadCrossings(double elmore, Crossings& t) const
  {
    return findCrossings<true>(1.0 / elmore, upperBound() + elmore * 2.0, t);
  }

 private:
  template <bool is_load>
  struct Crossing
  {
    const DmpSolver* gate;
    double p3;
    double threshold;
    OPT_HD void operator()(double t, double& y, double& dy) const
    {
      gate->template response<is_load>(t, p3, y, dy);
      y -= threshold;
    }
  };

  template <bool is_load>
  OPT_HD bool findCrossings(double p3, double upper, Crossings& t) const
  {
    using Func = Crossing<is_load>;
    return findRoot(Func{this, p3, th_.vth}, t0_, upper, tolerance_, t.vth)
           && findRoot(Func{this, p3, th_.vl}, t0_, t.vth, tolerance_, t.vl)
           && findRoot(Func{this, p3, th_.vh}, t.vth, upper, tolerance_, t.vh);
  }

  // Derivatives of rampResponse to t0, dt and cap.
  OPT_HD void rampSlopes(double t,
                         double t0,
                         double dt,
                         double cap,
                         double* row) const
  {
    auto dydt = [&](double t) { return 1.0 - expApprox(-t / (rd_ * cap)); };
    auto dydcap = [&](double t) {
      const double x = t / (rd_ * cap);
      return rd_ * ((1.0 + x) * expApprox(-x) - 1.0);
    };
    const double t1 = t - t0;
    if (t1 <= 0.0) {
      row[0] = row[1] = row[2] = 0.0;
    } else if (t1 <= dt) {
      row[0] = -dydt(t1) / dt;
      row[1] = -unitRamp(t1, cap) / (dt * dt);
      row[2] = dydcap(t1) / dt;
    } else {
      const double t2 = t1 - dt;
      row[0] = -(dydt(t1) - dydt(t2)) / dt;
      row[1] = -(unitRamp(t1, cap) + unitRamp(t2, cap)) / (dt * dt)
               + dydt(t2) / dt;
      row[2] = (dydcap(t1) - dydcap(t2)) / dt;
    }
  }

  // Same approximate Jacobian as OpenSTA.
  OPT_HD bool evalEquations(double* x, double* f, double j[3][3]) const
  {
    const bool pi = kind_ == NetKind::kPi;
    const double ceff = pi ? x[2] : ceff_;
    if (pi && (ceff < 0.0 || ceff > c1_ + c2_ || x[1] <= 0.0)) {
      return false;
    }
    double t_vth, t_vl, slew;
    tableCrossings(ceff, t_vth, t_vl, slew);
    if (pi && slew == 0.0) {
      return false;
    }
    if (x[1] <= 0.0) {
      x[1] = (t_vl - t_vth) / 100;
    }
    const double t0 = x[0];
    const double dt = x[1];
    residuals(t0, dt, ceff, f);
    rampSlopes(t_vl, t0, dt, ceff, j[0]);
    rampSlopes(t_vth, t0, dt, ceff, j[1]);
    if (pi) {
      const double rc = rd_ * ceff;
      const double e1 = expApprox(-p1_ * dt);
      const double e2 = expApprox(-p2_ * dt);
      const double e_rc = expApprox(-dt / rc);
      j[2][0] = 0.0;
      j[2][1] = (-A_ * dt + B_ * dt * e1 - 2.0 * B_ / p1_ * (1.0 - e1)
                 + D_ * dt * e2 - 2.0 * D_ / p2_ * (1.0 - e2)
                 + rc * (dt + dt * e_rc - 2.0 * rc * (1.0 - e_rc)))
                / (rd_ * dt * dt * dt);
      j[2][2] = (2.0 * rc - dt - (2.0 * rc + dt) * e_rc) / (dt * dt);
    }
    return true;
  }

  OPT_HD bool findDriverParams(double ceff);

  double tolerance_;
};

// Invert the leading order x order block. Fails if it is singular.
OPT_HD inline bool invert(const double j[3][3], int order, double inv[3][3])
{
  if (order == 2) {
    const double det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    if (fabs(det) < 1e-12) {
      return false;
    }
    inv[0][0] = j[1][1] / det;
    inv[0][1] = -j[0][1] / det;
    inv[1][0] = -j[1][0] / det;
    inv[1][1] = j[0][0] / det;
    return true;
  }
  const double c00 = j[1][1] * j[2][2] - j[1][2] * j[2][1];
  const double c01 = j[1][2] * j[2][0] - j[1][0] * j[2][2];
  const double c02 = j[1][0] * j[2][1] - j[1][1] * j[2][0];
  const double det = j[0][0] * c00 + j[0][1] * c01 + j[0][2] * c02;
  if (fabs(det) < 1e-12) {
    return false;
  }
  inv[0][0] = c00 / det;
  inv[1][0] = c01 / det;
  inv[2][0] = c02 / det;
  inv[0][1] = (j[0][2] * j[2][1] - j[0][1] * j[2][2]) / det;
  inv[1][1] = (j[0][0] * j[2][2] - j[0][2] * j[2][0]) / det;
  inv[2][1] = (j[0][1] * j[2][0] - j[0][0] * j[2][1]) / det;
  inv[0][2] = (j[0][1] * j[1][2] - j[0][2] * j[1][1]) / det;
  inv[1][2] = (j[0][2] * j[1][0] - j[0][0] * j[1][2]) / det;
  inv[2][2] = (j[0][0] * j[1][1] - j[0][1] * j[1][0]) / det;
  return true;
}

OPT_HD inline bool DmpSolver::findDriverParams(double ceff)
{
  constexpr int kMaxIterations = 100;
  const int order = kind_ == NetKind::kPi ? 3 : 2;
  double t_vth, t_vl, slew;
  tableCrossings(ceff, t_vth, t_vl, slew);
  double x[3];
  x[1] = slew / (th_.vh - th_.vl);
  x[0] = t_vth + log(1.0 - th_.vth) * rd_ * ceff - th_.vth * x[1];
  x[2] = ceff;
  double f[3], j[3][3] = {}, inv[3][3];
  for (int k = 0; k < kMaxIterations; k++) {
    if (!evalEquations(x, f, j) || !invert(j, order, inv)) {
      return false;
    }
    bool done = true;
    for (int i = 0; i < order; i++) {
      double step = 0.0;
      for (int m = 0; m < order; m++) {
        step -= inv[i][m] * f[m];
      }
      done &= fabs(step) <= fabs(x[i]) * tolerance_;
      x[i] += step;
    }
    if (done) {
      t0_ = x[0];
      dt_ = x[1];
      if (order == 3) {
        ceff_ = x[2];
      }
      return true;
    }
  }
  return false;
}

// Convert wire delay and load slew from the driver thresholds to the load
// thresholds.
template <class T>
OPT_HD void adjustThresholds(const WaveThresholds& driver,
                             const WaveThresholds& load,
                             int rf,
                             T& delay,
                             T& slew)
{
  const double driver_swing = driver.vh - driver.vl;
  const double shift = (load.input_vth - driver.vth) / driver_swing;
  delay = delay + slew * (rf == 0 ? shift : -shift);
  slew = slew
         * (((load.vh - load.vl) / load.slew_derate)
            / (driver_swing / driver.slew_derate));
}

OPT_HD inline bool usesElmore(const GateSolution& s, double elmore)
{
  return !s.has_wave || elmore == 0.0 || elmore < s.slew * 1e-3;
}

// Wire delay and slew of a load.
OPT_HD inline void findLoadDelay(const DmpSolver& solver,
                                 const GateSolution& s,
                                 const WaveThresholds& thresholds,
                                 double elmore,
                                 double& delay,
                                 double& slew)
{
  delay = elmore;
  slew = s.slew;
  Crossings t;
  if (!usesElmore(s, elmore) && solver.loadCrossings(elmore, t)) {
    if (t.vth >= s.wave_delay) {
      delay = t.vth - s.wave_delay;
    }
    const double wave_slew = (t.vh - t.vl) / thresholds.slew_derate;
    if (wave_slew > slew) {
      slew = wave_slew;
    }
  }
}

////////////////////////////////////////////////////////////////

// Input order of the gate derivatives.
enum GateInput
{
  kInSlew,
  kC2,
  kRpi,
  kC1,
  kGateInputs
};

struct GateInputs
{
  double in_slew;
  double c2;
  double rpi;
  double c1;
};

template <int N>
OPT_HD DmpGate<Dual<N>> makeDualGate(const GateTables& gate,
                                     const WaveThresholds& thresholds,
                                     const GateInputs& in)
{
  using D = Dual<N>;
  return DmpGate<D>(gate,
                    thresholds,
                    D::variable(in.in_slew, kInSlew),
                    D::variable(in.c2, kC2),
                    D::variable(in.rpi, kRpi),
                    D::variable(in.c1, kC1));
}

// Derivatives of t0, dt and ceff from the implicit function theorem:
// dx/dp = -(df/dx)^-1 df/dp.
OPT_HD inline bool findDriverSlopes(const GateTables& gate,
                                    const WaveThresholds& thresholds,
                                    const GateInputs& in,
                                    const GateSolution& s,
                                    double dx[3][kGateInputs])
{
  using D = Dual<kGateInputs + 3>;
  const int order = s.kind == NetKind::kPi ? 3 : 2;
  const auto dual = makeDualGate<kGateInputs + 3>(gate, thresholds, in);
  D x[3] = {D::variable(s.t0, kGateInputs),
            D::variable(s.dt, kGateInputs + 1),
            dual.c1()};
  if (order == 3) {
    x[2] = D::variable(s.ceff, kGateInputs + 2);
  }
  D f[3];
  dual.residuals(x[0], x[1], x[2], f);
  double j[3][3], inv[3][3];
  for (int i = 0; i < order; i++) {
    for (int m = 0; m < order; m++) {
      j[i][m] = f[i].d[kGateInputs + m];
    }
  }
  for (int i = 0; i < 3; i++) {
    for (int p = 0; p < kGateInputs; p++) {
      dx[i][p] = 0.0;
    }
  }
  // Without c2, ceff is c1.
  dx[2][kC1] = 1.0;
  if (!invert(j, order, inv)) {
    return false;
  }
  for (int i = 0; i < order; i++) {
    for (int p = 0; p < kGateInputs; p++) {
      dx[i][p] = 0.0;
      for (int m = 0; m < order; m++) {
        dx[i][p] -= inv[i][m] * f[m].d[p];
      }
    }
  }
  return true;
}

template <int N>
OPT_HD Dual<N> makeDual(double v, const double* d)
{
  Dual<N> r(v);
  for (int i = 0; i < kGateInputs; i++) {
    r.d[i] = d[i];
  }
  return r;
}

// Derivative of a threshold crossing: dt/dp = -dv/dp / dv/dt.
template <int N>
OPT_HD Dual<N> crossingTime(double t, const Dual<N>& v, const Dual<N>& dv)
{
  return v.chain(t, dv.v != 0.0 ? -1.0 / dv.v : 0.0);
}

template <int N>
OPT_HD Dual<N> driverCrossing(const DmpGate<Dual<N>>& gate, double t)
{
  Dual<N> v, dv;
  gate.driverResponse(Dual<N>(t), v, dv);
  return crossingTime(t, v, dv);
}

template <int N>
OPT_HD Dual<N> loadCrossing(const DmpGate<Dual<N>>& gate,
                            const Dual<N>& p3,
                            double t)
{
  Dual<N> v, dv;
  gate.loadResponse(Dual<N>(t), p3, v, dv);
  return crossingTime(t, v, dv);
}

// Gate delay with derivatives.
OPT_HD inline Dual<kGateInputs> gateDelaySlopes(
    const GateTables& gate,
    const WaveThresholds& thresholds,
    const GateInputs& in,
    const GateSolution& s)
{
  using D = Dual<kGateInputs>;
  auto dual = makeDualGate<kGateInputs>(gate, thresholds, in);
  if (s.kind == NetKind::kLumped || s.failed) {
    return dual.tableDelay(s.kind == NetKind::kZeroC2 ? dual.c1()
                                                      : dual.totalCap());
  }
  double dx[3][kGateInputs];
  findDriverSlopes(gate, thresholds, in, s, dx);
  const D ceff = makeDual<kGateInputs>(s.ceff, dx[2]);
  if (s.kind == NetKind::kPi || !s.has_wave) {
    return dual.tableDelay(ceff);
  }
  dual.setDriver(makeDual<kGateInputs>(s.t0, dx[0]),
                 makeDual<kGateInputs>(s.dt, dx[1]),
                 ceff);
  return driverCrossing(dual, s.wave_delay);
}

// Wire delay and slew of a load with derivatives. The last one is to elmore.
constexpr int kElmore = kGateInputs;
using LoadDual = Dual<kGateInputs + 1>;

OPT_HD inline void loadDelaySlopes(const GateTables& gate,
                                   const WaveThresholds& thresholds,
                                   const GateInputs& in,
                                   const GateSolution& s,
                                   double elmore,
                                   double tolerance,
                                   LoadDual& delay,
                                   LoadDual& slew)
{
  constexpr int N = kGateInputs + 1;
  using D = LoadDual;
  const D elmore_dual = D::variable(elmore, kElmore);
  auto dual = makeDualGate<N>(gate, thresholds, in);
  D ceff = s.kind == NetKind::kZeroC2 ? dual.c1() : dual.totalCap();
  if (s.kind != NetKind::kLumped && !s.failed) {
    double dx[3][kGateInputs];
    findDriverSlopes(gate, thresholds, in, s, dx);
    ceff = makeDual<N>(s.ceff, dx[2]);
    dual.setDriver(makeDual<N>(s.t0, dx[0]), makeDual<N>(s.dt, dx[1]), ceff);
  }
  delay = elmore_dual;
  if (!s.has_wave) {
    slew = dual.tableSlew(ceff);
    return;
  }

  DmpSolver solver(
      gate, thresholds, in.in_slew, in.c2, in.rpi, in.c1, tolerance);
  solver.setDriver(s.t0, s.dt, s.ceff);
  Crossings t;
  bool uses_driver_slew = true;
  if (!usesElmore(s, elmore) && solver.loadCrossings(elmore, t)) {
    const D p3 = 1.0 / elmore_dual;
    if (t.vth >= s.wave_delay) {
      delay
          = loadCrossing(dual, p3, t.vth) - driverCrossing(dual, s.wave_delay);
    }
    if ((t.vh - t.vl) / thresholds.slew_derate > s.slew) {
      uses_driver_slew = false;
      slew = (loadCrossing(dual, p3, t.vh) - loadCrossing(dual, p3, t.vl))
             / thresholds.slew_derate;
    }
  }
  if (uses_driver_slew) {
    slew = s.slew;
    if (solver.driverCrossings(t)) {
      slew = (driverCrossing(dual, t.vh) - driverCrossing(dual, t.vl))
             / thresholds.slew_derate;
    }
  }
}

}  // namespace opt
