// Replication demo (not part of upstream Lie++): equivariant IMU preintegration on the
// Galilean group Gal(3), following "Equivariant IMU Preintegration With Biases: A Galilean
// Group Approach" (RA-L 2025). Uses only group::Gal3 from Lie++.
//
// Navigation state X = (R, v, p, t) in Gal(3) (t = 0). Continuous dynamics
//   dX/dt = G X + X U,  G = (0, g, 0, -1),  U = (w - bw, a - ba, 0, 1)
// so X_j = exp(dT G) X_i DX_ij with DX_ij = prod_k exp(dt U_k) (exact for piecewise-constant
// inputs). Compared against an analytic ground truth, a fine RK4 reference and the
// conventional (Forster et al.) discrete preintegration.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <vector>

#include <groups/Gal3.hpp>

using Gal3 = group::Gal3d;
using SO3 = group::SO3d;
using V3 = Eigen::Vector3d;
using M3 = Eigen::Matrix3d;
using V10 = Eigen::Matrix<double, 10, 1>;

static const V3 g(0, 0, -9.81);

struct State { M3 R; V3 v, p; };
struct Imu { V3 w, a; };  // true body rate and specific force

static M3 Rx(double a) { return Eigen::AngleAxisd(a, V3::UnitX()).toRotationMatrix(); }
static M3 Ry(double a) { return Eigen::AngleAxisd(a, V3::UnitY()).toRotationMatrix(); }
static M3 Rz(double a) { return Eigen::AngleAxisd(a, V3::UnitZ()).toRotationMatrix(); }

// Analytic ground-truth trajectory with fast rotation (yaw rate ~3 rad/s, roll/pitch oscillations)
static void truth(double t, State& s, Imu& m)
{
  double ph = 0.4 * std::sin(1.3 * t), phd = 0.52 * std::cos(1.3 * t);
  double th = 0.3 * std::sin(0.9 * t + 0.5), thd = 0.27 * std::cos(0.9 * t + 0.5);
  double ps = 3.0 * t + 0.5 * std::sin(0.7 * t), psd = 3.0 + 0.35 * std::cos(0.7 * t);
  s.R = Rz(ps) * Ry(th) * Rx(ph);
  m.w = V3(phd, 0, 0) + Rx(ph).transpose() * V3(0, thd, 0) + (Ry(th) * Rx(ph)).transpose() * V3(0, 0, psd);
  s.p = V3(2 * std::sin(0.8 * t), 1.5 * std::sin(1.1 * t + 0.3), 0.5 * std::sin(1.7 * t));
  s.v = V3(1.6 * std::cos(0.8 * t), 1.65 * std::cos(1.1 * t + 0.3), 0.85 * std::cos(1.7 * t));
  V3 acc(-1.28 * std::sin(0.8 * t), -1.815 * std::sin(1.1 * t + 0.3), -1.445 * std::sin(1.7 * t));
  m.a = s.R.transpose() * (acc - g);
}

static Gal3 toGal3(const State& s) { return Gal3(s.R, {s.v, s.p}, 0.0); }

static void errors(const Gal3& X, const State& s, double& eR_deg, double& ev, double& ep)
{
  eR_deg = SO3::log(SO3(M3(s.R.transpose() * X.R()))).norm() * 180.0 / M_PI;
  ev = (X.v() - s.v).norm();
  ep = (X.p() - s.p).norm();
}

// Gal(3) preintegration of measurements with bias estimate (bw, ba)
static Gal3 preintGal3(const std::vector<Imu>& meas, double dt, const V3& bw, const V3& ba)
{
  Gal3 D;
  for (const auto& m : meas)
  {
    V10 u;
    u << (m.w - bw) * dt, (m.a - ba) * dt, V3::Zero(), dt;
    D = D * Gal3::exp(u);
  }
  return D;
}

// Conventional discrete preintegration (Forster et al. 2017)
static Gal3 preintConv(const std::vector<Imu>& meas, double dt, const V3& bw, const V3& ba)
{
  M3 dR = M3::Identity();
  V3 dv = V3::Zero(), dp = V3::Zero();
  for (const auto& m : meas)
  {
    V3 a = m.a - ba;
    dp += dv * dt + 0.5 * dR * a * dt * dt;
    dv += dR * a * dt;
    dR = dR * SO3::exp((m.w - bw) * dt).R();
  }
  return Gal3(SO3(dR), {dv, dp}, meas.size() * dt);
}

static Gal3 predict(const Gal3& Xi, const Gal3& D)
{
  double T = D.s();
  V10 gu;
  gu << V3::Zero(), g * T, V3::Zero(), -T;
  return Gal3::exp(gu) * Xi * D;
}

// RK4 of the true ODE (Rdot = R w^, vdot = R a + g, pdot = v) with fine sub-steps, inputs held
// constant over each sample interval: independent reference for the piecewise-constant case.
static State rk4Reference(State s, const std::vector<Imu>& meas, double dt, int sub)
{
  double h = dt / sub;
  for (const auto& m : meas)
  {
    for (int k = 0; k < sub; ++k)
    {
      auto f = [&](const State& x, State& d) {
        d.R = x.R * SO3::wedge(m.w);
        d.v = x.R * m.a + g;
        d.p = x.v;
      };
      auto add = [](const State& x, const State& d, double c) {
        State y{x.R + c * d.R, x.v + c * d.v, x.p + c * d.p};
        return y;
      };
      State k1, k2, k3, k4;
      f(s, k1);
      f(add(s, k1, h / 2), k2);
      f(add(s, k2, h / 2), k3);
      f(add(s, k3, h), k4);
      s.R += h / 6 * (k1.R + 2 * k2.R + 2 * k3.R + k4.R);
      s.v += h / 6 * (k1.v + 2 * k2.v + 2 * k3.v + k4.v);
      s.p += h / 6 * (k1.p + 2 * k2.p + 2 * k3.p + k4.p);
    }
    Eigen::JacobiSVD<M3> svd(s.R, Eigen::ComputeFullU | Eigen::ComputeFullV);
    s.R = svd.matrixU() * svd.matrixV().transpose();
  }
  return s;
}

int main()
{
  const double t0 = 0.0, T = 5.0;
  const V3 bw(0.01, -0.02, 0.015), ba(0.10, -0.05, 0.08);  // true IMU biases
  bool pass = true;

  State Si, Sj;
  Imu dummy;
  truth(t0, Si, dummy);
  truth(t0 + T, Sj, dummy);
  Gal3 Xi = toGal3(Si);

  auto sample = [&](double rate) {
    int N = static_cast<int>(std::lround(T * rate));
    double dt = T / N;
    std::vector<Imu> meas(N);
    for (int k = 0; k < N; ++k)
    {
      State s;
      Imu m;
      truth(t0 + (k + 0.5) * dt, s, m);  // mid-interval sample
      meas[k] = {m.w + bw, m.a + ba};
    }
    return std::make_pair(meas, dt);
  };

  std::printf("[preint] window %.1f s, yaw rate ~3 rad/s, biases bw=(%.3f,%.3f,%.3f) ba=(%.2f,%.2f,%.2f)\n",
              T, bw.x(), bw.y(), bw.z(), ba.x(), ba.y(), ba.z());

  // ---- 1) Piecewise-constant inputs: Gal(3) preintegration is exact ----
  {
    auto [meas, dt] = sample(100.0);
    std::vector<Imu> unb(meas.size());
    for (size_t k = 0; k < meas.size(); ++k) unb[k] = {meas[k].w - bw, meas[k].a - ba};
    State ref = rk4Reference(Si, unb, dt, 200);
    double eR, ev, ep, cR, cv, cp;
    errors(predict(Xi, preintGal3(meas, dt, bw, ba)), ref, eR, ev, ep);
    errors(predict(Xi, preintConv(meas, dt, bw, ba)), ref, cR, cv, cp);
    std::printf("[preint] (1) piecewise-constant inputs @100 Hz vs RK4 reference (200 substeps):\n");
    std::printf("[preint]     Gal3 : rot %.2e deg  vel %.2e m/s  pos %.2e m\n", eR, ev, ep);
    std::printf("[preint]     conv : rot %.2e deg  vel %.2e m/s  pos %.2e m\n", cR, cv, cp);
    bool ok = ep < 1e-6 && ev < 1e-6 && eR < 1e-6;
    std::printf("[preint]     Gal3 exact to 1e-6 -> %s\n", ok ? "OK" : "FAIL");
    pass &= ok;
  }

  // ---- 2) Smooth analytic trajectory at several IMU rates ----
  std::printf("[preint] (2) smooth trajectory, prediction X_j = exp(dT G) X_i DX_ij vs analytic GT:\n");
  std::printf("[preint]     rate[Hz]  Gal3 rot[deg] vel[m/s]  pos[m]   |  conv rot[deg] vel[m/s]  pos[m]\n");
  std::vector<double> rates = {50, 100, 200, 400, 1000};
  std::vector<double> gp;
  for (double r : rates)
  {
    auto [meas, dt] = sample(r);
    double eR, ev, ep, cR, cv, cp;
    errors(predict(Xi, preintGal3(meas, dt, bw, ba)), Sj, eR, ev, ep);
    errors(predict(Xi, preintConv(meas, dt, bw, ba)), Sj, cR, cv, cp);
    gp.push_back(ep);
    std::printf("[preint]     %7.0f   %.2e  %.2e  %.2e  |  %.2e  %.2e  %.2e\n", r, eR, ev, ep, cR, cv, cp);
  }
  double order = std::log(gp[1] / gp[3]) / std::log(rates[3] / rates[1]);
  bool ok2 = gp[2] < 0.01 && order > 1.5;
  std::printf("[preint]     Gal3 pos error @200 Hz %.2e m (< 1 cm), observed convergence order %.2f (> 1.5) -> %s\n",
              gp[2], order, ok2 ? "OK" : "FAIL");
  pass &= ok2;

  // ---- 3) Bias update: first-order correction DX(b) ~ DX(b0) exp(J (b - b0)) ----
  {
    auto [meas, dt] = sample(200.0);
    V3 bw0 = V3::Zero(), ba0 = V3::Zero();
    Gal3 D0 = preintGal3(meas, dt, bw0, ba0);
    Eigen::Matrix<double, 10, 6> J;
    const double h = 1e-6;
    for (int i = 0; i < 6; ++i)
    {
      V3 dbw = V3::Zero(), dba = V3::Zero();
      (i < 3 ? dbw : dba)(i % 3) = h;
      J.col(i) = Gal3::log(D0.inv() * preintGal3(meas, dt, bw0 + dbw, ba0 + dba)) / h;
    }
    Eigen::Matrix<double, 6, 1> db;
    db << bw - bw0, ba - ba0;
    Gal3 Dcorr = D0 * Gal3::exp(J * db);
    Gal3 Dtrue = preintGal3(meas, dt, bw, ba);
    double nR, nv, np, kR, kv, kp, rR, rv, rp;
    errors(predict(Xi, D0), Sj, nR, nv, np);
    errors(predict(Xi, Dcorr), Sj, kR, kv, kp);
    errors(predict(Xi, Dtrue), Sj, rR, rv, rp);
    std::printf("[preint] (3) bias handling @200 Hz (estimate b0 = 0, true b as above):\n");
    std::printf("[preint]     no bias correction   : rot %.3f deg  vel %.3f m/s  pos %.3f m\n", nR, nv, np);
    std::printf("[preint]     first-order update   : rot %.3f deg  vel %.3f m/s  pos %.3f m\n", kR, kv, kp);
    std::printf("[preint]     re-integration (true): rot %.3f deg  vel %.3f m/s  pos %.3f m\n", rR, rv, rp);
    bool ok3 = kp < 0.1 * np && kv < 0.1 * nv;
    std::printf("[preint]     first-order bias update removes >90%% of the bias error -> %s\n", ok3 ? "OK" : "FAIL");
    pass &= ok3;
  }

  // ---- 4) Group property: DX_ij = DX_ik * DX_kj ----
  {
    auto [meas, dt] = sample(200.0);
    std::vector<Imu> a(meas.begin(), meas.begin() + 400), b(meas.begin() + 400, meas.end());
    Gal3 D = preintGal3(meas, dt, bw, ba);
    Gal3 Dab = preintGal3(a, dt, bw, ba) * preintGal3(b, dt, bw, ba);
    double d = (D.asMatrix() - Dab.asMatrix()).norm();
    bool ok4 = d < 1e-9;
    std::printf("[preint] (4) concatenation DX_ij vs DX_ik*DX_kj: |diff| = %.2e -> %s\n", d, ok4 ? "OK" : "FAIL");
    pass &= ok4;
  }

  std::printf("[preint] RESULT: %s\n", pass ? "PASS" : "FAIL");
  return pass ? 0 : 1;
}
