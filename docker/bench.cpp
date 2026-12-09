// Replication benchmark for pmm_uav_planner (RAL 2024).
// Re-creates the paper's Table I / Table II PMM columns on the 5 bundled maps:
//   equal  : PMM with equal per-axis acceleration limits (first GD run only, "PMMequal")
//   ltd    : full PMM-GD with Limited Thrust Decomposition (two GD runs, "LTD"/"PMMGD")
//   ltd_drag : LTD with gravity and drag (drag coefficients from planner_config.yaml)
// each with gravity g (from config) or g = 0. Times only the planning call (median of N runs).
// Usage: bench <planner_config.yaml> <waypoints.yaml> <mode> <g0|g> <out_csv|->
#include <chrono>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <Eigen/Eigen>
#include "yaml-cpp/yaml.h"
#include "pmm_mg_trajectory3d.hpp"
#include "common.hpp"
using namespace pmm;

int main(int argc, char** argv) {
  if (argc < 6) { std::cerr << "usage: bench planner.yaml waypoints.yaml equal|ltd|ltd_drag g0|g out.csv|-\n"; return 2; }
  YAML::Node pc = YAML::LoadFile(argv[1]);
  YAML::Node wc = YAML::LoadFile(argv[2]);
  std::string mode = argv[3], grav = argv[4], out = argv[5];
  Scalar amax, vmax, g; Vector<3> D;
  pc["uav"]["maximum_acceleration_norm"] >> amax;
  pc["uav"]["maximum_velocity"] >> vmax;
  pc["uav"]["gravitational_acceleration"] >> g;
  pc["uav"]["drag_coefficients"] >> D;
  if (grav == "g0") g = 0.0;
  G = g; GVEC = {0, 0, -g};
  bool drag = (mode == "ltd_drag");
  D_coeffs = drag ? Eigen::Matrix3d(-(Eigen::Matrix3d() << D(0),0,0,0,D(1),0,0,0,D(2)).finished())
                  : Eigen::Matrix3d(Eigen::Matrix3d::Zero());
  int td_it; Scalar td_prec;
  pc["thrust_decomposition"]["precision"] >> td_prec;
  pc["thrust_decomposition"]["max_iter"] >> td_it;
  Scalar a1, r1, m1, a2, r2, m2, dT; int i1, i2;
  auto f = pc["velocity_optimization"]["first_run"]; auto s = pc["velocity_optimization"]["second_run"];
  f["alpha"] >> a1; f["alpha_reduction_factor"] >> r1; f["alpha_min_threshold"] >> m1; f["max_iter"] >> i1;
  s["alpha"] >> a2; s["alpha_reduction_factor"] >> r2; s["alpha_min_threshold"] >> m2; s["max_iter"] >> i2;
  pc["velocity_optimization"]["dT_precision"] >> dT;

  Vector<3> v0, v1, p0, p1;
  wc["start"]["velocity"] >> v0; wc["end"]["velocity"] >> v1;
  wc["start"]["position"] >> p0; wc["end"]["position"] >> p1;
  std::vector<Vector<3>> wp;
  parseArrayParam<Vector<3>>(wc, "waypoints", wp);
  wp.insert(wp.begin(), p0); wp.push_back(p1);

  auto plan = [&]() -> PMM_MG_Trajectory3D {
    if (mode == "equal") {
      Vector<3> amin_v, amax_v;
      std::tie(amin_v, amax_v) = compute_per_axis_acc_limits_from_limited_thrust(amax);
      Scalar vax = vmax / sqrt(3);
      std::vector<Vector<3>> iv = compute_initial_velocities(wp, v0, v1, amax_v[0], vax);
      PMM_MG_Trajectory3D tr(wp, iv, amin_v, amax_v, Vector<3>::Constant(vax));
      tr.optimize_velocities_at_positions(a1, r1, m1, i1, dT, false);
      return tr;
    }
    return PMM_MG_Trajectory3D(wp, v0, v1, amax, vmax, dT, i1, a1, r1, m1, td_it, td_prec, true,
                               i2, a2, r2, m2, drag, false);
  };

  // timing: median over N runs (at least 7 runs, at least ~0.3 s total)
  std::vector<double> ms;
  PMM_MG_Trajectory3D tr;
  auto t_start = std::chrono::steady_clock::now();
  while (ms.size() < 7 || (ms.size() < 2000 &&
         std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() < 0.3)) {
    auto t0 = std::chrono::steady_clock::now();
    PMM_MG_Trajectory3D cur = plan();
    auto t1 = std::chrono::steady_clock::now();
    ms.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
    tr = cur;
  }
  std::sort(ms.begin(), ms.end());
  double med = ms[ms.size() / 2];
  bool ok = (mode == "equal") ? true : tr.checkTrajectory(drag, false);
  if (out != "-") tr.sample_and_export_trajectory(0.001, out);
  std::cout.setf(std::ios::fixed); std::cout.precision(4);
  std::cout << "BENCH waypoints=" << wp.size() << " mode=" << mode << " grav=" << grav
            << " Ts=" << tr.duration() << " ct_ms=" << med << " runs=" << ms.size()
            << " check=" << (ok ? "ok" : "FAIL") << std::endl;
  return ok ? 0 : 1;
}
