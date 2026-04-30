#include "levelset_driver.H"

#include <AMReX.H>
#include <AMReX_Array4.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_BoxArray.H>

#include <cmath>
#include <vector>
#include <string>
#include <memory>
#include <fstream>
#include <sstream>
#include <limits>

using namespace amrex;

#include "numerical_schemes.H"
#include "initial_conditions.H"
#include "compute_dt.H"
#include "boundary_conditions.H"
#include "reinitialization.H"
#include "advection.H"
#include "velocity_field.H"
#include "parse_inputs.H"
#include "farsite_ellipse.H"
#include "terrain_slope.H"
#include "landscape_file.H"
#include "write_xy_data.H"
#include "compute_rothermel_R.H"
#include "firebrand_spotting.H"
#include "albini_spotting.H"

namespace {

void emit_phi_callback_if_needed(const MultiFab& phi,
                                 const Geometry& geom,
                                 int step,
                                 double time,
                                 int callback_interval,
                                 const PhiCallback& callback)
{
  if (!callback || callback_interval <= 0 || (step % callback_interval != 0)) {
    return;
  }

  const Box domain = geom.Domain();
  const auto lo = lbound(domain);
  const auto hi = ubound(domain);

  const int nx = hi.x - lo.x + 1;
  const int ny = hi.y - lo.y + 1;
  std::vector<double> phi_host(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny),
                               std::numeric_limits<double>::quiet_NaN());

  for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
    const Box& bx = mfi.validbox();
    auto const& arr = phi.const_array(mfi);

    const auto blo = lbound(bx);
    const auto bhi = ubound(bx);

#if (AMREX_SPACEDIM == 3)
    const int k = lo.z;
    for (int j = blo.y; j <= bhi.y; ++j) {
      for (int i = blo.x; i <= bhi.x; ++i) {
        const std::size_t idx = static_cast<std::size_t>(j - lo.y) * static_cast<std::size_t>(nx)
                              + static_cast<std::size_t>(i - lo.x);
        phi_host[idx] = static_cast<double>(arr(i, j, k, 0));
      }
    }
#else
    for (int j = blo.y; j <= bhi.y; ++j) {
      for (int i = blo.x; i <= bhi.x; ++i) {
        const std::size_t idx = static_cast<std::size_t>(j - lo.y) * static_cast<std::size_t>(nx)
                              + static_cast<std::size_t>(i - lo.x);
        phi_host[idx] = static_cast<double>(arr(i, j, 0));
      }
    }
#endif
  }

  const auto* prob_lo = geom.ProbLo();
  const auto* prob_hi = geom.ProbHi();
  callback(step, time, phi_host, nx, ny,
           prob_lo[0], prob_hi[0], prob_lo[1], prob_hi[1]);
}

} // namespace

int run_levelset_with_argv(int argc, char* argv[])
{
  amrex::Initialize(argc, argv);
  {
    InputParameters inputs;
    parse_inputs(inputs);

#if (AMREX_SPACEDIM == 3)
    IntVect dom_lo(0, 0, 0);
    IntVect dom_hi(inputs.n_cell_x-1, inputs.n_cell_y-1, inputs.n_cell_z-1);
    Box domain(dom_lo, dom_hi);

    RealBox rb({inputs.plo_x, inputs.plo_y, inputs.plo_z},
               {inputs.phi_x, inputs.phi_y, inputs.phi_z});

    Array<int,AMREX_SPACEDIM> is_periodic{0, 0, 0};
#else
    IntVect dom_lo(0, 0);
    IntVect dom_hi(inputs.n_cell_x-1, inputs.n_cell_y-1);
    Box domain(dom_lo, dom_hi);

    RealBox rb({inputs.plo_x, inputs.plo_y},
               {inputs.phi_x, inputs.phi_y});

    Array<int,AMREX_SPACEDIM> is_periodic{0, 0};
#endif
    Geometry geom(domain, &rb, 0, is_periodic.data());

    bool use_terrain_effects = false;
    bool use_farsite_model = false;
    Real terrain_slope = 0.0;
    Real terrain_aspect = 0.0;
    amrex::ParmParse pp;

    pp.query("use_terrain_effects", use_terrain_effects);
    pp.query("use_farsite_model", use_farsite_model);
    pp.query("terrain_slope", terrain_slope);
    pp.query("terrain_aspect", terrain_aspect);

    BoxArray ba(domain);
    ba.maxSize(inputs.max_grid);
    DistributionMapping dm(ba);

    const int ng_phi = 3;
    MultiFab phi(ba, dm, 1, ng_phi);
    MultiFab vel(ba, dm, 3, 1);
    MultiFab farsite_spread(ba, dm, AMREX_SPACEDIM, 0);
    MultiFab spotting_data(ba, dm, 4, 0);
    MultiFab R_mf(ba, dm, 1, 0);
    MultiFab fuel_consumption_mf(ba, dm, 1, 0);
    fuel_consumption_mf.setVal(0.0);
    MultiFab crown_fire_fraction_mf(ba, dm, 1, 0);
    crown_fire_fraction_mf.setVal(0.0);
    MultiFab albini_data(ba, dm, 4, 0);
    albini_data.setVal(0.0);

    bool use_indicator = (inputs.farsite.enable == 1 && inputs.skip_levelset == 1);

    if (!inputs.fire_points_file.empty()) {
      init_phi_from_fire_points_csv(phi, geom, inputs.fire_points_file, inputs.fire_gaussian_sigma);
    }
    else if (inputs.source_type == "sphere") {
      if (use_indicator) {
        init_phi_sphere_indicator(phi, geom, inputs.cx, inputs.cy, inputs.cz, inputs.radius);
      } else {
        init_phi_sphere(phi, geom, inputs.cx, inputs.cy, inputs.cz, inputs.radius);
      }
    }
    else if(inputs.source_type == "box") {
      if (use_indicator) {
        init_phi_box_indicator(phi, geom, inputs.xmin, inputs.ymin, inputs.zmin, inputs.xmax, inputs.ymax, inputs.zmax);
      } else {
        init_phi_box(phi, geom, inputs.xmin, inputs.ymin, inputs.zmin, inputs.xmax, inputs.ymax, inputs.zmax);
      }
    }
    else if(inputs.source_type == "ellipse") {
      if (use_indicator) {
        init_phi_ellipse_indicator(phi, geom,
                                   inputs.ellipse_center_x, inputs.ellipse_center_y, inputs.ellipse_center_z,
                                   inputs.ellipse_radius_x, inputs.ellipse_radius_y, inputs.ellipse_radius_z);
      } else {
        init_phi_ellipse(phi, geom,
                         inputs.ellipse_center_x, inputs.ellipse_center_y, inputs.ellipse_center_z,
                         inputs.ellipse_radius_x, inputs.ellipse_radius_y, inputs.ellipse_radius_z);
      }
    }
    else if(inputs.source_type == "eb") {
      if (use_indicator) {
        init_phi_from_eb_implicit_indicator(phi, geom, inputs.eb_type,
                                            inputs.eb_param1, inputs.eb_param2, inputs.eb_param3,
                                            inputs.eb_param4, inputs.eb_param5, inputs.eb_param6);
      } else {
        init_phi_from_eb_implicit(phi, geom, inputs.eb_type,
                                  inputs.eb_param1, inputs.eb_param2, inputs.eb_param3,
                                  inputs.eb_param4, inputs.eb_param5, inputs.eb_param6);
      }
    }
    else {
      amrex::Abort("Invalid source_type: " + inputs.source_type);
    }
    fill_boundary_extrap(phi, geom);

#if (AMREX_SPACEDIM == 2)
    std::vector<Real> wind_x_data1, wind_y_data1, wind_u_data1, wind_v_data1;
    std::vector<Real> wind_x_data2, wind_y_data2, wind_u_data2, wind_v_data2;
    int current_wind_field_index = -1;
    int next_wind_field_index = -1;

    if (!inputs.velocity_file.empty()) {
      if (inputs.use_time_dependent_wind == 1) {
        amrex::Print() << "Using time-dependent wind fields with spacing = "
                       << inputs.wind_time_spacing << " seconds\n";
        update_time_dependent_velocity(vel, geom, inputs.velocity_file, 0.0, inputs.wind_time_spacing,
                                       wind_x_data1, wind_y_data1, wind_u_data1, wind_v_data1,
                                       wind_x_data2, wind_y_data2, wind_u_data2, wind_v_data2,
                                       current_wind_field_index, next_wind_field_index);
      } else {
        init_velocity_from_file(vel, geom, inputs.velocity_file);
      }
    } else {
      init_velocity_constant(vel, geom, inputs.ux, inputs.uy, inputs.uz);
    }
#else
    init_velocity_constant(vel, geom, inputs.ux, inputs.uy, inputs.uz);
#endif

    std::unique_ptr<MultiFab> terrain_slopes;
    if (!inputs.rothermel.landscape_file.empty()) {
      terrain_slopes = std::make_unique<MultiFab>(ba, dm, 2, 0);
      compute_slopes_from_landscape(*terrain_slopes, geom, inputs.rothermel.landscape_file);
      amrex::Print() << "Initialized terrain slopes from landscape file: "
                     << inputs.rothermel.landscape_file << "\n";
      if (!inputs.rothermel.terrain_file.empty()) {
        amrex::Print() << "NOTE: Ignoring terrain_file because landscape_file takes precedence\n";
      }
    } else if (!inputs.rothermel.terrain_file.empty()) {
      terrain_slopes = std::make_unique<MultiFab>(ba, dm, 2, 0);
      compute_slopes_from_terrain(*terrain_slopes, geom, inputs.rothermel.terrain_file);
      amrex::Print() << "Initialized terrain slopes from terrain file: "
                     << inputs.rothermel.terrain_file << "\n";
    }

    Real dt=10;
    if (inputs.skip_levelset == 0)
    {
      compute_rothermel_R(R_mf, vel, geom, inputs.rothermel, terrain_slopes.get());
      dt = compute_dt(R_mf, geom, inputs.cfl);
      amrex::Print() << "Computed dt = " << dt << "\n";
    } else {
      amrex::Print() << "Skipping level set advection; using dt = " << dt << " for FARSITE spread\n";
    }
    Real time = 0.0;

    {
      Vector<std::string> names = {"phi", "velx", "vely"
#if (AMREX_SPACEDIM == 3)
                                   , "velz", "farsite_dx", "farsite_dy", "farsite_dz", "R",
                                   "spot_prob", "spot_count", "spot_dist", "spot_active", "fuel_consumption", "crown_fraction",
                                   "albini_Hz", "albini_count", "albini_dist", "albini_active"
#else
                                   , "farsite_dx", "farsite_dy", "R",
                                   "spot_prob", "spot_count", "spot_dist", "spot_active", "fuel_consumption", "crown_fraction",
                                   "albini_Hz", "albini_count", "albini_dist", "albini_active"
#endif
      };
      MultiFab plotmf(ba, dm, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1 + 1 + 4, 0);
      MultiFab::Copy(plotmf, phi, 0, 0, 1, 0);
      MultiFab::Copy(plotmf, vel, 0, 1, AMREX_SPACEDIM, 0);
      MultiFab::Copy(plotmf, farsite_spread, 0, 1 + AMREX_SPACEDIM, AMREX_SPACEDIM, 0);
      MultiFab::Copy(plotmf, R_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM, 1, 0);
      MultiFab::Copy(plotmf, spotting_data, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1, 4, 0);
      MultiFab::Copy(plotmf, fuel_consumption_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4, 1, 0);
      MultiFab::Copy(plotmf, crown_fire_fraction_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1, 1, 0);
      MultiFab::Copy(plotmf, albini_data, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1 + 1, 4, 0);
      WriteSingleLevelPlotfile("plt0000", plotmf, names, geom, 0.0, 0);

      write_negative_phi_xy(phi, geom, "phi_negative_0000.dat");
      write_negative_phi_convex_hull(phi, geom, "phi_envelope_0000.dat");
    }

    emit_phi_callback_if_needed(phi, geom, 0, time, 0, PhiCallback{});

    for (int step = 1; step <= inputs.nsteps; ++step) {
      fill_boundary_extrap(phi, geom);
      const Real dt_step = dt;
      amrex::Print() << "Time:"<< time << " with timestep:" << dt_step <<std::endl;

#if (AMREX_SPACEDIM == 2)
      if (!inputs.velocity_file.empty() && inputs.use_time_dependent_wind == 1) {
        update_time_dependent_velocity(vel, geom, inputs.velocity_file, time, inputs.wind_time_spacing,
                                       wind_x_data1, wind_y_data1, wind_u_data1, wind_v_data1,
                                       wind_x_data2, wind_y_data2, wind_u_data2, wind_v_data2,
                                       current_wind_field_index, next_wind_field_index);
      }
#endif

      compute_rothermel_R(R_mf, vel, geom, inputs.rothermel, terrain_slopes.get());
      if (inputs.skip_levelset == 0) {
        advect_levelset_weno5z_rk3 (phi, vel, geom, dt_step, inputs.rothermel, terrain_slopes.get());
        dt = compute_dt(R_mf, geom, inputs.cfl);
      } else if (inputs.farsite.enable == 1) {
        compute_farsite_spread(phi, vel, farsite_spread, geom, dt_step, inputs.rothermel, inputs.farsite, inputs.crown, terrain_slopes.get(), &fuel_consumption_mf, &crown_fire_fraction_mf);

        if (inputs.spotting.enable == 1 && (step % inputs.spotting.check_interval == 0)) {
          compute_spotting_probability(spotting_data, phi, vel, geom, inputs.rothermel, inputs.spotting, terrain_slopes.get());
          generate_firebrand_spots(phi, spotting_data, vel, geom, inputs.spotting, step);
        }
        if (inputs.albini_spotting.enable == 1 && (step % inputs.albini_spotting.check_interval == 0)) {
          compute_albini_spotting(phi, albini_data, vel, R_mf, geom,
                                  inputs.rothermel, inputs.albini_spotting, step);
        }
      }
      if (inputs.reinit_int > 0 && (step % inputs.reinit_int == 0) && inputs.skip_levelset == 0) {
        amrex::Print() << "Reinitializing at step " << step << "\n";

        {
          const auto dx = geom.CellSize();
#if (AMREX_SPACEDIM == 3)
          Real dx_min   = std::min({dx[0], dx[1], dx[2]});
#else
          Real dx_min   = std::min(dx[0], dx[1]);
#endif
          Real dtau     = 0.1 * dx_min;
          int  niters   = static_cast<int>(std::ceil(ng_phi / 0.5));
          reinitialize_phi(phi, geom, niters, dtau);
          amrex::Print() << "Reinitialized phi with dtau = " << dtau << " and niters = " << niters << "\n";
        }
      }

      time += dt_step;

      if (inputs.plot_int > 0 && (step % inputs.plot_int == 0)) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "plt%04d", step);
        Vector<std::string> names = {"phi", "velx", "vely"
#if (AMREX_SPACEDIM == 3)
                                     , "velz", "farsite_dx", "farsite_dy", "farsite_dz", "R",
                                     "spot_prob", "spot_count", "spot_dist", "spot_active", "fuel_consumption", "crown_fraction",
                                     "albini_Hz", "albini_count", "albini_dist", "albini_active"
#else
                                     , "farsite_dx", "farsite_dy", "R",
                                     "spot_prob", "spot_count", "spot_dist", "spot_active", "fuel_consumption", "crown_fraction",
                                     "albini_Hz", "albini_count", "albini_dist", "albini_active"
#endif
        };
        MultiFab plotmf(ba, dm, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1 + 1 + 4, 0);
        MultiFab::Copy(plotmf, phi, 0, 0, 1, 0);
        MultiFab::Copy(plotmf, vel, 0, 1, AMREX_SPACEDIM, 0);
        MultiFab::Copy(plotmf, farsite_spread, 0, 1 + AMREX_SPACEDIM, AMREX_SPACEDIM, 0);
        MultiFab::Copy(plotmf, R_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM, 1, 0);
        MultiFab::Copy(plotmf, spotting_data, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1, 4, 0);
        MultiFab::Copy(plotmf, fuel_consumption_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4, 1, 0);
        MultiFab::Copy(plotmf, crown_fire_fraction_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1, 1, 0);
        MultiFab::Copy(plotmf, albini_data, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1 + 1, 4, 0);
        WriteSingleLevelPlotfile(buf, plotmf, names, geom, time, step);
        amrex::Print() << "Wrote " << buf << "\n";

        char xy_buf[64];
        std::snprintf(xy_buf, sizeof(xy_buf), "phi_negative_%04d.dat", step);
        write_negative_phi_xy(phi, geom, xy_buf);

        std::snprintf(xy_buf, sizeof(xy_buf), "phi_envelope_%04d.dat", step);
        write_negative_phi_convex_hull(phi, geom, xy_buf);
      }

      emit_phi_callback_if_needed(phi, geom, step, time, 0, PhiCallback{});
    }

    bool should_write_final = (inputs.plot_int <= 0);
    if (inputs.plot_int > 0) {
      should_write_final = (inputs.nsteps % inputs.plot_int != 0);
    }
    if (should_write_final)
    {
      char buf[64];
      std::snprintf(buf, sizeof(buf), "plt%04d", inputs.nsteps);
      Vector<std::string> names = {"phi", "velx", "vely"
#if (AMREX_SPACEDIM == 3)
                                   , "velz", "farsite_dx", "farsite_dy", "farsite_dz", "R",
                                   "spot_prob", "spot_count", "spot_dist", "spot_active", "fuel_consumption", "crown_fraction",
                                   "albini_Hz", "albini_count", "albini_dist", "albini_active"
#else
                                   , "farsite_dx", "farsite_dy", "R",
                                   "spot_prob", "spot_count", "spot_dist", "spot_active", "fuel_consumption", "crown_fraction",
                                   "albini_Hz", "albini_count", "albini_dist", "albini_active"
#endif
      };
      MultiFab plotmf(ba, dm, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1 + 1 + 4, 0);
      MultiFab::Copy(plotmf, phi, 0, 0, 1, 0);
      MultiFab::Copy(plotmf, vel, 0, 1, AMREX_SPACEDIM, 0);
      MultiFab::Copy(plotmf, farsite_spread, 0, 1 + AMREX_SPACEDIM, AMREX_SPACEDIM, 0);
      MultiFab::Copy(plotmf, R_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM, 1, 0);
      MultiFab::Copy(plotmf, spotting_data, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1, 4, 0);
      MultiFab::Copy(plotmf, fuel_consumption_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4, 1, 0);
      MultiFab::Copy(plotmf, crown_fire_fraction_mf, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1, 1, 0);
      MultiFab::Copy(plotmf, albini_data, 0, 1 + AMREX_SPACEDIM + AMREX_SPACEDIM + 1 + 4 + 1 + 1, 4, 0);
      WriteSingleLevelPlotfile(buf, plotmf, names, geom, time, inputs.nsteps);
      amrex::Print() << "Wrote final " << buf << "\n";

      char xy_buf[64];
      std::snprintf(xy_buf, sizeof(xy_buf), "phi_negative_%04d.dat", inputs.nsteps);
      write_negative_phi_xy(phi, geom, xy_buf);

      std::snprintf(xy_buf, sizeof(xy_buf), "phi_envelope_%04d.dat", inputs.nsteps);
      write_negative_phi_convex_hull(phi, geom, xy_buf);
    }
  }
  amrex::Finalize();
  return 0;
}

int run_levelset_with_input_file(const std::string& input_file)
{
  return run_levelset_with_input_file_callback(input_file, 0, PhiCallback{});
}

int run_levelset_with_input_file_callback(const std::string& input_file,
                                          int callback_interval,
                                          const PhiCallback& callback)
{
  std::vector<std::string> args;
  args.push_back("pywildfire");
  if (!input_file.empty()) {
    args.push_back(input_file);
  }

  std::vector<char*> argv;
  argv.reserve(args.size());
  for (auto& s : args) {
    argv.push_back(s.data());
  }

  int argc = static_cast<int>(argv.size());
  char** cargv = argv.data();
  amrex::Initialize(argc, cargv);
  {
    InputParameters inputs;
    parse_inputs(inputs);

#if (AMREX_SPACEDIM == 3)
    IntVect dom_lo(0, 0, 0);
    IntVect dom_hi(inputs.n_cell_x-1, inputs.n_cell_y-1, inputs.n_cell_z-1);
    Box domain(dom_lo, dom_hi);

    RealBox rb({inputs.plo_x, inputs.plo_y, inputs.plo_z},
               {inputs.phi_x, inputs.phi_y, inputs.phi_z});

    Array<int,AMREX_SPACEDIM> is_periodic{0, 0, 0};
#else
    IntVect dom_lo(0, 0);
    IntVect dom_hi(inputs.n_cell_x-1, inputs.n_cell_y-1);
    Box domain(dom_lo, dom_hi);

    RealBox rb({inputs.plo_x, inputs.plo_y},
               {inputs.phi_x, inputs.phi_y});

    Array<int,AMREX_SPACEDIM> is_periodic{0, 0};
#endif
    Geometry geom(domain, &rb, 0, is_periodic.data());

    BoxArray ba(domain);
    ba.maxSize(inputs.max_grid);
    DistributionMapping dm(ba);

    const int ng_phi = 3;
    MultiFab phi(ba, dm, 1, ng_phi);
    MultiFab vel(ba, dm, 3, 1);
    MultiFab farsite_spread(ba, dm, AMREX_SPACEDIM, 0);
    MultiFab spotting_data(ba, dm, 4, 0);
    MultiFab R_mf(ba, dm, 1, 0);
    MultiFab fuel_consumption_mf(ba, dm, 1, 0);
    fuel_consumption_mf.setVal(0.0);
    MultiFab crown_fire_fraction_mf(ba, dm, 1, 0);
    crown_fire_fraction_mf.setVal(0.0);
    MultiFab albini_data(ba, dm, 4, 0);
    albini_data.setVal(0.0);

    bool use_indicator = (inputs.farsite.enable == 1 && inputs.skip_levelset == 1);
    if (!inputs.fire_points_file.empty()) {
      init_phi_from_fire_points_csv(phi, geom, inputs.fire_points_file, inputs.fire_gaussian_sigma);
    }
    else if (inputs.source_type == "sphere") {
      if (use_indicator) init_phi_sphere_indicator(phi, geom, inputs.cx, inputs.cy, inputs.cz, inputs.radius);
      else init_phi_sphere(phi, geom, inputs.cx, inputs.cy, inputs.cz, inputs.radius);
    }
    else if(inputs.source_type == "box") {
      if (use_indicator) init_phi_box_indicator(phi, geom, inputs.xmin, inputs.ymin, inputs.zmin, inputs.xmax, inputs.ymax, inputs.zmax);
      else init_phi_box(phi, geom, inputs.xmin, inputs.ymin, inputs.zmin, inputs.xmax, inputs.ymax, inputs.zmax);
    }
    else if(inputs.source_type == "ellipse") {
      if (use_indicator) {
        init_phi_ellipse_indicator(phi, geom,
                                   inputs.ellipse_center_x, inputs.ellipse_center_y, inputs.ellipse_center_z,
                                   inputs.ellipse_radius_x, inputs.ellipse_radius_y, inputs.ellipse_radius_z);
      } else {
        init_phi_ellipse(phi, geom,
                         inputs.ellipse_center_x, inputs.ellipse_center_y, inputs.ellipse_center_z,
                         inputs.ellipse_radius_x, inputs.ellipse_radius_y, inputs.ellipse_radius_z);
      }
    }
    else if(inputs.source_type == "eb") {
      if (use_indicator) {
        init_phi_from_eb_implicit_indicator(phi, geom, inputs.eb_type,
                                            inputs.eb_param1, inputs.eb_param2, inputs.eb_param3,
                                            inputs.eb_param4, inputs.eb_param5, inputs.eb_param6);
      } else {
        init_phi_from_eb_implicit(phi, geom, inputs.eb_type,
                                  inputs.eb_param1, inputs.eb_param2, inputs.eb_param3,
                                  inputs.eb_param4, inputs.eb_param5, inputs.eb_param6);
      }
    }
    else {
      amrex::Abort("Invalid source_type: " + inputs.source_type);
    }
    fill_boundary_extrap(phi, geom);

#if (AMREX_SPACEDIM == 2)
    std::vector<Real> wind_x_data1, wind_y_data1, wind_u_data1, wind_v_data1;
    std::vector<Real> wind_x_data2, wind_y_data2, wind_u_data2, wind_v_data2;
    int current_wind_field_index = -1;
    int next_wind_field_index = -1;
    if (!inputs.velocity_file.empty()) {
      if (inputs.use_time_dependent_wind == 1) {
        update_time_dependent_velocity(vel, geom, inputs.velocity_file, 0.0, inputs.wind_time_spacing,
                                       wind_x_data1, wind_y_data1, wind_u_data1, wind_v_data1,
                                       wind_x_data2, wind_y_data2, wind_u_data2, wind_v_data2,
                                       current_wind_field_index, next_wind_field_index);
      } else {
        init_velocity_from_file(vel, geom, inputs.velocity_file);
      }
    } else {
      init_velocity_constant(vel, geom, inputs.ux, inputs.uy, inputs.uz);
    }
#else
    init_velocity_constant(vel, geom, inputs.ux, inputs.uy, inputs.uz);
#endif

    std::unique_ptr<MultiFab> terrain_slopes;
    if (!inputs.rothermel.landscape_file.empty()) {
      terrain_slopes = std::make_unique<MultiFab>(ba, dm, 2, 0);
      compute_slopes_from_landscape(*terrain_slopes, geom, inputs.rothermel.landscape_file);
    } else if (!inputs.rothermel.terrain_file.empty()) {
      terrain_slopes = std::make_unique<MultiFab>(ba, dm, 2, 0);
      compute_slopes_from_terrain(*terrain_slopes, geom, inputs.rothermel.terrain_file);
    }

    Real dt=10;
    if (inputs.skip_levelset == 0) {
      compute_rothermel_R(R_mf, vel, geom, inputs.rothermel, terrain_slopes.get());
      dt = compute_dt(R_mf, geom, inputs.cfl);
    }
    Real time = 0.0;

    emit_phi_callback_if_needed(phi, geom, 0, time, callback_interval, callback);

    for (int step = 1; step <= inputs.nsteps; ++step) {
      fill_boundary_extrap(phi, geom);
      const Real dt_step = dt;

#if (AMREX_SPACEDIM == 2)
      if (!inputs.velocity_file.empty() && inputs.use_time_dependent_wind == 1) {
        update_time_dependent_velocity(vel, geom, inputs.velocity_file, time, inputs.wind_time_spacing,
                                       wind_x_data1, wind_y_data1, wind_u_data1, wind_v_data1,
                                       wind_x_data2, wind_y_data2, wind_u_data2, wind_v_data2,
                                       current_wind_field_index, next_wind_field_index);
      }
#endif

      compute_rothermel_R(R_mf, vel, geom, inputs.rothermel, terrain_slopes.get());
      if (inputs.skip_levelset == 0) {
        advect_levelset_weno5z_rk3(phi, vel, geom, dt_step, inputs.rothermel, terrain_slopes.get());
        dt = compute_dt(R_mf, geom, inputs.cfl);
      } else if (inputs.farsite.enable == 1) {
        compute_farsite_spread(phi, vel, farsite_spread, geom, dt_step, inputs.rothermel, inputs.farsite, inputs.crown, terrain_slopes.get(), &fuel_consumption_mf, &crown_fire_fraction_mf);
        if (inputs.spotting.enable == 1 && (step % inputs.spotting.check_interval == 0)) {
          compute_spotting_probability(spotting_data, phi, vel, geom, inputs.rothermel, inputs.spotting, terrain_slopes.get());
          generate_firebrand_spots(phi, spotting_data, vel, geom, inputs.spotting, step);
        }
        if (inputs.albini_spotting.enable == 1 && (step % inputs.albini_spotting.check_interval == 0)) {
          compute_albini_spotting(phi, albini_data, vel, R_mf, geom,
                                  inputs.rothermel, inputs.albini_spotting, step);
        }
      }

      if (inputs.reinit_int > 0 && (step % inputs.reinit_int == 0) && inputs.skip_levelset == 0) {
        const auto dx = geom.CellSize();
#if (AMREX_SPACEDIM == 3)
        Real dx_min = std::min({dx[0], dx[1], dx[2]});
#else
        Real dx_min = std::min(dx[0], dx[1]);
#endif
        Real dtau = 0.1 * dx_min;
        int niters = static_cast<int>(std::ceil(ng_phi / 0.5));
        reinitialize_phi(phi, geom, niters, dtau);
      }

      time += dt_step;
      emit_phi_callback_if_needed(phi, geom, step, time, callback_interval, callback);
    }
  }
  amrex::Finalize();
  return 0;
}
