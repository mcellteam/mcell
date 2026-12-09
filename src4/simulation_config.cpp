/******************************************************************************
 *
 * Copyright (C) 2019,2020 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#include "simulation_config.h"

#include <iostream>
#include <cmath>
#include <string>
#include <iomanip>

#include "bng/bng_defines.h"
#include "api/api_common.h"

using namespace std;

namespace MCell {

// returns 'checkpoints/seed_<SEED>/it_' - without the iteration number
std::string SimulationConfig::get_default_checkpoint_dir_prefix() const {
  return
      API::DEFAULT_CHECKPOINTS_DIR + BNG::PATH_SEPARATOR +
      get_seed_dir_name(initial_seed) + BNG::PATH_SEPARATOR +
      API::DEFAULT_ITERATION_DIR_PREFIX;
}


std::string SimulationConfig::get_run_report_file_name() const {
  return MCell::get_run_report_file_name(initial_seed);
}


void SimulationConfig::initialize_run_report_file() {
  BNG::initialize_report_file(get_run_report_file_name(), "Run");
}


std::string SimulationConfig::get_geometry_report_file_name() const {
  return std::string(BNG::REPORT_DIR) + BNG::PATH_SEPARATOR + GEOMETRY_REPORT_PREFIX + seed_as_str() + BNG::REPORT_EXT;
}


void SimulationConfig::init_subpartition_edge_length() {
  release_assert(partition_edge_length > 0);

  subpart_edge_length = partition_edge_length / (double)num_subparts_per_partition_edge;

#if POS_T_BYTES == 4
  // we must transform the subpart edge length so that it can be precisely represented with reciprocal
  // -> clear the lowest bits
  uint tmp;
  memcpy(&tmp, &subpart_edge_length, sizeof(uint));
  tmp &= 0xFFFFF000;
  memcpy(&subpart_edge_length, &tmp, sizeof(uint));

  subpart_edge_length_rcp = 1.0/subpart_edge_length;
  assert(1.0f/subpart_edge_length_rcp == subpart_edge_length);

  assert(length_unit == 1.0f/rcp_length_unit);
#else
  subpart_edge_length_rcp = 1.0/subpart_edge_length;
#endif

  partition_edge_length = subpart_edge_length * num_subparts_per_partition_edge;

  num_subparts_per_partition_edge_squared = powu(num_subparts_per_partition_edge, 2);
  num_subparts = powu(num_subparts_per_partition_edge, 3);
}


/***************************************************************************
r_func:
  In: double containing distance (arbitrary units, mean=1.0)
  Out: double containing probability of diffusing that distance
***************************************************************************/
static double r_func(double s) {
  // keeping as double because it is used for time/spece step computations
  double f, s_sqr, val;

  f = 2.2567583341910251478; /* 4.0/sqrt(pi) */
  s_sqr = s * s;
  val = f * s_sqr * exp(-s_sqr);

  return val;
}


/***************************************************************************
init_r_step:
  In: number of desired radial subdivisions
  Out: pointer to array of doubles containing those subdivisions
       returns NULL on malloc failure
  Note: This is for 3D diffusion from a point source (molecule movement)
***************************************************************************/
/***************************************************************************
init_r_step_surface:
  In: number of desired radial subdivisions
  Out: pointer to array of doubles containing those subdivisions
       returns NULL on malloc failure
  Note: This is for 3D molecules emitted from a plane
***************************************************************************/
void SimulationConfig::init_radial_steps() {
  double inc, target, accum, r, r_max, delta_r, delta_r2;

  // 3D
  radial_3d_step.resize(num_radial_subdivisions);

  inc = 1.0 / num_radial_subdivisions;
  accum = 0;
  r_max = 3.5;
  delta_r = r_max / (1000 * num_radial_subdivisions);
  delta_r2 = 0.5 * delta_r;
  r = 0;
  target = 0.5 * inc;
  uint j = 0;
  while (j < num_radial_subdivisions) {
    accum = accum + (delta_r * r_func(r + delta_r2));
    r = r + delta_r;
    if (accum >= target) {
      radial_3d_step[j] = r;
      target = target + inc;
      j++;
    }
  }

  // 2D
  radial_2d_step.resize(num_radial_subdivisions);
  static const double sqrt_pi = 1.7724538509055160273;

  double step = 1.0 / num_radial_subdivisions;
  int i = 0;
  double p = (1.0 - 1e-6) * step;
  r = 0;
  for (; p < 1.0; p += step, i++) {
    double r_min = 0;
    double r_max = 3.0;          /* 17 bit high-end CDF cutoff */
    for (int j = 0; j < 20; j++) /* 20 bits of accuracy */
    {
      r = 0.5 * (r_min + r_max);
      double cdf = 1.0 - exp(-r * r) + sqrt_pi * r * erfc(r);
      if (cdf > p)
        r_max = r;
      else
        r_min = r;
    }
    radial_2d_step[i] = r;
  }
}



void SimulationConfig::dump() {
  BNGConfig::dump();
  cout << "SimulationConfig:\n";
#define DUMP_ATTR(A) cout << "  " #A ": \t\t" << A << "\n"
  DUMP_ATTR(vacancy_search_dist2);
  DUMP_ATTR(partition0_llf);
  DUMP_ATTR(partition_edge_length);
  DUMP_ATTR(num_subparts_per_partition_edge);
  DUMP_ATTR(num_subparts_per_partition_edge_squared);
  DUMP_ATTR(num_subparts);
  DUMP_ATTR(subpart_edge_length);
  DUMP_ATTR(subpart_edge_length_rcp);
  DUMP_ATTR(num_radial_subdivisions);
  DUMP_ATTR(use_expanded_list);
  DUMP_ATTR(randomize_smol_pos);
  DUMP_ATTR(check_overlapped_walls);
  DUMP_ATTR(rxn_class_cleanup_periodicity);
  DUMP_ATTR(species_cleanup_periodicity);
  DUMP_ATTR(sort_mols_by_subpart);
  DUMP_ATTR(memory_limit_gb);
  DUMP_ATTR(simulation_stats_every_n_iterations);
  DUMP_ATTR(has_intersecting_counted_objects);
#undef DUMP_ATTR
}


std::string get_seed_dir_name(const int seed) {
  std::stringstream seed_num;
  seed_num << std::setfill('0') << std::setw(API::DEFAULT_SEED_DIR_DIGITS) << seed;
  return API::DEFAULT_SEED_DIR_PREFIX + seed_num.str();
}


std::string get_run_report_file_name(const int seed) {
  // the seed as BNG::BNGConfig::seed_as_str writes it
  std::stringstream seed_num;
  seed_num << std::setw(5) << std::setfill('0') << seed;
  return std::string(BNG::REPORT_DIR) + BNG::PATH_SEPARATOR + RUN_REPORT_PREFIX + seed_num.str() + BNG::REPORT_EXT;
}


std::string get_default_viz_output_files_prefix(const int seed) {
  return "./viz_data/" + get_seed_dir_name(seed) + "/Scene";
}


std::string replace_seed_dir_name(const std::string& file_name, const int old_seed, const int new_seed) {
  const std::string old_name = get_seed_dir_name(old_seed);
  const std::string new_name = get_seed_dir_name(new_seed);
  const std::string separators = std::string("/") + BNG::PATH_SEPARATOR;
  std::string res;
  size_t start = 0;
  while (start <= file_name.size()) {
    size_t end = file_name.find_first_of(separators, start);
    if (end == std::string::npos) {
      end = file_name.size();
    }
    const std::string part = file_name.substr(start, end - start);
    res += (part == old_name) ? new_name : part;
    if (end < file_name.size()) {
      res += file_name[end];
    }
    start = end + 1;
  }
  return res;
}

} // namespace MCell
