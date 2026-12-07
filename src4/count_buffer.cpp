/******************************************************************************
 *
 * Copyright (C) 2020 by
 * The Salk Institute for Biological Studies and
 * Pittsburgh Supercomputing Center, Carnegie Mellon University
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

#include "count_buffer.h"

#include <array>
#include <charconv>
#include <filesystem>
#include <system_error>

#include "logging.h"
#include "util.h"

#include "bng/filesystem_utils.h"

using namespace std;

// significant digits of the numbers in count files: integer counts stay exact
// up to 1e15, and other values get the digits a double holds without binary noise
constexpr int COUNT_SIGNIFICANT_DIGITS = 15;

// a .gdat number in scientific notation, d.dddddddddddddde+dd
constexpr uint GDAT_COLUMN_WIDTH = COUNT_SIGNIFICANT_DIGITS + 5;


namespace MCell {

// Writes d as C's printf writes it in the "C" locale with the given precision:
// "%.<precision>g" for chars_format::general, "%.<precision>e" for
// chars_format::scientific. std::to_chars depends on no locale, and count files
// are not written with C's printf.
static void write_number(std::ostream& out, const double d, const chars_format format, const int precision) {
  // the longest is -1.23456789012345e-308, 22 characters
  array<char, 32> buf;
  const to_chars_result res = to_chars(buf.data(), buf.data() + buf.size(), d, format, precision);
  release_assert(res.ec == errc() && "Number does not fit into the buffer");
  out.write(buf.data(), res.ptr - buf.data());
}


void CountValue::write_as_dat(std::ostream& out) const {
  // "%.15g": trailing zeros dropped, exponent form below 1e-4 and from 1e15 on
  write_number(out, time, chars_format::general, COUNT_SIGNIFICANT_DIGITS);
  out << ' ';
  write_number(out, value, chars_format::general, COUNT_SIGNIFICANT_DIGITS);
  out << '\n';
}


static void write_gdat_value(std::ostream& outs, double d) {
  // "%.14e": 15 significant digits, the exponent with its sign and at least two digits
  write_number(outs, d, chars_format::scientific, COUNT_SIGNIFICANT_DIGITS - 1);
}


void CountBuffer::flush() {
  if (!fout.is_open()) {
    open(true);
  }

  if (output_format == CountOutputFormat::DAT) {
    // there is a single column
    assert(data.size() == 1);
    for (const auto& value: data[0]) {
      assert(value.column_index == 0);
      value.write_as_dat(fout);
    }
  }
  else {
    assert(data.size() >= 1);

    // output row
    // expecting that each column has the same depth
    size_t num_rows = data[0].size();
    for (size_t row = 0; row < num_rows; row++) {

      // simply use time from the first column
      double time = data[0][row].time;
      fout << " ";
      write_gdat_value(fout, time);

      // output each column
      for (size_t col = 0; col < data.size(); col++) {
        assert(row < data[col].size());
        const auto& value = data[col][row];
        release_assert(cmp_eq(value.time, time, SQRT_EPS) && "Mismatch in gdat column times");
        fout << "  ";
        write_gdat_value(fout, value.value);
      }
      fout << "\n";
    }
  }

  fout.flush(); // flush the data so the user can see them
  for (auto& column: data) {
    column.clear();
  }
}


void CountBuffer::write_gdat_header() {
  assert(fout.is_open());
  assert(output_format == CountOutputFormat::GDAT);
  fout << "#";

  string time = "time";
  time.insert(time.begin(), GDAT_COLUMN_WIDTH - time.size(), ' ');
  fout << time;

  for (const string& name: column_names) {
    string col = name;
    if (GDAT_COLUMN_WIDTH > col.size()) {
      col.insert(col.begin(), GDAT_COLUMN_WIDTH - col.size() + 2, ' ');
    }
    else {
      col = " " + col;
    }
    fout << col;
  }
  fout << "\n";
}


bool CountBuffer::open(bool error_is_fatal) {

  FSUtils::make_dir_for_file_w_multiple_attempts(filename);

  bool write_header = output_format == CountOutputFormat::GDAT;
  if (!open_for_append) {
    // create an empty file so that we know that nothing was stored
    fout.open(filename);
  }
  else {
    // appending is used when restoring a checkpoint
    // opens a new file if the file does not exist; a file that is new or empty
    // gets the header
    std::error_code ec;
    const uintmax_t size = filesystem::file_size(filename, ec);
    if (!ec && size > 0) {
      write_header = false;
    }
    fout.open(filename, std::ofstream::out | std::ofstream::app);
  }

  if (!fout.is_open()) {
    mcell_warn("Could not open file %s for writing.", filename.c_str());
    if (error_is_fatal) {
      mcell_error("Terminating due to error.");
    }
    return false;
  }

  if (write_header) {
    write_gdat_header();
  }
  return true;
}


void CountBuffer::flush_and_close() {

  flush();

  if (fout.is_open()) {
    fout.close();
  }
  else {
    bool ok = open(false);
    if (ok) {
      fout.close();
    }
  }
}

} /* namespace MCell */
