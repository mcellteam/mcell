/******************************************************************************
 *
 * Copyright (C) 2026 by
 * The Salk Institute for Biological Studies
 *
 * Use of this source code is governed by an MIT-style
 * license that can be found in the LICENSE file or at
 * https://opensource.org/licenses/MIT.
 *
******************************************************************************/

// Built as C++23 (see src4/CMakeLists.txt).

#include "checkpoint_files.hpp"

#include <algorithm>
#include <cerrno>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <system_error>
#include <vector>

#include <fcntl.h>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

#include "bng/shared_defines.h"

namespace fs = std::filesystem;

namespace MCell {

namespace {

[[noreturn]] void throw_error(const std::string& action, const std::error_code& ec) {
  throw std::runtime_error("Could not " + action + ": " + ec.message() + ".");
}

[[noreturn]] void throw_errno(const std::string& action, const int err) {
  throw_error(action, std::error_code(err, std::generic_category()));
}


#ifndef _WIN32
// fsync of a file or of a folder; EINVAL and EROFS mean that the file system
// cannot sync it (fsync(2))
void sync_path(const std::string& path, const int open_flags, const char* kind) {
  int fd;
  do {
    fd = ::open(path.c_str(), open_flags | O_CLOEXEC);
  } while (fd == -1 && errno == EINTR);
  if (fd == -1) {
    if (errno == ENOENT) {
      return;
    }
    throw_errno(std::string("open ") + kind + " " + path + " to write it to the disk", errno);
  }

  int res;
  do {
    res = ::fsync(fd);
  } while (res == -1 && errno == EINTR);
  const int sync_errno = errno;
  ::close(fd);

  if (res == -1 && sync_errno != EINVAL && sync_errno != EROFS) {
    throw_errno(std::string("write ") + kind + " " + path + " to the disk", sync_errno);
  }
}
#endif


// whether 'path' is 'folder' or is in it; both are canonical
bool is_same_or_inside(const fs::path& path, const fs::path& folder) {
  auto p = path.begin();
  for (auto f = folder.begin(); f != folder.end(); ++f, ++p) {
    if (p == path.end() || *p != *f) {
      return false;
    }
  }
  return true;
}


void delete_tree(const fs::path& path) {
  std::error_code ec;
  fs::remove_all(path, ec);
  if (ec) {
    throw_error("delete " + path.string(), ec);
  }
}


void rename_path(const fs::path& from, const fs::path& to) {
  std::error_code ec;
  fs::rename(from, to, ec);
  if (ec) {
    throw_error("rename " + from.string() + " to " + to.string(), ec);
  }
}


// creates a folder and its missing parent folders, and syncs the parent of each
// folder it creates
void create_folders(const fs::path& folder) {
  if (folder.empty()) {
    return;
  }
  std::error_code ec;
  if (fs::is_directory(folder, ec)) {
    return;
  }
  create_folders(folder.parent_path());
  fs::create_directory(folder, ec);
  if (ec) {
    throw_error("create folder " + folder.string(), ec);
  }
  const fs::path parent = folder.parent_path();
  sync_folder(parent.empty() ? "." : parent.string());
}


// syncs every file and folder in a folder, and the folder itself; symbolic
// links are not followed
void sync_tree(const fs::path& folder) {
  std::error_code ec;
  for (fs::recursive_directory_iterator it(folder, ec), end; !ec && it != end; it.increment(ec)) {
    const fs::file_status st = it->symlink_status(ec);
    if (ec) {
      break;
    }
    if (fs::is_regular_file(st)) {
      sync_file(it->path().string());
    }
    else if (fs::is_directory(st)) {
      sync_folder(it->path().string());
    }
  }
  if (ec) {
    throw_error("read folder " + folder.string(), ec);
  }
  sync_folder(folder.string());
}

} // namespace


#ifndef _WIN32

void sync_file(const std::string& file_name) {
  sync_path(file_name, O_RDONLY, "file");
}


void sync_folder(const std::string& folder) {
  sync_path(folder, O_RDONLY | O_DIRECTORY, "folder");
}

#else

void sync_file(const std::string& file_name) {
  // _commit needs a file opened for writing; without _O_TRUNC nothing is changed
  const int fd = ::_open(file_name.c_str(), _O_WRONLY | _O_BINARY);
  if (fd == -1) {
    if (errno == ENOENT) {
      return;
    }
    throw_errno("open file " + file_name + " to write it to the disk", errno);
  }
  const int res = ::_commit(fd);
  const int sync_errno = errno;
  ::_close(fd);
  if (res != 0) {
    throw_errno("write file " + file_name + " to the disk", sync_errno);
  }
}


void sync_folder(const std::string&) {
  // a folder cannot be opened as a file on Windows; NTFS records the changes of
  // names in its own journal
}

#endif


CheckpointFolderState get_checkpoint_folder_state(
    const std::string& dir, const std::vector<std::string>& checkpoint_files) {

  const fs::path path(dir);
  std::error_code ec;
  const fs::file_status st = fs::status(path, ec);
  if (st.type() == fs::file_type::not_found) {
    return CheckpointFolderState::NONE;
  }
  if (ec) {
    throw_error("read " + dir, ec);
  }
  if (!fs::is_directory(st)) {
    return CheckpointFolderState::OTHER;
  }

  bool replaceable = fs::is_empty(path, ec);
  if (ec) {
    throw_error("read " + dir, ec);
  }
  for (const std::string& name: checkpoint_files) {
    if (!replaceable && fs::is_regular_file(path / name, ec)) {
      replaceable = true;
    }
  }
  if (!replaceable) {
    return CheckpointFolderState::OTHER;
  }

  const fs::path canonical_dir = fs::canonical(path, ec);
  if (ec) {
    throw_error("read " + dir, ec);
  }
  fs::path cwd = fs::current_path(ec);
  if (!ec) {
    cwd = fs::canonical(cwd, ec);
  }
  if (ec) {
    throw_error("read the current working directory", ec);
  }
  if (is_same_or_inside(cwd, canonical_dir)) {
    return CheckpointFolderState::CURRENT_FOLDER;
  }
  return CheckpointFolderState::REPLACEABLE;
}


void save_checkpoint_folder(
    const std::string& dir, const std::function<void(const std::string& tmp_dir)>& write_files) {

  fs::path final_dir = fs::path(dir).lexically_normal();
  if (!final_dir.has_filename()) {
    final_dir = final_dir.parent_path();
  }
  const std::string name = final_dir.filename().string();
  if (name.empty() || name == "." || name == "..") {
    throw std::runtime_error("Internal error: " + dir + " cannot be the folder of a checkpoint.");
  }
  const fs::path parent = final_dir.parent_path();
  const fs::path tmp_dir = parent / (".tmp_" + name);
  const fs::path old_dir = parent / (".old_" + name);

  // 1.
  delete_tree(tmp_dir);
  delete_tree(old_dir);
  create_folders(parent);

  // 2.
  std::error_code ec;
  fs::create_directory(tmp_dir, ec);
  if (ec) {
    throw_error("create folder " + tmp_dir.string(), ec);
  }
  write_files(tmp_dir.string());

  // 3.
  sync_tree(tmp_dir);

  // 4.
  const fs::file_status st = fs::symlink_status(final_dir, ec);
  if (ec && st.type() != fs::file_type::not_found) {
    throw_error("read " + final_dir.string(), ec);
  }
  if (fs::exists(st)) {
    rename_path(final_dir, old_dir);
  }
  rename_path(tmp_dir, final_dir);
  sync_folder(parent.empty() ? "." : parent.string());

  // 5. the new checkpoint is complete under its name, so a replaced folder that
  // cannot be deleted is only reported: e.g. a write-protected folder in a
  // writable parent, which the rename could move, or on NFS a folder with a file
  // that a process of this machine holds open
  fs::remove_all(old_dir, ec);
  if (ec) {
    warns() << "Checkpoint saved into " << dir << ", but the checkpoint it replaced could not be deleted (" <<
        ec.message() << ") and stays in " << old_dir.string() << ". The next save into " << dir <<
        " deletes it first and fails if it still cannot.\n";
  }
}


bool get_file_size(const std::string& file_name, std::uint64_t& size) {
  std::error_code ec;
  const fs::file_status st = fs::status(file_name, ec);
  if (st.type() == fs::file_type::not_found) {
    return false;
  }
  if (ec) {
    throw_error("read " + file_name, ec);
  }
  size = fs::file_size(file_name, ec);
  if (ec) {
    throw_error("read the size of " + file_name, ec);
  }
  return true;
}


void truncate_file(const std::string& file_name, const std::uint64_t size) {
  std::error_code ec;
  fs::resize_file(file_name, size, ec);
  if (ec) {
    throw_error("cut " + file_name + " back to " + std::to_string(size) + " bytes", ec);
  }
}


void delete_file(const std::string& file_name) {
  std::error_code ec;
  fs::remove(file_name, ec);
  if (ec) {
    throw_error("delete " + file_name, ec);
  }
}


void copy_file_start(const std::string& from, const std::string& to, const std::uint64_t size) {
  const std::string action = "copy the first " + std::to_string(size) + " bytes of " + from + " to " + to;
  const fs::path to_path(to);
  if (to_path.has_parent_path()) {
    std::error_code ec;
    fs::create_directories(to_path.parent_path(), ec);
    if (ec) {
      throw_error(action, ec);
    }
  }
  std::ifstream in(from, std::ios::binary);
  std::ofstream out(to, std::ios::binary | std::ios::trunc);
  std::vector<char> buffer(1 << 16);
  std::uint64_t left = size;
  while (in && out && left > 0) {
    in.read(buffer.data(), static_cast<std::streamsize>(std::min<std::uint64_t>(left, buffer.size())));
    out.write(buffer.data(), in.gcount());
    left -= static_cast<std::uint64_t>(in.gcount());
  }
  out.close();
  if (left > 0 || !out) {
    throw std::runtime_error("Could not " + action + ".");
  }
}

} // namespace MCell
