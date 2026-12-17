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

#ifndef SRC4_CHECKPOINT_FILES_HPP_
#define SRC4_CHECKPOINT_FILES_HPP_

// The files and folders of checkpoints: a checkpoint folder gets its name only
// when it is complete, and what a save writes survives a crash of the process
// or of the machine. Also the operations on the count files that a resume needs.
//
// Every error throws std::runtime_error, with a message that names the file or
// folder; only a folder that a save replaced and cannot delete is reported as a
// warning (save_checkpoint_folder).

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace MCell {

/// writes a file's data to the disk (fsync), so that it survives a crash of the
/// machine; does nothing when the file doesn't exist, or when its file system
/// cannot sync it
void sync_file(const std::string& file_name);

/// the same as sync_file for the entries of a folder: the names of the files and
/// folders in it
void sync_folder(const std::string& folder);


/// what a save into an existing folder that the user named would replace
/// (Model.save_checkpoint and Model.schedule_checkpoint with custom_dir)
enum class CheckpointFolderState {
  NONE,           ///< nothing exists with this name
  REPLACEABLE,    ///< an empty folder, or a folder with one of the checkpoint files
  CURRENT_FOLDER, ///< such a folder, but it is the current working directory or contains it
  OTHER           ///< anything else, which a save must not replace
};

/// checkpoint_files: the names of files that only a checkpoint folder has
CheckpointFolderState get_checkpoint_folder_state(
    const std::string& dir, const std::vector<std::string>& checkpoint_files);


/// Saves a checkpoint into 'dir' so that a crash leaves under that name the
/// checkpoint that was there, or the new one, complete, or nothing; the latest
/// checkpoint that is complete is then the one that Python's
/// run_utils.get_last_checkpoint_dir finds:
/// 1. `.tmp_<name>` and `.old_<name>` next to 'dir', left by a save that crashed or
///    that could not delete `.old_<name>`, are deleted, and missing parent folders
///    are created;
/// 2. write_files writes the checkpoint's files into `.tmp_<name>`, whose path it gets;
/// 3. each file in `.tmp_<name>`, and the folder itself, are synced;
/// 4. an existing 'dir' is renamed to `.old_<name>`, `.tmp_<name>` is renamed to
///    'dir', and their parent folder is synced;
/// 5. `.old_<name>` is deleted; when it cannot be, a warning says so, and the save
///    is done all the same.
///
/// The caller decides whether an existing 'dir' may be replaced.
void save_checkpoint_folder(
    const std::string& dir, const std::function<void(const std::string& tmp_dir)>& write_files);


/// the size of a file; false when it doesn't exist
bool get_file_size(const std::string& file_name, std::uint64_t& size);

/// cuts a file back to its first 'size' bytes
void truncate_file(const std::string& file_name, const std::uint64_t size);

/// deletes a file
void delete_file(const std::string& file_name);

/// writes the first 'size' bytes of 'from' into 'to', which it creates or replaces,
/// with its folders; a run resumed with another seed starts its count files with
/// the rows of the checkpoint's seed
void copy_file_start(const std::string& from, const std::string& to, const std::uint64_t size);

} // namespace MCell

#endif // SRC4_CHECKPOINT_FILES_HPP_
