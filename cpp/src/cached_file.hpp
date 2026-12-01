#pragma once
#include "core.hpp"
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace fsb {
// Each stream opens its own file position on this pinned inode. Renaming a
// cache directory cannot redirect an existing operator to a different file.
class CachedFile {
public:
  explicit CachedFile(const fs::path &name, bool directory = false)
      : fd(open(name.c_str(),
                O_RDONLY | O_CLOEXEC | (directory ? O_DIRECTORY : 0))) {
    require(fd >= 0, "cannot open cache payload: " + name.string());
    if (fstat(fd, &original) != 0 ||
        !(directory ? S_ISDIR(original.st_mode) : S_ISREG(original.st_mode))) {
      close(fd);
      throw std::runtime_error("invalid cache payload: " + name.string());
    }
  }
  ~CachedFile() { close(fd); }
  CachedFile(const CachedFile &) = delete;
  CachedFile &operator=(const CachedFile &) = delete;
  fs::path path() const {
    return fs::path("/proc/self/fd") / std::to_string(fd);
  }
  void validate() const {
    struct stat now{};
    require(fstat(fd, &now) == 0 && now.st_size == original.st_size &&
                now.st_mtim.tv_sec == original.st_mtim.tv_sec &&
                now.st_mtim.tv_nsec == original.st_mtim.tv_nsec &&
                now.st_ctim.tv_sec == original.st_ctim.tv_sec &&
                now.st_ctim.tv_nsec == original.st_ctim.tv_nsec,
            "cached feature payload changed during operator lifetime");
  }

private:
  int fd;
  struct stat original{};
};
} // namespace fsb
