// Positive controls run as separate processes from the tested program.
#include <climits>
#include <cstdlib>
#include <cstring>
__attribute__((noinline)) void exercise(const char *mode) {
  auto *p = static_cast<char *>(std::malloc(79));
  volatile int n = 79;
  volatile int max_int = INT_MAX;
  if (std::strcmp(mode, "undefined") == 0)
    max_int += n;
  volatile char *bytes = p;
  bytes[std::strcmp(mode, "address") == 0 ? n : 0] = 1;
  if (std::strcmp(mode, "leak") != 0)
    std::free(p);
}
int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  exercise(argv[1]);
}
