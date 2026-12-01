#include <chrono>
#include <iostream>
#include <sched.h>
#include <string>
#include <sys/syscall.h>
#include <thread>
#include <unistd.h>
int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "usage: join REPEATS\n";
    return 2;
  }
  const int repeats = std::stoi(argv[1]);
  if (repeats <= 0)
    return 2;
  cpu_set_t cpus;
  sched_getaffinity(0, sizeof(cpus), &cpus);
  int first = -1, last = -1;
  for (int i = 0; i < CPU_SETSIZE; ++i)
    if (CPU_ISSET(i, &cpus)) {
      if (first < 0)
        first = i;
      last = i;
    }
  auto bind = [](int cpu) {
    cpu_set_t m;
    CPU_ZERO(&m);
    CPU_SET(cpu, &m);
    if (sched_setaffinity(0, sizeof(m), &m) != 0)
      std::terminate();
  };
  bind(first);
  int transient = 0, persistent = 0;
  for (int i = 0; i < repeats; ++i) {
    pid_t tid = -1;
    std::thread([&] {
      bind(last);
      tid = syscall(SYS_gettid);
    }).join();
    auto path = "/proc/self/task/" + std::to_string(tid);
    if (access(path.c_str(), F_OK) != 0)
      continue;
    ++transient;
    auto t = std::chrono::steady_clock::now();
    while (access(path.c_str(), F_OK) == 0 &&
           std::chrono::steady_clock::now() - t <
               std::chrono::milliseconds(100))
      std::this_thread::yield();
    auto us = std::chrono::duration_cast<std::chrono::microseconds>(
                  std::chrono::steady_clock::now() - t)
                  .count();
    if (access(path.c_str(), F_OK) == 0)
      ++persistent;
    if (transient <= 8)
      std::cout << i << "\t" << tid << "\t" << us << "\n";
  }
  std::cout << "repetitions=" << argv[1] << " first=" << first
            << " last=" << last << " transient=" << transient
            << " persistent=" << persistent << "\n";
  return persistent == 0 ? 0 : 1;
}
