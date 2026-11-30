# 检测器与复用寿命

每批在独立源码快照和全新构建目录中分别运行 GCC Release、Clang ASan+UBSan（启用 LSan）、独立 TSan 和 Valgrind Memcheck。三批的四种构建各自通过 28、29、30 项 CTest。三批故意泄漏 79 字节、竞争及干净对照均按预期退出。

每批在同一进程完成 1000 轮，终批 FD 为 4，线程为 1，RSS 从 20840 到 23084 KiB，PSS 从 12693 到 13023 KiB。终批退出时 Memcheck 未发现错误及丢失分配。

另运行每轮一次成功 prepare 和一次非法 SNP 的失败清理，共 1000 轮。FD、线程全程为 4、1，RSS 从 11964 到 11972 KiB。另用 Memcheck 重放，直接、间接、可能丢失均为 0。

[每批检测](debug.tsv) · [最终检测器阳性和阴性](debug3/controls/summary.tsv) · [寿命采样](debug3/lifetime.tsv) · [prepare 采样](setup-lifetime.tsv) · [prepare Memcheck](setup-memcheck.log)
