#!/bin/bash
echo "NODE: $(hostname)"
grep -m1 "model name" /proc/cpuinfo
grep -m1 "flags" /proc/cpuinfo | tr ' ' '\n' | grep -cE "avx512" | xargs echo "avx512 flags:"
echo "--- resolved libs ---"
ldd /mnt/users/kotssvasiliou/DecoratedGraphene/ALF_Projects/Prog/ALF.out | grep -iE "mkl|imf|svml|irc|iomp|blas|lapack"
