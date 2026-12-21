#!/bin/bash
# 啟動網頁 <-> Cygwin64 橋接：先用 Numerical Recipes 編譯兩題的 Fortran 程式，再啟動 bridge
cd ~/rk4/bridge
echo '$ gfortran -fdefault-real-8 -std=legacy -o ../q1/gaussj_main ../q1/gaussj_main.f ../N_Recipe/gaussj.f'
gfortran -fdefault-real-8 -std=legacy -o ../q1/gaussj_main ../q1/gaussj_main.f ../N_Recipe/gaussj.f || exit 1
echo '$ gfortran -fdefault-real-8 -std=legacy -o ../q2/rk_ode ../q2/rk_ode.f ../N_Recipe/rkdumb.f ../N_Recipe/rk4.f'
gfortran -fdefault-real-8 -std=legacy -o ../q2/rk_ode ../q2/rk_ode.f ../N_Recipe/rkdumb.f ../N_Recipe/rk4.f || exit 1
echo '$ gcc -O2 -Wall -o bridge bridge.c'
gcc -O2 -Wall -o bridge bridge.c || exit 1
echo '$ ./bridge'
./bridge
