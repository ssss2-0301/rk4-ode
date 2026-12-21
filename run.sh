#!/bin/bash
cd ~/rk4
echo '$ pwd'; pwd
echo '$ ls'; ls
echo
echo '$ cat rk4_ode.c'
cat rk4_ode.c
echo
echo '$ gcc -O2 -Wall -o rk4_ode rk4_ode.c -lm'
gcc -O2 -Wall -o rk4_ode rk4_ode.c -lm && echo '(compile OK)'
echo
echo '$ ./rk4_ode | tee result.txt'
./rk4_ode | tee result.txt
echo
echo '$ ls'; ls
