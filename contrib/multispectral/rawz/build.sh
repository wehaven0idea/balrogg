#!/bin/bash
# build.sh model | sim [BW AW] | synth [BW AW] | pnr CHIPDB [BW AW MHZ SEED] [LUTMUL|NOMUL]     (needs verilator, yosys, nextpnr-xilinx)
set -e; cd "$(dirname "$0")"; mkdir -p out; cmd=$1; shift || true
case $cmd in
 model) g++ -O3 -march=native rawz.cpp -o out/rawz;;
 sim) B=${1:-2}; A=${2:-14}; verilator --cc --exe --build -O3 --x-assign fast -Wno-fatal -Wno-WIDTH -GBW=$B -GAW=$A -CFLAGS "-O2 -DBWP=$B -I$PWD" --Mdir out/sim$B rawz.v rawz_tb.cpp;; # run from this folder: out/simN/Vrawz raw ZxHxW out [stall% frames]
 synth) B=${1:-2}; A=${2:-14}; yosys -q -p "read_verilog rawz.v; chparam -set AW $A -set BW $B rawz; synth_xilinx -family xc7 -flatten -abc9 -top rawz; tee -o out/synth$B.txt stat"; cat out/synth$B.txt;;
 pnr) C=$1; B=${2:-2}; A=${3:-14}; F=${4:-150}; N=${5:-1}; M=${6:-LUTMUL}; # this tool has no registered DSP48: LUTMUL = multipliers in logic, NOMUL = left out
  yosys -q -p "read_verilog -DRAWZ_$M rawz.v wrap.v; chparam -set AW $A -set BW $B wrap; synth_xilinx -nodsp -family xc7 -flatten -abc9 -top wrap; delete t:\$scopeinfo; write_json out/w.json"
  nextpnr-xilinx --chipdb $C --xdc wrap.xdc --json out/w.json --freq $F --seed $N --timing-allow-fail --fasm out/w.fasm 2>&1 | grep -E "Max freq|LUTX|FFX|RAMB36E1_|ERROR";;
esac
