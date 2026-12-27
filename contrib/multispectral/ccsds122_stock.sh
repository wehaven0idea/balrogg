#!/bin/bash
# ccsds122_stock.sh W H bits signed files... : unmodified CCSDS 122 coder on 16-bit images; prints total bytes, checks decode
W=$1;H=$2;B=$3;G=$4;shift 4;t=0
for f in "$@"; do ${BPE:-bpe} -e $f -o $f.bpe -w $W -h $H -b $B -g $G -t 1 -s ${SEG:-1024} >/dev/null 2>&1; ${BPE:-bpe} -d $f.bpe -o ${f%.img}.dec >/dev/null 2>&1; cmp -s $f ${f%.img}.dec || echo "MISMATCH $f"; t=$((t+$(stat -c %s $f.bpe))); done; echo $t
