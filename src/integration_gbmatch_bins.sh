#!/usr/bin/env bash
# 100 kb read totals from one GSE100351 *_cpgmeth.bed.gz file. Usage: bash integration_gbmatch_bins.sh FILE OUTDIR
set -euo pipefail
o=$2/$(basename "$1" _cpgmeth.bed.gz).tsv; [ -s "$o" ] && exit 0
zcat "$1" | awk -F'\t' '$1~/^chr[0-9]+$/{gsub(/\047/,"",$4);split($4,a,"/");if(a[2]<=200){k=$1"\t"int($2/100000);s[k]+=a[2]}}END{for(k in s)print k"\t"s[k]}' > "$o.p" && mv "$o.p" "$o"
