#!/bin/bash
set -eo pipefail
host=$(hostname -s)
{
  date -Is
  hostname
  lscpu
  numactl --hardware
  df -h /dev/shm "$PWD"
  free -h
  if command -v ibv_devinfo >/dev/null;then ibv_devinfo |grep -E 'hca_id|state:|link_layer:' || :;fi
} >"$CASE/node-$host.txt"
lscpu -p=CPU,SOCKET,CORE,NODE >"$CASE/cpus-$host.csv"
awk -F, '!/^#/ {seen[$2"-"$3]++; count[$4]++; n++} END {exit !(n==48 && length(seen)==48 && count[0]==24 && count[1]==24)}' "$CASE/cpus-$host.csv"
# The NC-E zones expose different brand strings for family 6 model 85.
# Both arms use this exact allocation, including placement and CPU masks.
for field in '^CPU family: +6$' '^Model: +85$' '^Socket\(s\): +2$' '^Thread\(s\) per core: +1$' \
             ' avx2 ' ' avx512f ' ' avx512cd ' ' avx512bw ' ' avx512dq ' ' avx512vl '; do
    grep -Eq "$field" "$CASE/node-$host.txt"
done
test "$(nproc)" = 48
# Read and verify all four input files on each host before the timed runs.
python3 - "$CASE/check-$host.txt" <<'PY'
import sys,hashlib
with open(sys.argv[1],'w') as f:
    for line in open('db.sha256'):
        expect,path=line.split()
        h=hashlib.sha256()
        with open(path,'rb') as raw:
            for block in iter(lambda: raw.read(8<<20),b''):
                h.update(block)
        if h.hexdigest()!=expect: raise ValueError('Input digest mismatch '+path)
        print(line.strip(),file=f,flush=True)
PY
echo "Node ready $host $(date -Is)"
