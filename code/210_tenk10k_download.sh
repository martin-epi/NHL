#!/bin/bash
# common_all_cis_pvalues_100kb.zip from Zenodo 18221260, 48 resumable byte ranges, 6 at a time; joined and checked against the Zenodo MD5
D="/path/to/project/results/external/tenk10k_v2"; cd "$D" && mkdir -p parts; F=common_all_cis_pvalues_100kb.zip; SZ=16559137990; N=48; S=$(( (SZ + N - 1) / N ))
export U=https://zenodo.org/api/records/18221260/files/$F/content SZ S
get() { a=$(( $1 * S )); e=$(( a + S - 1 )); [ $e -ge $SZ ] && e=$(( SZ - 1 )); w=$(( e - a + 1 )); p=$(printf parts/%02d $1)
  for t in $(seq 1 60); do h=$(stat -c %s $p 2>/dev/null || echo 0); [ $h -eq $w ] && return 0; [ $h -gt $w ] && rm $p && h=0
    c=$(curl -sL --speed-limit 20000 --speed-time 60 -r $((a+h))-$e -w "%{http_code}" -o $p.new $U); [ "$c" = 206 ] && cat $p.new >> $p; rm -f $p.new; [ "$c" = 429 ] && sleep 60; sleep 2; done; echo "part $1 failed"; return 1; }
export -f get; seq 0 $((N-1)) | xargs -P 6 -I{} bash -c 'get {}' || exit 1
cat parts/?? > $F && md5sum $F && [ "$(md5sum < $F | cut -c1-32)" = dd54714b2effb91160ac171ccb941534 ] && rm -r parts && echo MD5_OK
