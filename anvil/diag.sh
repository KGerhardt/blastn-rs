#!/bin/bash
# The timing summary of finished blast-rs runs (BLAST_RS_TIMING lines), plus
# their runs.tsv wall/CPU/RSS.
#   threads runs (bt bl bw bq): the summary lines of err.txt (per-part lines
#     left out) and the five slowest parts;
#   partition runs (bp bwp): one line per partition process (wall, CPU,
#     max RSS, parts, units/traceback seconds, the sizing line), then the
#     slowest partition's summary lines.
#
#   bash diag.sh w10 bt 16            one run
#   bash diag.sh w10 bt               every N of that way
#   bash diag.sh w05 "bp bwp" 64      several ways
#   bash diag.sh w10                  every blast-rs threads run of w10 (bt, bl, bw)
#   (BT_LOCAL=1 for the dry run's root)
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
WID=${1:?usage: bash diag.sh WID [WAY... [N]]}; WAYS=${2:-"bt bl bw"}; NS=${3:-}
shopt -s nullglob

summary() { # FILE: the summary timing lines (no per-part lines)
  grep -E '^timing ' "$1" | grep -v -E '^timing part [0-9]' | head -60 || true
}
phase() { # FILE NAME: a phase's seconds
  awk -v k="$2" '$1 == "timing" && $2 == k && $4 == "s" {print $3; exit}' "$1"
}
tv() { # FILE KEY: a /usr/bin/time -v value
  awk -F': ' -v k="$2" 'index($0, k) {print $2; exit}' "$1" | tr -d ' \t'
}
secs() { # h:mm:ss or m:ss.xx -> seconds
  awk -F: '{ s = 0; for (i = 1; i <= NF; i++) s = s * 60 + $i; printf "%.1f", s }' <<< "$1"
}

for way in $WAYS; do
  dirs=()
  if [[ -n $NS ]]; then dirs=("$BT_RUNS/$WID/${way}_$NS"); else dirs=("$BT_RUNS/$WID/${way}"_*); fi
  for d in "${dirs[@]}"; do
    [[ -d $d ]] || { echo "== $(basename "$d"): no run directory"; continue; }
    echo "== $WID $(basename "$d")"
    [[ -f $d/row.tsv ]] && awk -F'\t' -v h="$(head -1 "$BT_RES/runs.tsv")" 'BEGIN{n=split(h,c,"\t")}
      {for(i=1;i<=n;i++) v[c[i]]=$i}
      END{printf "row: exit %s wall %s s user %s s sys %s s maxrss %.1f GB peak PSS %.1f GB host %s\n", v["exit"], v["wall_s"],
          v["user_s"], v["sys_s"], v["maxrss_kb"]/1048576, v["peak_pss_kb"]/1048576, v["host"]}' "$d/row.tsv"
    if [[ -f $d/err.txt ]]; then
      summary "$d/err.txt"
      np=$(grep -c -E '^timing part [0-9]' "$d/err.txt" || true)
      echo "(per-part lines: $np)"
      grep -E '^timing part [0-9]' "$d/err.txt" | sort -t' ' -k15,15gr 2> /dev/null | head -5 | sed 's/^/slowest: /' || true
      # memory (parts lines with prelim_mb/heap_mb): the largest preliminary
      # hit lists, and RSS against the heap in use at the highest RSS
      if grep -q -m1 'prelim_mb' "$d/err.txt"; then
        grep -E '^timing part [0-9]' "$d/err.txt" | sort -t' ' -k21,21gr 2> /dev/null | head -5 | sed 's/^/prelim: /' || true
        grep -E '^timing part [0-9]' "$d/err.txt" | sort -t' ' -k19,19gr 2> /dev/null | head -3 | sed 's/^/rss: /' || true
      fi
      grep -v -E '^timing ' "$d/err.txt" | tail -5 | sed 's/^/stderr: /'
    elif compgen -G "$d/err.part*" > /dev/null; then
      printf '%-8s %8s %8s %8s %6s %8s %8s  %s\n' part wall_s user_s rss_MB parts units_s tback_s sizing
      worst=""; wmax=-1
      for e in "$d"/err.part*; do
        p=${e##*/err.}; t=$d/time.$p
        w=-; u=-; m=-
        if [[ -f $t ]]; then
          w=$(secs "$(tv "$t" 'Elapsed (wall clock) time (h:mm:ss or m:ss)')")
          u=$(tv "$t" 'User time (seconds)'); m=$(( $(tv "$t" 'Maximum resident set size (kbytes)') / 1024 ))
        fi
        np=$(grep -c -E '^timing part [0-9]' "$e" || true)
        sz=$(grep -m1 '^timing sizing' "$e" | sed 's/^timing sizing //' || true)
        printf '%-8s %8s %8s %8s %6s %8s %8s  %s\n' "${p#part}" "$w" "$u" "$m" "$np" "$(phase "$e" units)" \
          "$(phase "$e" traceback)" "${sz:--}"
        if [[ $w != - ]] && awk -v a="$w" -v b="$wmax" 'BEGIN{exit !(a > b)}'; then wmax=$w; worst=$e; fi
      done
      if [[ -n $worst ]]; then
        echo "-- slowest partition: ${worst##*/err.} ($wmax s)"
        summary "$worst"
      fi
    else
      echo "(no err.txt or err.part*)"
    fi
  done
done
