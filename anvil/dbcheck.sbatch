#!/bin/bash
#SBATCH --job-name=bt_dbcheck
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=8:00:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.err
# blast-rs's makeblastdb on every database the dataset builder made with stock
# makeblastdb (not the preformatted 16S): timed (/usr/bin/time -v), then every
# volume file compared with cmp. .nin and .njs embed the build time (to the
# minute), so they are compared with the date masked. One row per database in
# results/dbcheck.tsv. 8 cores = 16 GB for the 2.2 Gb genomes; makeblastdb is
# one thread (both programs).
#
#   sbatch dbcheck.sbatch          (BT_LOCAL=1 bash dbcheck.sbatch locally)
set -euo pipefail
BT_HOME=${BT_HOME:-/anvil/scratch/x-gerhardt/blastrs}
[[ -f $BT_HOME/bt_env.sh ]] || BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
D=$BT_WORK/dbcheck; mkdir -p "$D"
OUT=$BT_RES/dbcheck.tsv
printf 'db\tstock_s\tblastrs_s\tblastrs_maxrss_mb\tfiles\tidentical\tdiffering\n' > "$OUT"
for ok in "$BT_DATA"/db/*/.ok; do
  dir=$(dirname "$ok"); n=$(basename "$dir")
  [[ $n == ncbi16s ]] && continue
  fa=$BT_DATA/fa/$n.fa
  [[ -f $fa ]] || { echo "skip $n: no fa/$n.fa"; continue; }
  # the volume's own -title (the builder uses the db name)
  rm -rf "${D:?}/$n"; mkdir -p "$D/$n"
  /usr/bin/time -v -o "$D/$n.time" "$BT_BRS_BIN/makeblastdb" -dbtype nucl -in "$fa" -out "$D/$n/$n" -title "$n" > "$D/$n.log"
  same=0; diff=(); files=0
  for f in "$dir"/$n.*; do
    b=$(basename "$f"); files=$((files + 1))
    case $b in
      *.dbstats) files=$((files - 1)); continue ;;  # written by the dataset builder, not makeblastdb
      *.nin|*.njs) # build time inside: compare with digits of dates masked
        # the build time and its NUL padding (its length follows the hour's digits)
        if cmp -s <(LC_ALL=C perl -0777 -pe 's/[A-Z][a-z]{2} \d{1,2}, \d{4}  ?\d{1,2}:\d{2} [AP]M\0*/DATE/g; s/"last-updated": "[^"]*"/DATE/g' "$f") \
                  <(LC_ALL=C perl -0777 -pe 's/[A-Z][a-z]{2} \d{1,2}, \d{4}  ?\d{1,2}:\d{2} [AP]M\0*/DATE/g; s/"last-updated": "[^"]*"/DATE/g' "$D/$n/$b"); then
          same=$((same + 1)); else diff+=("$b(date-masked)"); fi ;;
      *) if cmp -s "$f" "$D/$n/$b"; then same=$((same + 1)); else diff+=("$b"); fi ;;
    esac
  done
  st=$(awk -F'\t' -v n="$n" '$1==n{print $2}' "$BT_DATA/logs/makeblastdb_seconds.tsv" 2> /dev/null | tail -1)
  w=$(awk -F': ' '/Elapsed/{n=split($2,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}' "$D/$n.time")
  r=$(awk -F': ' '/Maximum resident/{printf "%.0f", $2/1024}' "$D/$n.time")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$n" "${st:--}" "$w" "$r" "$files" "$same" "${diff[*]:--}" | tee -a "$OUT"
  rm -rf "${D:?}/$n"
done
