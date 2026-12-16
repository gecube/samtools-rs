#!/bin/zsh
# minibwa-tune.zsh: runs `minibwa map` (GenACGT's arguments) over a grid of the port's memory settings and prints
# wall time, CPU time and peak RSS per run. Every run's SAM (minus @PG) must hash the same as the first run's: the
# settings change memory and speed, never the output. At the end it prints, per thread count, the fastest setting
# and the leanest one within 5% of its wall time, as lines for PROFILES in src/minibwa/opt.rs.
#
#   scripts/minibwa-tune.zsh -b target/release/minibwa -x REF.fa -1 R1.fq.gz -2 R2.fq.gz \
#       [-t "8 12"] [-K 50m] [-n RUNS] [KNOB=V1,V2,...]...
#
# KNOB is mem, profile, kcache, inflight, fmt-chunk, read-ahead or out-buf (minibwa map's --KNOB). Every combination
# of the listed values is run, -n times each (default 1; the median is shown), interleaved. A knob not listed keeps
# its default (--mem=2). Each run writes no SAM to disk: it is hashed as it comes.
emulate -L zsh
setopt pipe_fail
bin=target/release/minibwa idx= r1= r2= threads=(8) K=50m runs=1
knobs=() vals=()
while (( $# )); do
  case $1 in
    -b) bin=$2; shift 2 ;;
    -x) idx=$2; shift 2 ;;
    -1) r1=$2; shift 2 ;;
    -2) r2=$2; shift 2 ;;
    -t) threads=(${=2}); shift 2 ;;
    -K) K=$2; shift 2 ;;
    -n) runs=$2; shift 2 ;;
    *=*) knobs+=(${1%%=*}); vals+=(${1#*=}); shift ;;
    *) print -u2 "unknown argument: $1"; return 1 ;;
  esac
done
if [[ -z $idx || -z $r1 || -z $r2 ]]; then print -u2 "usage: $0 -b BIN -x IDX -1 R1 -2 R2 [-t \"8 12\"] [-K 50m] [-n RUNS] [KNOB=V1,V2]..."; return 1; fi
for k in $knobs; do
  case $k in mem|profile|kcache|inflight|fmt-chunk|read-ahead|out-buf) ;; *) print -u2 "unknown knob: $k"; return 1 ;; esac
done

# the grid: every combination of the knob values, as option strings
combos=("")
for (( i = 1; i <= $#knobs; i++ )); do
  next=()
  for c in "${combos[@]}"; do
    for v in ${(s:,:)vals[i]}; do next+=("$c --${knobs[i]}=$v"); done
  done
  combos=($next)
done

tmp=$(mktemp -d -t minibwa-tune)
trap "rm -rf ${(q)tmp}" EXIT
ref= results=()
for (( r = 1; r <= runs; r++ )); do
  for t in $threads; do
    for c in "${combos[@]}"; do
      /usr/bin/time -l $bin map -t $t -Y -K $K ${=c} -R '@RG\tID:tune\tSM:tune' $idx $r1 $r2 2> $tmp/err \
        | grep -v '^@PG' | shasum -a 256 | cut -c1-16 > $tmp/hash
      h=$(< $tmp/hash)
      if [[ -z $ref ]]; then ref=$h; fi
      if [[ $h != $ref ]]; then print -u2 "OUTPUT CHANGED with -t $t$c: $h, first run $ref"; return 1; fi
      line=$(awk '/ real /{w=$1;u=$3;s=$5} /maximum resident/{m=$1/1048576} END{printf "%s %.2f %.0f", w, u+s, m}' $tmp/err)
      results+=("$t|${c# }|$line")
    done
  done
done

# medians per (threads, setting)
print -l -- $results | awk -F'|' '
  { split($3, x, " "); k = $1 "|" $2; w[k] = w[k] " " x[1]; c[k] = c[k] " " x[2]; m[k] = m[k] " " x[3]; if (!(k in seen)) { seen[k] = 1; order[++n] = k } }
  function med(s,   a, i, j, t, q) { q = split(s, a, " "); for (i = 1; i <= q; i++) for (j = i + 1; j <= q; j++) if (a[j] + 0 < a[i] + 0) { t = a[i]; a[i] = a[j]; a[j] = t }; return a[int((q + 1) / 2)] }
  END {
    printf "%-4s %-58s %8s %8s %8s\n", "-t", "settings", "wall s", "CPU s", "RSS MB"
    for (i = 1; i <= n; i++) { k = order[i]; split(k, p, "|"); printf "%-4s %-58s %8.2f %8.2f %8d\n", p[1], (p[2] == "" ? "(default)" : p[2]), med(w[k]), med(c[k]), med(m[k]) }
  }' > $tmp/table
cat $tmp/table
print "\nSAM (minus @PG) of every run: $ref"

# suggested PROFILES lines: knobs not in the setting take --mem=2's values
print "\nSuggested PROFILES entries (src/minibwa/opt.rs; set the name, min_mem_gb and min_pcores):"
tail -n +2 $tmp/table | awk '
  function knob(s, name, dflt,   r) { r = dflt; if (match(s, "--" name "=[^ ]+")) r = substr(s, RSTART + length(name) + 3, RLENGTH - length(name) - 3); return r }
  function size(v) { if (v ~ /[kK]$/) return int(v) * 1024; if (v ~ /[mM]$/) return int(v) * 1048576; if (v ~ /[gG]$/) return int(v) * 1073741824; return int(v) }
  function line(tag, s,   kc, inf, fc, ra, ob) {
    if (s ~ /--mem=|--profile=/) { printf "    // %s: %s (a --mem or --profile run: spell its knobs out to get a line)\n", tag, s; return }
    kc = knob(s, "kcache", 11); inf = knob(s, "inflight", 3); fc = knob(s, "fmt-chunk", 1024); ra = size(knob(s, "read-ahead", "8m")); ob = size(knob(s, "out-buf", "1m"))
    printf "    (\"NAME\", MIN_MEM_GB, MIN_PCORES, MemOpt { kcache: %d, inflight: %d, fmt_chunk: %d, read_ahead: %d, out_buf: %d }), // %s\n", kc, inf, fc, ra, ob, tag
  }
  { t = $1; w = $(NF - 2); m = $NF; s = $0; sub(/^[^ ]+ +/, "", s); sub(/ +[0-9.]+ +[0-9.]+ +[0-9]+$/, "", s); if (s == "(default)") s = ""
    n[t]++; S[t, n[t]] = s; W[t, n[t]] = w; M[t, n[t]] = m }
  END {
    for (t in n) {
      b = 1; for (i = 2; i <= n[t]; i++) if (W[t, i] < W[t, b]) b = i
      l = b; for (i = 1; i <= n[t]; i++) if (W[t, i] <= 1.05 * W[t, b] && M[t, i] < M[t, l]) l = i
      line("-t " t " fastest, " W[t, b] " s, " M[t, b] " MB", S[t, b])
      line("-t " t " leanest within 5%, " W[t, l] " s, " M[t, l] " MB", S[t, l])
    }
  }'
