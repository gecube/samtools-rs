#!/bin/zsh
# minibwa-ab.zsh: is a change to minibwa map slower? Runs two binaries, the PR's base (-a) and the PR (-b), in turn on
# the same index and reads under /usr/bin/time -l, and prints per index the medians of wall time, CPU time, cycles,
# instructions and peak RSS, with the PR's change against the base. Every run's SAM (minus @PG) must hash the same.
#
#   scripts/minibwa-ab.zsh -a BASE_BIN -b PR_BIN -x IDX [-x IDX2]... -1 R1.fq -2 R2.fq [-t 14] [-K 50m] [-n 3] [-w 1] [-- MAP_ARGS...]
#
# IDX is the index prefix map takes (IDX.mbw, IDX.l2b). -w runs (default 1) of each binary go first and are not
# counted: the first run after a while is slower (on a busy 24 GB Mac 25% more cycles). Rounds alternate the order
# (base, PR; then PR, base), so a change in the machine's load falls on both. Wall time and cycles count as slower
# when the PR's median is worse than the base's by more than the base's own spread (max - min) and by at least 1%;
# peak RSS when it is 5% higher. Under 3 runs each there is no verdict, only the numbers. Instructions retired are
# printed as a steadier witness than time on a busy machine (about 1% between runs: threads that wait spin); they
# decide nothing alone (prefetches add instructions and save cycles).
# Exit status: 1 if the SAM differs or anything is slower, 2 on bad arguments.
# macOS only (cycles and instructions come from its /usr/bin/time -l).
emulate -L zsh
setopt pipe_fail
a= b= idxs=() r1= r2= t=14 K=50m n=3 warm=1 extra=()
while (( $# )); do
  case $1 in
    -a) a=$2; shift 2 ;;
    -b) b=$2; shift 2 ;;
    -x) idxs+=($2); shift 2 ;;
    -1) r1=$2; shift 2 ;;
    -2) r2=$2; shift 2 ;;
    -t) t=$2; shift 2 ;;
    -K) K=$2; shift 2 ;;
    -n) n=$2; shift 2 ;;
    -w) warm=$2; shift 2 ;;
    --) shift; extra=("$@"); break ;;
    *) print -u2 "unknown argument: $1"; exit 2 ;;
  esac
done
if [[ -z $a || -z $b || -z $r1 || -z $r2 || $#idxs -eq 0 ]]; then
  print -u2 "usage: $0 -a BASE_BIN -b PR_BIN -x IDX [-x IDX2]... -1 R1 -2 R2 [-t 14] [-K 50m] [-n 3] [-w 1] [-- MAP_ARGS...]"
  exit 2
fi
[[ $OSTYPE == darwin* ]] || { print -u2 "macOS only: cycles and instructions come from its /usr/bin/time -l"; exit 2 }

tmp=$(mktemp -d -t minibwa-ab)
trap "rm -rf ${(q)tmp}" EXIT
bad=0
for idx in $idxs; do
  # the index into the page cache first, so that the first run does not pay for the disk
  cat $idx.mbw $idx.l2b > /dev/null || exit 2
  ref= rows=()
  for (( r = 1 - warm; r <= n; r++ )); do
    order=(a b)
    (( r % 2 == 0 )) && order=(b a)
    for w in $order; do
      bin=${(P)w}
      if [[ $w == a ]]; then who=base; else who=PR; fi
      load=$(sysctl -n vm.loadavg | awk '{print $2}')
      /usr/bin/time -l $bin map -t $t -Y -K $K $extra $idx $r1 $r2 2> $tmp/err \
        | grep -v '^@PG' | shasum -a 256 | cut -c1-16 > $tmp/hash
      h=$(< $tmp/hash)
      [[ -z $ref ]] && ref=$h
      if [[ $h != $ref ]]; then
        print -u2 "SAM DIFFERS: $who, round $r on ${idx:t}: $h, first run $ref"
        exit 1
      fi
      line=$(awk '/ real /{w = $1; c = $3 + $5} /maximum resident/{m = $1 / 1048576}
                  /instructions retired/{i = $1 / 1e9} /cycles elapsed/{y = $1 / 1e9}
                  END {printf "%.2f %.2f %.3f %.3f %.0f", w, c, y, i, m}' $tmp/err)
      if (( r < 1 )); then
        printf "  %s warm-up  %-4s load %5s  wall/CPU/cycles G/instr G/RSS MB: %s\n" ${idx:t} $who $load "$line"
        continue
      fi
      printf "  %s round %d %-4s load %5s  wall/CPU/cycles G/instr G/RSS MB: %s\n" ${idx:t} $r $who $load "$line"
      rows+=("$who $line")
    done
  done
  print -l -- $rows | awk -v idx=${idx:t} -v n=$n -v hash=$ref '
    function sort(s, a,   q, i, j, t) { q = split(s, a, " "); for (i = 1; i <= q; i++) for (j = i + 1; j <= q; j++) if (a[j] + 0 < a[i] + 0) { t = a[i]; a[i] = a[j]; a[j] = t }; return q }
    function med(s,   a, q) { q = sort(s, a); return q % 2 ? a[(q + 1) / 2] : (a[q / 2] + a[q / 2 + 1]) / 2 }
    function spread(s,   a, q) { q = sort(s, a); return a[q] - a[1] }
    { for (k = 2; k <= 6; k++) v[$1, k] = v[$1, k] " " $k }
    END {
      split("wall s|CPU s|cycles G|instr G|RSS MB", name, "|")
      printf "\n%s: %d runs each, SAM (minus @PG) the same in all: %s\n", idx, n, hash
      printf "%-10s %10s %10s %8s  %s\n", "", "base", "PR", "change", "verdict"
      bad = 0
      for (k = 2; k <= 6; k++) {
        mb = med(v["base", k]); mp = med(v["PR", k]); ch = mb ? 100 * (mp - mb) / mb : 0
        if (n < 3 && (k == 2 || k == 4 || k == 6)) vd = "no verdict under 3 runs"
        else if (k == 2 || k == 4) {
          thr = spread(v["base", k]); if (thr < 0.01 * mb) thr = 0.01 * mb
          vd = (mp - mb > thr) ? "SLOWER" : (mb - mp > thr) ? "faster" : "same"
          vd = vd sprintf(" (base spread %.1f%%)", mb ? 100 * spread(v["base", k]) / mb : 0)
          if (mp - mb > thr) bad = 1
        } else if (k == 6) {
          vd = (mp > 1.05 * mb) ? "MORE MEMORY" : "ok"; if (mp > 1.05 * mb) bad = 1
        } else vd = ""
        printf "%-10s %10.2f %10.2f %+7.1f%%  %s\n", name[k - 1], mb, mp, ch, vd
      }
      exit bad
    }' || bad=1
done
exit $bad
