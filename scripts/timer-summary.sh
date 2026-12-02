#!/bin/sh
# Sum each ArcaneFEM/Hypre timer label across a saved run log.
# Usage: sh scripts/timer-summary.sh run.log
set -eu

if [ "$#" -ne 1 ]; then
  echo "Usage: $0 LOG_FILE" >&2
  exit 2
fi
if [ ! -f "$1" ] || [ ! -r "$1" ]; then
  echo "Cannot read log file: $1" >&2
  exit 2
fi

LC_ALL=C awk '
match($0, /\[(ArcaneFem|Hypre)-Timer\]/) {
    line = substr($0, RSTART)
    separator = index(line, "=")
    if (!separator) next

    label = substr(line, 1, separator - 1)
    sub(/[[:space:]]+$/, "", label)
    value = substr(line, separator + 1)
    sub(/^[[:space:]]+/, "", value)
    split(value, parts, /[[:space:]]+/)
    if (parts[1] !~ /^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$/) next

    total[label] += parts[1] + 0
    count[label]++
    found++
}
END {
    if (!found) {
        print "No valid ArcaneFEM/Hypre timer entries found."
        exit 1
    }
    printf "%-65s %14s %10s\n", "Timer", "Total (s)", "Calls"
    for (label in total)
        printf "%-65s %14.6f %10d\n", label, total[label], count[label]
    print "\nEach row is cumulative. Timers can overlap; do not add all rows."
    print "For MPI runs, use a log containing messages from one rank."
}' < "$1"
