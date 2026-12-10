#!/bin/bash
name="${1%%|*}"; cmd="${1#*|}"; S=$(dirname "$0")
echo "$(date +%H:%M:%S) start $name" >> "$S/progress.log"
/usr/bin/time -v bash -c "$cmd" > "$S/$name.log" 2>&1
echo "$(date +%H:%M:%S) end $name exit=$? maxRSS_kB=$(grep 'Maximum resident' "$S/$name.log" | awk '{print $NF}')" >> "$S/progress.log"
