cd "$(dirname "$0")"
while true; do out=$(sh run_mn_chunks.sh); echo "$(date +%H:%M) $out" >> chunks/progress.txt; case "$out" in *ALL_DONE*) break;; esac; done
