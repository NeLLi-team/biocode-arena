# The kernel uptime clock is monotonic (centisecond resolution).
read -r stage_start _ < /proc/uptime
map_start=
mapping_start() { read -r map_start _ < /proc/uptime; }

# Integrated index builders announce the transition on their diagnostic
# stream. Timestamp that boundary while relaying the original diagnostics.
observe_map_start() {
    local line seen=false
    : > map-start.time
    while IFS= read -r line || [[ -n $line ]]; do
        if [[ $seen == false && $line == *"$1"* ]]; then
            mapping_start
            printf '%s\n' "$map_start" > map-start.time
            seen=true
        fi
        printf '%s\n' "$line"
    done
}
mapping_times() {
    local finish
    read -r finish _ < /proc/uptime
    if [[ -z $map_start && -s map-start.time ]]; then
        read -r map_start < map-start.time
    fi
    awk -v start="$stage_start" -v map="$map_start" -v end="$finish" \
      'BEGIN {
        if (map=="") {printf "NBB_STAGE_TIMING index_wall_s=unknown map_wall_s=unknown wall_s=%.2f\n", end-start; exit}
        printf "NBB_STAGE_TIMING index_wall_s=%.2f map_wall_s=%.2f wall_s=%.2f\n", map-start, end-map, end-start}' >&2
}
