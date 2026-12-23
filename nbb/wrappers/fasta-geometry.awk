/^>/ {count++; next}
{gsub(/[[:space:]]/, ""); total += length}
END {printf "%.0f %.0f\n", count, total}
