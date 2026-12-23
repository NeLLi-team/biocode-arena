!/^>/ {
    gsub(/[-?.*[:space:]]/, "")
    seq = substr($0, 1, 100000 - total)
    total += length(seq)
    seq = toupper(seq)
    gsub(/[ACGTRYSWKMBDHVNU]/, "", seq)
    other += length(seq)
    if (total >= 100000) exit
}
END {print (total > 0 && other > 0.1 * total) ? "aa" : "dna"}
