# USAGE: awk -f reorder_scaffolds.awk out_JBAT.FINAL.agp > out_JBAT.FINAL.reordered.agp

# Load the desired scaffold order from file.txt into an array
BEGIN {
    while ((getline line < "file.txt") > 0) {
        order[line] = ++rank
    }
    close("file.txt")
}

# Store all lines in an array, grouped by scaffold
{
    scaffold = $1
    if (scaffold in order) {
        scaffold_lines[order[scaffold]] = scaffold_lines[order[scaffold]] $0 "\n"
    } else {
        scaffold_lines[999999] = scaffold_lines[999999] $0 "\n"  # Catch-all for unknown scaffolds
    }
}

# Print scaffolds in the desired order
END {
    for (rank = 1; rank <= 999999; rank++) {
        if (rank in scaffold_lines) {
            printf "%s", scaffold_lines[rank]
        }
    }
}
