# Read a canonical Pantry BED and emit gene groups or a BED for LaDDR.
BEGIN { FS = OFS = "\t" }

NR == 1 {
    if (strip_modality) print
    next
}

{
    if ($4 !~ /^[^~]+~[^~]+$/ || seen[$4]++) {
        print "Invalid or duplicate Pantry phenotype ID: " $4 > "/dev/stderr"
        exit 1
    }
    phenotype = $4
    sub(/^[^~]+~/, "", phenotype)
    if (strip_modality) {
        $4 = phenotype
        print
    } else {
        sub(/__.*/, "", phenotype)
        print $4, phenotype
    }
}
