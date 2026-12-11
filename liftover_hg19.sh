#!/bin/bash
# Convert a PLINK binary genotype dataset from hg19/GRCh37 to hg38/GRCh38,
# with variant-ID normalization, dbSNP 151 matching, allele checks, and filtering.
# USAGE: sbatch liftover_hg19_annotated.sh <plink_bfile_prefix> <dataset_group>
#   $1 is a PLINK --bfile prefix (files .bed/.bim/.fam), not the .bed filename;
#   $2 names the top-level output group under the submission working directory.
# OUTPUT: $PWD/<dataset_group>/<basename_of_bfile_prefix>/
#   final PLINK files use prefix <dataset_group>.fwd.hg38.qc.
#   Each prefix yields a .bed, .bim, and .fam file in the dataset directory.
# DEPENDENCIES: SLURM, plink, plink2, awk, join, sort, grep, samtools,
#   UCSC liftOver, reference FASTAs, chain file, and local dbSNP 151 tables.
# Validation copy: original processing logic retained; runtime checks added.
#
#
# The following #SBATCH directives are interpreted by Slurm when using sbatch.
# The job uses one node, a specified partition/host, and named stdout/stderr logs.



#SBATCH --job-name=liftover_hg19
#SBATCH -o out_%x-%j.out
#SBATCH -e error_%x-%j.err
#SBATCH -N 1
#SBATCH --partition=niagadsq
#SBATCH --nodelist=niagads-node01
#SBATCH --qos=normal

set -e

# VALIDATION: detect failures in every component of a pipeline.
set -o pipefail

validation_error() { echo "ERROR: $*" >&2; exit 1; }
validation_warning() { echo "WARNING: $*" >&2; }

# Check tab-delimited column counts; empty optional tables are valid.
check_tab_fields() {
    [ -f "$1" ] && [ -r "$1" ] || validation_error "Missing or unreadable file: $1"
    awk -F'\t' -v expected="$2" 'NF != expected || /\r$/ {printf "ERROR: %s line %d: expected %d tab-delimited fields without CRLF; found %d.\n", FILENAME, FNR, expected, NF > "/dev/stderr"; exit 1}' "$1" || validation_error "Invalid tab-delimited file: $1"
}

# Check BIM files before commands that require six actual tab-separated fields.
check_tab_bim() {
    check_tab_fields "$1" 6
    [ -s "$1" ] || validation_error "No variants in BIM: $1"
    awk -F'\t' '{for (i=1; i<=6; i++) if ($i=="" || $i ~ /[[:space:]]/) exit 1; if ($4 !~ /^[0-9]+$/) exit 1}' "$1" || validation_error "Invalid BIM field or position: $1"
}

# Check two-column renaming tables for conflicting assignments (identical repeats are OK).
check_rename_table() {
    check_tab_fields "$1" 2
    awk -F'\t' '$1=="" || $2=="" || $1 ~ /[[:space:]]/ || $2 ~ /[[:space:]]/ {exit 1} ($1 in target) && target[$1]!=$2 {printf "ERROR: %s: conflicting assignments for %s (%s, %s).\n", FILENAME, $1, target[$1], $2 > "/dev/stderr"; exit 1} {target[$1]=$2}' "$1" || validation_error "Invalid or conflicting rename table: $1"
}

# Check external join inputs only when a join is actually performed.
check_dbsnp_table() {
    [ -s "$1" ] || validation_error "Empty or missing dbSNP table: $1"
    check_tab_fields "$1" 27
    LC_ALL=C sort -s -c -t$'\t' -k"$2,$2" "$1" || validation_error "dbSNP table is not sorted in LC_ALL=C order by column $2: $1"
}

# Validate joined layout and confirm each current genotype record is represented.
# Default-whitespace AWK downstream must see the same fields as tab-delimited AWK.
check_joined_table() {
    check_tab_fields "$1" 34
    awk -F'\t' -v key="$3" '
        FILENAME==ARGV[1] {input[$2]=$0; next}
        {
            row=$1; for (i=2; i<=7; i++) row=row "\t" $i
            if (!($2 in input) || input[$2]!=row || split($0, whitespace, /[[:space:]]+/)!=34 || $0 ~ /^[[:space:]]|[[:space:]]$/) {bad=1; exit}
            for (i=1; i<=34; i++) if ($i=="" || $i ~ /[[:space:]]/) {bad=1; exit}
            if (($8=="EMPTY") != ($12=="EMPTY")) {bad=1; exit}
            if ($12!="EMPTY" && ((key==2 && $2!=$12) || (key==7 && $7!=$34) || $12 !~ /^rs[0-9]+$/)) {bad=1; exit}
            seen[$2]=1
        }
        END {if (bad) exit 1; for (id in input) if (!(id in seen)) exit 1}
    ' "$2" "$1" || validation_error "Joined file has inconsistent fields, join keys or genotype records (possibly stale): $1"
}

# VALIDATION: check required arguments before constructing any output paths.
[ "$#" -eq 2 ] && [ -n "$1" ] && [ -n "$2" ] || validation_error "Usage: sbatch $0 <plink_bfile_prefix> <dataset_group>"


# $1 dir of PLINK files
filepath=$1
# $2 name of dataset name
datasetname=$2
dataset=$(basename "$filepath")

# Directory of dependencies
lift_dep="/s3buckets/SMB-share/NIAGADS/Scripts/LiftoverScript/liftover_dependencies"

# Location of liftOver executable
liftover_exec="$HOME/local/bin/liftOver"

# Verify that liftOver exists and is executable
if [ ! -f "$liftover_exec" ] || [ ! -x "$liftover_exec" ]; then
    echo "ERROR: liftOver is missing or not executable: $liftover_exec" >&2
    exit 1
fi

# Verify required software dependencies.
export PATH="$HOME/local/bin:$PATH"

# Check that required software is available.
for cmd in plink plink2 liftOver samtools; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "ERROR: $cmd is not available in PATH." >&2
        exit 1
    fi
done

#location of hg19_reference
hg19_ref="$lift_dep/hg19.fa"

# VALIDATION: check input files, reference dependencies and AWK compatibility.
# Prefer the dependency-root hg38 FASTA; retain support for the original scripts/ location.
hg38_ref="$lift_dep/hg38.fa"
if [ ! -r "$hg38_ref" ] && [ -r "$lift_dep/scripts/hg38.fa" ]; then
    hg38_ref="$lift_dep/scripts/hg38.fa"
fi
for required_file in "$filepath.bed" "$filepath.bim" "$filepath.fam" "$hg19_ref" "$hg38_ref" "$lift_dep/hg19ToHg38.over.chain.gz" "$lift_dep/snp151_chr_pos_rsidsorted4.txt" "$lift_dep/snp151_chr_pos_rsidsorted2.txt"; do
    [ -f "$required_file" ] && [ -r "$required_file" ] && [ -s "$required_file" ] || validation_error "Missing, unreadable or empty required file: $required_file"
done
# Existing processing commands use unquoted paths; reject whitespace instead of silently splitting them.
for path in "$filepath" "$PWD" "$datasetname" "$lift_dep"; do
    if [[ "$path" =~ [[:space:]] || "$path" == *\** || "$path" == *\?* || "$path" == *\[* ]]; then
        validation_error "Whitespace or shell glob characters in path/group are unsupported by existing commands: $path"
    fi
done
for plink_text in "$filepath.bim" "$filepath.fam"; do
    awk 'NF!=6 || /\r$/ {exit 1}' "$plink_text" || validation_error "Expected six whitespace-delimited fields without CRLF: $plink_text"
done
if [ ! -s "$hg38_ref.fai" ]; then
    validation_warning "No nonempty hg38 FASTA index found; samtools must be able to create $hg38_ref.fai."
fi
if ! printf 'test\n' | awk 'ARGIND==2 {ok=1} END {exit !ok}' /dev/null -; then
    validation_error "The installed awk does not support ARGIND; GNU awk is required by the existing liftover exclusion command."
fi


mkdir -p $PWD/$datasetname
mkdir -p $PWD/$datasetname/$dataset
echo "dataset is $dataset"

work_dir="$PWD/$datasetname/$dataset"

# Removes duplicate variants
plink2 --bfile $filepath --rm-dup force-first --make-bed --out $work_dir/genotypes
# Assigns hg19 reference alleles to the variants
plink2 --bfile $filepath --fa $hg19_ref --ref-from-fa force --rm-dup force-first --make-bed --out $work_dir/genotypes_fa

# VALIDATION: the next AWK command expects a tab-delimited BIM.
check_tab_bim "$work_dir/genotypes_fa.bim"


# Normalize embedded rsID prefixes; the greedy substitution keeps the suffix from the last "rs".
awk 'BEGIN{FS=OFS="\t"} {filtered = $2; gsub(/^.*rs/, "rs", filtered); print $2, filtered}' $work_dir/genotypes_fa.bim > $work_dir/update_list.txt

# VALIDATION: verify ID normalization has not produced conflicting assignments.
check_rename_table "$work_dir/update_list.txt"


# Renames variant rsIDs based on Normalized list in hg19 referenced and non-referenced genotype files
plink2 --bfile $work_dir/genotypes_fa --update-name $work_dir/update_list.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_fa_syntaxupdate1_rm_dups
plink2 --bfile $work_dir/genotypes --update-name $work_dir/update_list.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_syntaxupdate1_rm_dups

# Check the first two hyphen/underscore-separated ID tokens for an rsID prefix.
awk 'BEGIN {OFS = "\t"} {n = split($2, parts, /[_-]/); if (n >= 2 && (index(parts[1], "rs") == 1 || index(parts[2], "rs") == 1)) {old = $2; new = (index(parts[1], "rs") == 1) ? parts[1] : parts[2]; print old, new}}' $work_dir/updated_genotypes_fa_syntaxupdate1_rm_dups.bim > $work_dir/update_list2.txt

# VALIDATION: an empty second rename table is allowed when no IDs require renaming.
check_rename_table "$work_dir/update_list2.txt"

plink2 --bfile $work_dir/updated_genotypes_fa_syntaxupdate1_rm_dups --update-name $work_dir/update_list2.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_fa_gsadups_syntaxupdate2_rm_dups
plink2 --bfile $work_dir/updated_genotypes_syntaxupdate1_rm_dups --update-name $work_dir/update_list2.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_gsadups_removed_syntaxupdate2_rm_dups



# VALIDATION: these BIM files are read by tab-delimited AWK below.
check_tab_bim "$work_dir/updated_genotypes_fa_gsadups_syntaxupdate2_rm_dups.bim"
check_tab_bim "$work_dir/updated_genotypes_gsadups_removed_syntaxupdate2_rm_dups.bim"

# Converts XY chromosome label to just X in genotype files
awk 'BEGIN{FS=OFS="\t"} $1=="XY" {$1="X"} {print}' $work_dir/updated_genotypes_fa_gsadups_syntaxupdate2_rm_dups.bim > $work_dir/updated2_genotypes_fa.bim
awk 'BEGIN{FS=OFS="\t"} $1=="XY" {$1="X"} {print}' $work_dir/updated_genotypes_gsadups_removed_syntaxupdate2_rm_dups.bim > $work_dir/updated2_genotypes.bim

# Updated, former script:
#plink2 --bfile $work_dir/updated_genotypes_gsadups_removed_syntaxupdate2_rm_dups --update-map $work_dir/updated2_genotypes.bim --rm-dup force-first --make-bed --out $work_dir/updated2_genotypes_mapped1
#plink2 --bfile $work_dir/updated_genotypes_fa_gsadups_syntaxupdate2_rm_dups --update-map $work_dir/updated2_genotypes_fa.bim --rm-dup force-first --make-bed --out $work_dir/updated2_genotypes_fa_mapped1
# New script:
plink2 --bfile $work_dir/updated_genotypes_gsadups_removed_syntaxupdate2_rm_dups --update-chr $work_dir/updated2_genotypes.bim 1 2 --sort-vars --rm-dup force-first --make-pgen --out $work_dir/updated2_genotypes_sorted
plink2 --pfile $work_dir/updated2_genotypes_sorted --make-bed --out $work_dir/updated2_genotypes_mapped1
plink2 --bfile $work_dir/updated_genotypes_fa_gsadups_syntaxupdate2_rm_dups --update-chr $work_dir/updated2_genotypes_fa.bim 1 2 --sort-vars --rm-dup force-first --make-pgen --out $work_dir/updated2_genotypes_fa_sorted
plink2 --pfile $work_dir/updated2_genotypes_fa_sorted --make-bed --out $work_dir/updated2_genotypes_fa_mapped1

# VALIDATION: verify the BIM used to construct chromosome-position keys.
check_tab_bim "$work_dir/updated2_genotypes_fa_mapped1.bim"



# Append chr:position as field 7 for position-based dbSNP matching (not a standard BIM).
paste -d'\t' $work_dir/updated2_genotypes_fa_mapped1.bim <(awk '{print $1":"$4}' $work_dir/updated2_genotypes_fa_mapped1.bim) > $work_dir/genotypes_fa_chrpos.bim

# VALIDATION: verify the appended key and seven-column intermediate layout.
check_tab_fields "$work_dir/genotypes_fa_chrpos.bim" 7
awk -F'\t' '$7 != $1 ":" $4 {exit 1}' "$work_dir/genotypes_fa_chrpos.bim" || validation_error "Invalid chromosome-position key in genotype table."


# split variants into variants with rsIDs and without rsIDs
awk '$2 !~ /^rs/' $work_dir/genotypes_fa_chrpos.bim > $work_dir/genotypes_fa_norsids_chrpos.bim
awk '$2 ~ /^rs/' $work_dir/genotypes_fa_chrpos.bim > $work_dir/genotypes_fa_rsids_chrpos.bim

# Updated, former script:
#sort -t $'\t' -k2,2 $work_dir/genotypes_fa_rsids_chrpos.bim > $work_dir/sorted_genotypes_fa_rsids_chrpos.bim
#sort -t$'\t' -k7,7  $work_dir/genotypes_fa_norsids_chrpos.bim > $work_dir/sorted_genotypes_fa_norsids_chrpos.bim
# New Script:
LC_ALL=C sort -t $'\t' -k2,2 $work_dir/genotypes_fa_rsids_chrpos.bim > $work_dir/sorted_genotypes_fa_rsids_chrpos.bim
LC_ALL=C sort -t$'\t' -k7,7  $work_dir/genotypes_fa_norsids_chrpos.bim > $work_dir/sorted_genotypes_fa_norsids_chrpos.bim

# VALIDATION: empty rsID or non-rsID subsets are legitimate.
for subset in "$work_dir/sorted_genotypes_fa_rsids_chrpos.bim" "$work_dir/sorted_genotypes_fa_norsids_chrpos.bim"; do
    if [ ! -s "$subset" ]; then validation_warning "No variants in subset: $subset"; fi
done
LC_ALL=C sort -s -c -t$'\t' -k2,2 "$work_dir/sorted_genotypes_fa_rsids_chrpos.bim" || validation_error "rsID genotype join input is not sorted."
LC_ALL=C sort -s -c -t$'\t' -k7,7 "$work_dir/sorted_genotypes_fa_norsids_chrpos.bim" || validation_error "Non-rsID genotype join input is not sorted."


# Match rsIDs against dbSNP; joins yield 7 input columns + 27 dbSNP columns.
if [ ! -f "$work_dir/merged_rsids_chrpos_genotypes_snp151.txt" ]; then

    # VALIDATION: dbSNP input must have 27 columns and the correct join sort order.
    check_dbsnp_table "$lift_dep/snp151_chr_pos_rsidsorted4.txt" 5

    LC_ALL=C join -t$'\t' -1 2 -2 5 -a 1 -e "EMPTY" -o 1.{1..7} 2.{1..27}  $work_dir/sorted_genotypes_fa_rsids_chrpos.bim $lift_dep/snp151_chr_pos_rsidsorted4.txt >  $work_dir/merged_rsids_chrpos_genotypes_snp151.txt

else
    validation_warning "Reusing existing rsID join output; current genotype rows will be checked, but dbSNP contents are not rejoined."

fi

# Match non-rsIDs by chr:position; one position may produce multiple dbSNP hits.
if [ ! -f "$work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt" ]; then

    # VALIDATION: dbSNP input must have 27 columns and the correct join sort order.
    check_dbsnp_table "$lift_dep/snp151_chr_pos_rsidsorted2.txt" 27

    LC_ALL=C join -t$'\t' -1 7 -2 27 -a 1 -e "EMPTY" -o 1.{1..7} 2.{1..27}  $work_dir/sorted_genotypes_fa_norsids_chrpos.bim $lift_dep/snp151_chr_pos_rsidsorted2.txt >  $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt

else
    validation_warning "Reusing existing non-rsID join output; current genotype rows will be checked, but dbSNP contents are not rejoined."

fi

# VALIDATION: 7 genotype + 27 dbSNP columns; reject stale or malformed merged tables.
check_joined_table "$work_dir/merged_rsids_chrpos_genotypes_snp151.txt" "$work_dir/sorted_genotypes_fa_rsids_chrpos.bim" 2
check_joined_table "$work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt" "$work_dir/sorted_genotypes_fa_norsids_chrpos.bim" 7

# A2/dbSNP REF discrepancies at matching positions are diagnostic, not proof of a strand error.
awk -F'\t' '$12!="EMPTY" && $4==$11 && $16!="EMPTY" && toupper($6)!=toupper($16) {n++} END {if(n) printf "WARNING: %d matched dbSNP candidate rows have A2/REF discrepancies; existing strand and REF filters remain unchanged.\n", n > "/dev/stderr"}' "$work_dir/merged_rsids_chrpos_genotypes_snp151.txt" "$work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt"


awk '$8 == "EMPTY" { print $2 }' $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt > $work_dir/exclusion_list.txt
awk '$8 == "EMPTY" { print $2 }' $work_dir/merged_rsids_chrpos_genotypes_snp151.txt >> $work_dir/exclusion_list.txt

plink --bfile $work_dir/updated2_genotypes_fa_mapped1 --keep-allele-order --exclude $work_dir/exclusion_list.txt --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty

# Build renaming pairs for non-rsIDs with a single dbSNP hit.
# Updated. former script:
#cut -f 2,12 $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt | grep -v "EMPTY" | awk '{if (seen[$1] == 1) { unique[$1] = 0; } else if (seen[$1] == 0) { unique[$1] = $0; seen[$1] = 1; }} END { for (key in unique) { if (unique[key] != 0) { print unique[key]; }}}' > $work_dir/update_list_nonrsids.txt
# New Script: 
awk -F'\t' '$12 != "EMPTY" {count[$2]++; record[$2]=$2 "\t" $12} END {for (id in count) if (count[id]==1) print record[id]}' "$work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt" > "$work_dir/update_list_nonrsids.txt"

# Updated, former script:
#cut -f 2,12 $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt | grep -v "EMPTY" | cut -f 1 | uniq -d > $work_dir/remaining_duplicate_nonrsids.txt
#grep -F -f $work_dir/remaining_duplicate_nonrsids.txt $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt > $work_dir/matching_variants_duplicates.txt
# New Script:
awk -F'\t' '$12 != "EMPTY" {count[$2]++} END {for (id in count) if (count[id] > 1) print id}' $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt > $work_dir/remaining_duplicate_nonrsids.txt
awk -F'\t' 'FILENAME == ARGV[1] {ids[$1] = 1; next} $2 in ids' $work_dir/remaining_duplicate_nonrsids.txt $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt > $work_dir/matching_variants_duplicates.txt

# VALIDATION: verify that every duplicate ID has at least two valid extracted matches.
check_tab_fields "$work_dir/remaining_duplicate_nonrsids.txt" 1
check_tab_fields "$work_dir/matching_variants_duplicates.txt" 34
awk -F'\t' 'FILENAME==ARGV[1] {ids[$0]=1; next} !($2 in ids) {bad=1; exit} $12!="EMPTY" {count[$2]++} END {if(bad) exit 1; for(id in ids) if(count[id]<2) {printf "ERROR: Duplicate ID %s has fewer than two extracted valid matches.\n", id > "/dev/stderr"; exit 1}}' "$work_dir/remaining_duplicate_nonrsids.txt" "$work_dir/matching_variants_duplicates.txt" || validation_error "Duplicate candidate extraction is inconsistent."



if [ -f "$work_dir/matching_variants_duplicates.txt" ]; then
    awk '{bimVarId=$7; dbsnpVarId=$34; bimA2=$6; dbsnpRef=$16; if ((bimVarId==dbsnpVarId) && (bimA2==dbsnpRef)) print $2"\t"$12}' $work_dir/matching_variants_duplicates.txt > $work_dir/matching_variants_duplicates_withref.txt
fi

# VALIDATION: an empty REF candidate table is a legitimate outcome.
check_tab_fields "$work_dir/matching_variants_duplicates_withref.txt" 2



# Note: check both the intended join-field definitions and the assumption
# that genomic A2 always equals the true reference allele.
if [ -f "$work_dir/matching_variants_duplicates_withref.txt" ]; then
    awk '{if (seen[$1] == 1) { unique[$1] = 0; } else if (seen[$1] == 0) { unique[$1] = $0; seen[$1] = 1; }} END { for (key in unique) { if (unique[key] != 0) { print unique[key]; }}}' $work_dir/matching_variants_duplicates_withref.txt >> $work_dir/update_list_nonrsids.txt
# Updated, former script:
# this is NOT a sort | uniq -u pipeline. The extra "> uniq" is another
# stdout redirection; sort simply receives -u and writes the second output path.
# This can still deduplicate identical whole rows, but it does NOT select
# IDs occurring exactly once and may create a stray file named "uniq".
#    sort $work_dir/update_list_nonrsids.txt > uniq -u  > $work_dir/update_list_nonrsids_uniq.txt

# New Script:
sort -u "$work_dir/update_list_nonrsids.txt" > "$work_dir/update_list_nonrsids_uniq.txt"

    awk '{if (seen[$1] == 1) { unique[$1] = 0; } else if (seen[$1] == 0) { unique[$1] = $0; seen[$1] = 1; }} END { for (key in unique) { if (unique[key] != 0) { print unique[key]; }}}' $work_dir/matching_variants_duplicates_withref.txt > $work_dir/matching_variants_duplicates_withoneref.txt
fi

# VALIDATION: reject conflicting old-ID to rsID assignments; allow empty mapping tables.
check_rename_table "$work_dir/update_list_nonrsids.txt"
check_rename_table "$work_dir/update_list_nonrsids_uniq.txt"
check_rename_table "$work_dir/matching_variants_duplicates_withoneref.txt"


# Updated, former script:
#touch $work_dir/exclusion_list2.txt
#if [ -f "$work_dir/matching_variants_duplicates_withoneref.txt" ]; then

# Updated, former script:
# comm compares FULL lines. The first file has two columns (ID, rsID)
# while remaining_duplicate_nonrsids.txt has only the ID; these may never
# compare equal, so the exclusion list could include every duplicate ID.
#    comm -13 <(sort $work_dir/matching_variants_duplicates_withoneref.txt) <(sort $work_dir/remaining_duplicate_nonrsids.txt) > $work_dir/exclusion_list2.txt
#fi

# New Script:
: > "$work_dir/exclusion_list2.txt"

if [ -f "$work_dir/matching_variants_duplicates_withoneref.txt" ]; then
    LC_ALL=C comm -13 <(cut -f 1 "$work_dir/matching_variants_duplicates_withoneref.txt" | LC_ALL=C sort -u) <(LC_ALL=C sort -u "$work_dir/remaining_duplicate_nonrsids.txt") > "$work_dir/exclusion_list2.txt"
fi
# End of new script

plink --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty --keep-allele-order --exclude $work_dir/exclusion_list2.txt --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups

# VALIDATION: warn if distinct original IDs converge on the same rsID.
awk -F'\t' '($2 in old) && old[$2]!=$1 {collision[$2]=1} {old[$2]=$1} END {for(id in collision) n++; if(n) printf "WARNING: %d rsIDs receive multiple original IDs; existing force-first policy may discard variants.\n", n > "/dev/stderr"}' "$work_dir/update_list_nonrsids_uniq.txt"



plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups --update-name $work_dir/update_list_nonrsids_uniq.txt --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v2

# VALIDATION: report duplicate IDs before the existing force-first removal step.
awk 'seen[$2]++ {duplicates[$2]=1} END {for(id in duplicates) n++; if(n) printf "WARNING: %d duplicate variant IDs present after renaming; force-first will retain the first occurrence without comparing genotypes.\n", n > "/dev/stderr"}' "$work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v2.bim"

plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v2 --rm-dup force-first --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3

# VALIDATION: the second rename pass is retained; flag any old IDs that still match a rename key.
awk -F'\t' 'FILENAME==ARGV[1] {if($1!=$2) rename[$1]=$2; next} $2 in rename {n++} END {if(n) printf "WARNING: %d variants match a nonidentity rename key after the first rename pass; review the second rename operation.\n", n > "/dev/stderr"}' "$work_dir/update_list_nonrsids.txt" "$work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3.bim"

plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3 --update-name $work_dir/update_list_nonrsids.txt --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3_nodups

#plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups --update-name $work_dir/update_list_nonrsids.txt --rm-dup force-first --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_updated

awk '{bimVarId=$2; rsid=$18; dbsnpVarId=$(12); bimPos=$4; dbSnpPos=$(11); bimA2=$6; dbsnpRef=$16; if ((dbSnpPos==bimPos) && (bimVarId==dbsnpVarId) && bimA2!=dbsnpRef) print}' $work_dir/merged_rsids_chrpos_genotypes_snp151.txt | awk 'BEGIN{cnuc["a"]="t"; cnuc["c"]="g"; cnuc["g"]="c"; cnuc["t"]="a"}{ bimVarId=$2; bimA2=$6; bimA1=$5; rsid=$18; dbsnpRef=$16; if ( ( (cnuc[tolower(bimA2)]==tolower(dbsnpRef)) || (cnuc[tolower(bimA1)]==tolower(dbsnpRef)) )) print bimVarId; }' > $work_dir/rsids_to_be_flipped.txt
awk '{bimVarId=$7; rsid=$18; dbsnpVarId=$34; bimPos=$4; dbSnpPos=$11; bimA2=$6; dbsnpRef=$16; if ((dbSnpPos==bimPos) && (bimVarId==dbsnpVarId) && (bimA2!=dbsnpRef)) print}' $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt | awk 'BEGIN{cnuc["a"]="t"; cnuc["c"]="g"; cnuc["g"]="c"; cnuc["t"]="a"}{ bimVarId=$2; bimA2=$6; bimA1=$5; rsid=$18; dbsnpRef=$16; if ( ( (cnuc[tolower(bimA2)]==tolower(dbsnpRef)) || (cnuc[tolower(bimA1)]==tolower(dbsnpRef)) )) print bimVarId; }' >> $work_dir/rsids_to_be_flipped.txt

uniq $work_dir/rsids_to_be_flipped.txt > $work_dir/rsids_to_be_flipped_uniq.txt

# VALIDATION: warn about nonconsecutive duplicates and absent or strand-ambiguous flip IDs.
awk 'seen[$1]++ {n++} END {if(n) printf "WARNING: %d repeated flip-list rows remain after uniq.\n", n > "/dev/stderr"}' "$work_dir/rsids_to_be_flipped_uniq.txt"
awk 'FILENAME==ARGV[1] {want[$1]=1; next} $2 in want {found[$2]=1; pair=toupper($5 $6); if(pair ~ /^(AT|TA|CG|GC)$/) ambiguous[$2]=1} END {for(id in want) if(!(id in found)) missing++; for(id in ambiguous) n++; if(missing) printf "WARNING: %d flip-list IDs are absent from the current BIM (excluded or renamed).\n", missing > "/dev/stderr"; if(n) printf "WARNING: %d requested strand flips involve A/T or C/G SNPs; strand is ambiguous from allele labels alone.\n", n > "/dev/stderr"}' "$work_dir/rsids_to_be_flipped_uniq.txt" "$work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3_nodups.bim"

plink --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3_nodups --flip $work_dir/rsids_to_be_flipped_uniq.txt --make-bed --out $work_dir/updated_genotypes_fa_mapped_flipped
plink2 --bfile $work_dir/updated_genotypes_fa_mapped_flipped --fa $hg19_ref --ref-from-fa force --make-bed --out $work_dir/genotypes_fa_flipped_fa

# VALIDATION: the chromosome-0 mapping command assumes a nonempty, six-field BIM.
check_tab_bim "$work_dir/genotypes_fa_flipped_fa.bim"


#grep -v "chr6_" $work_dir/merged_rsids_chrpos_genotypes_snp151.txt | awk '$6!=$(4+6+6) || $4!=$(11) || $2!=$12' | cut -f 3 | sort -u > $work_dir/variant_ids_to_be_dropped.txt
#awk 'BEGIN{OFS="\t"} NR==FNR{if($1==0) map[$2]=$2"\t"$9; next} $2 in map{sub(/^chr/, "", $2); print map[$2], $9, $11}' $work_dir/genotypes_fa_flipped_fa.bim merged_rsids_chrpos_genotypes_snp151.txt > $work_dir/mapping.txt

awk 'BEGIN{OFS="\t"} NR==FNR{if($1==0) map[$2]=$2$9$11; next} $2 in map{sub(/^chr/, "", $2); if(map[$2] == "") print "No match for", $2; else print map[$2], $9, $11}' $work_dir/genotypes_fa_flipped_fa.bim $work_dir/merged_rsids_chrpos_genotypes_snp151.txt > $work_dir/mapping.txt

# VALIDATION: warn if first-record selection will discard conflicting coordinate mappings or truncate contig names.
check_tab_fields "$work_dir/mapping.txt" 3
awk -F'\t' '($1 in coord) && coord[$1]!=$2 ":" $3 {conflict[$1]=1} {coord[$1]=$2 ":" $3; if($2 ~ /_/) alt++} END {for(id in conflict) n++; if(n) printf "WARNING: %d IDs have conflicting coordinate mappings; existing code retains the first.\n", n > "/dev/stderr"; if(alt) printf "WARNING: %d coordinate mapping rows contain underscore contigs; existing code truncates these labels.\n", alt > "/dev/stderr"}' "$work_dir/mapping.txt"

awk '!seen[$1]++' $work_dir/mapping.txt | awk 'BEGIN {OFS="\t"} {gsub(/^chr/, "", $2); if ($2 ~ /_/) {split($2, parts, "_"); $2 = parts[1]}} 1' > $work_dir/mapping_unique.txt

awk 'BEGIN {OFS="\t"} {gsub(/^chr/, "", $2); if ($2 ~ /^[0-9XYMT]+$/) print}' $work_dir/mapping_unique.txt > $work_dir/mapping_unique_filtered.txt
awk '{print $1"\t"$2}' $work_dir/mapping_unique_filtered.txt > $work_dir/mapping_chr.txt
awk '{print $1"\t"$3}' $work_dir/mapping_unique_filtered.txt > $work_dir/mapping_position.txt

# VALIDATION: reject invalid chromosome/position updates that passed the original regex.
check_tab_fields "$work_dir/mapping_unique_filtered.txt" 3
awk -F'\t' '$2 !~ /^(0|[1-9]|1[0-9]|2[0-6]|X|Y|XY|MT)$/ || $3 !~ /^[0-9]+$/ || $3<1 {printf "ERROR: Invalid coordinate mapping at line %d: %s\n", FNR, $0 > "/dev/stderr"; exit 1}' "$work_dir/mapping_unique_filtered.txt" || validation_error "Invalid chromosome or position update."


plink --bfile $work_dir/genotypes_fa_flipped_fa --keep-allele-order --update-chr $work_dir/mapping_chr.txt --update-map $work_dir/mapping_position.txt --make-bed --out $work_dir/genotypes_fa_flipped_mapped_fa

#plink-1.9 --bfile $work_dir/genotypes_fa_flipped_mapped_fa --keep-allele-order --output-chr chrM --make-bed --out $work_dir/genotypes_fa_flipped_mapped_fa_formatted


# VALIDATION: downstream chromosome formatting requires a tab-delimited BIM.
check_tab_bim "$work_dir/genotypes_fa_flipped_mapped_fa.bim"

awk 'BEGIN{FS=OFS="\t"} $1=="23" {$1="X"} $1=="24" {$1="Y"} $1=="25" {$1="XY"} $1=="26" {$1="MT"} {print}' $work_dir/genotypes_fa_flipped_mapped_fa.bim > $work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim

# VALIDATION: report unsupported chromosome labels and variants outside the single-base SNV policy.
check_tab_bim "$work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim"
awk -F'\t' 'seen[$2]++ {printf "ERROR: Duplicate variant ID before liftover: %s\n", $2 > "/dev/stderr"; exit 1}' "$work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim" || validation_error "Duplicate IDs prevent unambiguous post-liftover exclusion and position updates."
awk -F'\t' '{if($1=="0") unknown++; else if($1 !~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/) special[$1]++; if($5 !~ /^[ACGT]$/ || $6 !~ /^[ACGT]$/) nonsnv++} END {if(unknown) printf "WARNING: %d chromosome-0 variants remain; chr0 is not a UCSC reference chromosome and may fail liftover.\n", unknown > "/dev/stderr"; for(chr in special) printf "WARNING: %d variants have chromosome label %s; verify UCSC naming (MT requires chrM; XY is not a standard UCSC chromosome).\n", special[chr], chr > "/dev/stderr"; if(nonsnv) printf "WARNING: %d variants have non-ACGT or multibase alleles; single-base liftover is intended for SNVs.\n", nonsnv > "/dev/stderr"}' "$work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim"


awk 'BEGIN{FS="\t";OFS="\t"}{print "chr"$1, ($4-1), $4, FNR, $0}' $work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed

# VALIDATION: UCSC BED coordinates must be nonnegative, and original row numbers must be preserved.
check_tab_fields "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed" 10
awk -F'\t' '$4!=FNR || ($1!="chr0" && ($2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $3!=$2+1)) {printf "ERROR: Invalid single-base BED interval or original row number at line %d: %s\n", FNR, $0 > "/dev/stderr"; exit 1}' "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed" || validation_error "Invalid BED input for liftOver (check position 0 or negative starts)."


# Updated directories, old script:
#$lift_dep/scripts/liftOver -bedPlus=3 -tab $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed $lift_dep/scripts/liftover/hg19ToHg38.over.chain.gz $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.unlifted.bed
# New Script
"$liftover_exec" -bedPlus=3 -tab $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed $lift_dep/hg19ToHg38.over.chain.gz $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.unlifted.bed

# VALIDATION: ensure liftOver produced usable records with intact original row IDs.
check_tab_fields "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed" 10
[ -s "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed" ] || validation_error "liftOver returned no mapped variants."
awk -F'\t' 'FILENAME==ARGV[1] {row[FNR]=$0; next} {original=$5; for(i=6;i<=10;i++) original=original "\t" $i; if($2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $3!=$2+1 || $4 !~ /^[1-9][0-9]*$/ || !($4 in row) || row[$4]!=original || seen[$4]++) {bad=1; exit}} END {exit bad}' "$work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim" "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed" || validation_error "Lifted BED contains invalid intervals, repeated row numbers or altered original BIM fields."


awk '{print $1":"($2+1)"-"$3}' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions

# VALIDATION: do not query an empty region list or use missing FASTA contigs unnoticed.
[ -s "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions" ] || validation_error "No hg38 regions available for reference retrieval."


# Updated: Verify that each lifted BED record has a corresponding reference allele.
samtools faidx "$hg38_ref" -r $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions | grep -v "^>" > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions.ref_alleles
bed="$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed"
ref="$bed.regions.ref_alleles"

if [ "$(wc -l < "$bed")" -ne "$(wc -l < "$ref")" ]; then
    echo "ERROR: BED and reference allele row counts differ." >&2
    exit 1
fi

# VALIDATION: a single-base region must produce exactly one nucleotide per line.
awk 'length($0)!=1 || $0 !~ /^[A-Za-z]$/ {exit 1} toupper($0) !~ /^[ACGT]$/ {n++} END {if(n) printf "WARNING: %d hg38 reference bases are ambiguous; existing concordance filter remains unchanged.\n", n > "/dev/stderr"}' "$ref" || validation_error "hg38 reference output is not one nucleotide per line."


paste $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed <( cat $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions.ref_alleles | tr '[:lower:]' '[:upper:]' ) > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.bed

# VALIDATION: verify the combined BED has the expected reference allele column.
check_tab_fields "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.bed" 11
awk -F'\t' '{chr=$1; sub(/^chr/,"",chr); orig=$5; sub(/^chr/,"",orig); if(chr!=orig) cross++; else if($10!=$11) mismatch++} END {if(cross) printf "WARNING: %d cross-chromosome lifted rows will be excluded by existing policy.\n", cross > "/dev/stderr"; if(mismatch) printf "WARNING: %d same-chromosome lifted rows have A2/hg38 REF mismatches and will be excluded.\n", mismatch > "/dev/stderr"}' "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.bed"


awk '{ liftedChrNum=$1; gsub(/^chr/,"",liftedChrNum); origChrNum=$5; gsub(/^chr/,"", origChrNum); if (liftedChrNum!=origChrNum) next; hg18ref=$10; hg38ref=$11; if (hg18ref==hg38ref) print; }' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.bed > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed
awk '{varId=$6; hg38pos=$3; print varId, hg38pos}' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed.updated_positions

# VALIDATION: no retained variants means there is no usable hg38 genotype dataset.
[ -s "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed.updated_positions" ] || validation_error "No variants passed liftover and reference concordance filters."
awk 'NF!=2 || $2 !~ /^[1-9][0-9]*$/ || seen[$1]++ {exit 1}' "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed.updated_positions" || validation_error "Invalid or duplicate variant IDs in hg38 position update table."


# ARGIND is GNU awk-specific; some default awk implementations lack it.
# Exclude rows that did not survive liftover and reference concordance checks.
awk '{ if (ARGIND==1) keep[$4]=1; else { if ((keep[FNR]+0)!=1) print $2; }  }' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed $work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim > $work_dir/genotypes_fa_flipped_fa_dropped.bim.to_be_dropped_after_liftover

# VALIDATION: check that retained and excluded rows partition the original BIM.
if [ "$(( $(wc -l < "$work_dir/genotypes_fa_flipped_fa_dropped.bim.to_be_dropped_after_liftover") + $(wc -l < "$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed") ))" -ne "$(wc -l < "$work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim")" ]; then
    validation_error "Liftover retained and excluded row counts do not sum to the original BIM row count."
fi


plink --bfile $work_dir/genotypes_fa_flipped_mapped_fa --keep-allele-order --exclude $work_dir/genotypes_fa_flipped_fa_dropped.bim.to_be_dropped_after_liftover --make-bed --out $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover
plink --bfile $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover --update-map $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed.updated_positions --make-bed --keep-allele-order --out $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover_hg38

plink --bfile $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover_hg38 --make-bed --keep-allele-order --out $work_dir/$datasetname.fwd.hg38.qc

# VALIDATION: the .qc suffix is a naming convention, not a QC procedure.
validation_warning "Final .qc filename does not indicate that genotype QC was performed in this script."


#plink-1.9 --bfile $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover_hg38 --update-chr $lift_dep/scripts/NHW/mapping.txt --keep-allele-order --make-bed --out $work_dir/$datasetname.NHW.fwd.hg38.qc
