# Convert a PLINK binary genotype dataset from hg19/GRCh37 to hg38/GRCh38,
# with variant-ID normalization, dbSNP 151 matching, allele checks, and filtering.
# USAGE: sbatch liftover_hg19_annotated.sh <plink_bfile_prefix> <dataset_group>
#   $1 is a PLINK --bfile prefix (files .bed/.bim/.fam), not the .bed filename;
#   $2 names the top-level output group under the submission working directory.
# OUTPUT: $PWD/<dataset_group>/<basename_of_bfile_prefix>/
#   final PLINK files use prefix <dataset_group>.NHW.fwd.hg38.qc.
#   Each prefix yields a .bed, .bim, and .fam file in the dataset directory.
# DEPENDENCIES: SLURM, plink, plink2, awk, join, sort, grep, samtools,
#   UCSC liftOver, reference FASTAs, chain file, and local dbSNP 151 tables.
# This is a documentation-only copy: all executable lines remain unchanged.
#
#
# The following #SBATCH directives are interpreted by Slurm when using sbatch.
# The job uses one node, a specified partition/host, and named stdout/stderr logs.



#!/bin/bash
#SBATCH --job-name=liftover_hg19
#SBATCH -o out_%x-%j.out
#SBATCH -e error_%x-%j.err
#SBATCH -N 1
#SBATCH --partition=niagadsq
#SBATCH --nodelist=niagads-node01
#SBATCH --qos=normal

set -e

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

mkdir -p $PWD/$datasetname
mkdir -p $PWD/$datasetname/$dataset
echo "dataset is $dataset"

work_dir="$PWD/$datasetname/$dataset"

# Removes duplicate variants
plink2 --bfile $filepath --rm-dup force-first --make-bed --out $work_dir/genotypes
# Assigns hg19 reference alleles to the variants
plink2 --bfile $filepath --fa $hg19_ref --ref-from-fa force --rm-dup force-first --make-bed --out $work_dir/genotypes_fa

# Normalize embedded rsID prefixes; the greedy substitution keeps the suffix from the last "rs".
awk 'BEGIN{FS=OFS="\t"} {filtered = $2; gsub(/^.*rs/, "rs", filtered); print $2, filtered}' $work_dir/genotypes_fa.bim > $work_dir/update_list.txt

# Renames variant rsIDs based on Normalized list in hg19 referenced and non-referenced genotype files
plink2 --bfile $work_dir/genotypes_fa --update-name $work_dir/update_list.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_fa_syntaxupdate1_rm_dups
plink2 --bfile $work_dir/genotypes --update-name $work_dir/update_list.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_syntaxupdate1_rm_dups

# Check the first two hyphen/underscore-separated ID tokens for an rsID prefix.
awk 'BEGIN {OFS = "\t"} {n = split($2, parts, /[_-]/); if (n >= 2 && (index(parts[1], "rs") == 1 || index(parts[2], "rs") == 1)) {old = $2; new = (index(parts[1], "rs") == 1) ? parts[1] : parts[2]; print old, new}}' $work_dir/updated_genotypes_fa_syntaxupdate1_rm_dups.bim > $work_dir/update_list2.txt
plink2 --bfile $work_dir/updated_genotypes_fa_syntaxupdate1_rm_dups --update-name $work_dir/update_list2.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_fa_gsadups_syntaxupdate2_rm_dups
plink2 --bfile $work_dir/updated_genotypes_syntaxupdate1_rm_dups --update-name $work_dir/update_list2.txt --rm-dup force-first --make-bed --out $work_dir/updated_genotypes_gsadups_removed_syntaxupdate2_rm_dups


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


# Append chr:position as field 7 for position-based dbSNP matching (not a standard BIM).
paste -d'\t' $work_dir/updated2_genotypes_fa_mapped1.bim <(awk '{print $1":"$4}' $work_dir/updated2_genotypes_fa_mapped1.bim) > $work_dir/genotypes_fa_chrpos.bim

split variants into variants with rsIDs and without rsIDs
awk '$2 !~ /^rs/' $work_dir/genotypes_fa_chrpos.bim > $work_dir/genotypes_fa_norsids_chrpos.bim
awk '$2 ~ /^rs/' $work_dir/genotypes_fa_chrpos.bim > $work_dir/genotypes_fa_rsids_chrpos.bim

# Updated, former script:
#sort -t $'\t' -k2,2 $work_dir/genotypes_fa_rsids_chrpos.bim > $work_dir/sorted_genotypes_fa_rsids_chrpos.bim
#sort -t$'\t' -k7,7  $work_dir/genotypes_fa_norsids_chrpos.bim > $work_dir/sorted_genotypes_fa_norsids_chrpos.bim
# New Script:
LC_ALL=C sort -t $'\t' -k2,2 $work_dir/genotypes_fa_rsids_chrpos.bim > $work_dir/sorted_genotypes_fa_rsids_chrpos.bim
LC_ALL=C sort -t$'\t' -k7,7  $work_dir/genotypes_fa_norsids_chrpos.bim > $work_dir/sorted_genotypes_fa_norsids_chrpos.bim

# Match rsIDs against dbSNP; joins yield 7 input columns + 27 dbSNP columns.
if [ ! -f "$work_dir/merged_rsids_chrpos_genotypes_snp151.txt" ]; then
    LC_ALL=C join -t$'\t' -1 2 -2 5 -a 1 -e "EMPTY" -o 1.{1..7} 2.{1..27}  $work_dir/sorted_genotypes_fa_rsids_chrpos.bim $lift_dep/snp151_chr_pos_rsidsorted4.txt >  $work_dir/merged_rsids_chrpos_genotypes_snp151.txt
fi

# Match non-rsIDs by chr:position; one position may produce multiple dbSNP hits.
if [ ! -f "$work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt" ]; then
    LC_ALL=C join -t$'\t' -1 7 -2 27 -a 1 -e "EMPTY" -o 1.{1..7} 2.{1..27}  $work_dir/sorted_genotypes_fa_norsids_chrpos.bim $lift_dep/snp151_chr_pos_rsidsorted2.txt >  $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt
fi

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


if [ -f "$work_dir/matching_variants_duplicates.txt" ]; then
    awk '{bimVarId=$7; dbsnpVarId=$34; bimA2=$6; dbsnpRef=$16; if ((bimVarId==dbsnpVarId) && (bimA2==dbsnpRef)) print $2"\t"$12}' $work_dir/matching_variants_duplicates.txt > $work_dir/matching_variants_duplicates_withref.txt
fi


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


plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups --update-name $work_dir/update_list_nonrsids_uniq.txt --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v2
plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v2 --rm-dup force-first --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3
plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3 --update-name $work_dir/update_list_nonrsids.txt --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3_nodups

#plink2 --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups --update-name $work_dir/update_list_nonrsids.txt --rm-dup force-first --make-bed --out $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_updated

awk '{bimVarId=$2; rsid=$18; dbsnpVarId=$(12); bimPos=$4; dbSnpPos=$(11); bimA2=$6; dbsnpRef=$16; if ((dbSnpPos==bimPos) && (bimVarId==dbsnpVarId) && bimA2!=dbsnpRef) print}' $work_dir/merged_rsids_chrpos_genotypes_snp151.txt | awk 'BEGIN{cnuc["a"]="t"; cnuc["c"]="g"; cnuc["g"]="c"; cnuc["t"]="a"}{ bimVarId=$2; bimA2=$6; bimA1=$5; rsid=$18; dbsnpRef=$16; if ( ( (cnuc[tolower(bimA2)]==tolower(dbsnpRef)) || (cnuc[tolower(bimA1)]==tolower(dbsnpRef)) )) print bimVarId; }' > $work_dir/rsids_to_be_flipped.txt
awk '{bimVarId=$7; rsid=$18; dbsnpVarId=$34; bimPos=$4; dbSnpPos=$11; bimA2=$6; dbsnpRef=$16; if ((dbSnpPos==bimPos) && (bimVarId==dbsnpVarId) && (bimA2!=dbsnpRef)) print}' $work_dir/merged_nonrsids_chrpos_genotypes_snp151.txt | awk 'BEGIN{cnuc["a"]="t"; cnuc["c"]="g"; cnuc["g"]="c"; cnuc["t"]="a"}{ bimVarId=$2; bimA2=$6; bimA1=$5; rsid=$18; dbsnpRef=$16; if ( ( (cnuc[tolower(bimA2)]==tolower(dbsnpRef)) || (cnuc[tolower(bimA1)]==tolower(dbsnpRef)) )) print bimVarId; }' >> $work_dir/rsids_to_be_flipped.txt

uniq $work_dir/rsids_to_be_flipped.txt > $work_dir/rsids_to_be_flipped_uniq.txt
plink --bfile $work_dir/genotypes_fa_flipped_fa_droppedempty_nodups_v3_nodups --flip $work_dir/rsids_to_be_flipped_uniq.txt --make-bed --out $work_dir/updated_genotypes_fa_mapped_flipped
plink2 --bfile $work_dir/updated_genotypes_fa_mapped_flipped --fa $hg19_ref --ref-from-fa force --make-bed --out $work_dir/genotypes_fa_flipped_fa

#grep -v "chr6_" $work_dir/merged_rsids_chrpos_genotypes_snp151.txt | awk '$6!=$(4+6+6) || $4!=$(11) || $2!=$12' | cut -f 3 | sort -u > $work_dir/variant_ids_to_be_dropped.txt
#awk 'BEGIN{OFS="\t"} NR==FNR{if($1==0) map[$2]=$2"\t"$9; next} $2 in map{sub(/^chr/, "", $2); print map[$2], $9, $11}' $work_dir/genotypes_fa_flipped_fa.bim merged_rsids_chrpos_genotypes_snp151.txt > $work_dir/mapping.txt

awk 'BEGIN{OFS="\t"} NR==FNR{if($1==0) map[$2]=$2$9$11; next} $2 in map{sub(/^chr/, "", $2); if(map[$2] == "") print "No match for", $2; else print map[$2], $9, $11}' $work_dir/genotypes_fa_flipped_fa.bim $work_dir/merged_rsids_chrpos_genotypes_snp151.txt > $work_dir/mapping.txt
awk '!seen[$1]++' $work_dir/mapping.txt | awk 'BEGIN {OFS="\t"} {gsub(/^chr/, "", $2); if ($2 ~ /_/) {split($2, parts, "_"); $2 = parts[1]}} 1' > $work_dir/mapping_unique.txt

awk 'BEGIN {OFS="\t"} {gsub(/^chr/, "", $2); if ($2 ~ /^[0-9XYMT]+$/) print}' $work_dir/mapping_unique.txt > $work_dir/mapping_unique_filtered.txt
awk '{print $1"\t"$2}' $work_dir/mapping_unique_filtered.txt > $work_dir/mapping_chr.txt
awk '{print $1"\t"$3}' $work_dir/mapping_unique_filtered.txt > $work_dir/mapping_position.txt

plink --bfile $work_dir/genotypes_fa_flipped_fa --keep-allele-order --update-chr $work_dir/mapping_chr.txt --update-map $work_dir/mapping_position.txt --make-bed --out $work_dir/genotypes_fa_flipped_mapped_fa

#plink-1.9 --bfile $work_dir/genotypes_fa_flipped_mapped_fa --keep-allele-order --output-chr chrM --make-bed --out $work_dir/genotypes_fa_flipped_mapped_fa_formatted

awk 'BEGIN{FS=OFS="\t"} $1=="23" {$1="X"} $1=="24" {$1="Y"} $1=="25" {$1="XY"} $1=="26" {$1="MT"} {print}' $work_dir/genotypes_fa_flipped_mapped_fa.bim > $work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim

awk 'BEGIN{FS="\t";OFS="\t"}{print "chr"$1, ($4-1), $4, FNR, $0}' $work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed

# Updated directories, old script:
#$lift_dep/scripts/liftOver -bedPlus=3 -tab $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.bed $lift_dep/scripts/liftover/hg19ToHg38.over.chain.gz $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.unlifted.bed
# New Script
"$liftover_exec" -bedPlus=3 -tab $work_dir/genotypes_fa_flipped_fa_dropped.bim.h
g18.bed $lift_dep/hg19ToHg38.over.chain.gz $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.unlifted.bed

awk '{print $1":"($2+1)"-"$3}' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions

# Updated: Verify that each lifted BED record has a corresponding reference allele.alleles.samtools faidx $lift_dep/scripts/hg38.fa -r $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions | grep -v "^>" > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions.ref_alleles
bed="$work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed"
ref="$bed.regions.ref_alleles"

if [ "$(wc -l < "$bed")" -ne "$(wc -l < "$ref")" ]; then
    echo "ERROR: BED and reference allele row counts differ." >&2
    exit 1
fi

paste $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed <( cat $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.bed.regions.ref_alleles | tr '[:lower:]' '[:upper:]' ) > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.bed

awk '{ liftedChrNum=$1; gsub(/^chr/,"",liftedChrNum); origChrNum=$5; gsub(/^chr/,"", origChrNum); if (liftedChrNum!=origChrNum) next; hg18ref=$10; hg38ref=$11; if (hg18ref==hg38ref) print; }' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.bed > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed
awk '{varId=$6; hg38pos=$3; print varId, hg38pos}' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed > $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed.updated_positions

# ARGIND is GNU awk-specific; some default awk implementations lack it.
# Exclude rows that did not survive liftover and reference concordance checks.
awk '{ if (ARGIND==1) keep[$4]=1; else { if ((keep[FNR]+0)!=1) print $2; }  }' $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed $work_dir/genotypes_fa_flipped_mapped_fa_formatted.bim > $work_dir/genotypes_fa_flipped_fa_dropped.bim.to_be_dropped_after_liftover

plink --bfile $work_dir/genotypes_fa_flipped_mapped_fa --keep-allele-order --exclude $work_dir/genotypes_fa_flipped_fa_dropped.bim.to_be_dropped_after_liftover --make-bed --out $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover
plink --bfile $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover --update-map $work_dir/genotypes_fa_flipped_fa_dropped.bim.hg18.lifted_to_hg38.with_genomic_ref.matching_a2_and_ref.bed.updated_positions --make-bed --keep-allele-order --out $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover_hg38

plink --bfile $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover_hg38 --make-bed --keep-allele-order --out $work_dir/$datasetname.NHW.fwd.hg38.qc

#plink-1.9 --bfile $work_dir/genotypes_fa_flipped_fa_dropped_droppedAfterLiftover_hg38 --update-chr $lift_dep/scripts/NHW/mapping.txt --keep-allele-order --make-bed --out $work_dir/$datasetname.NHW.fwd.hg38.qc
