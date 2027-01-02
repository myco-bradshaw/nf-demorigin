#!/usr/bin/env bash
# Stub runs (-stub: no real tools, minutes) over the pipeline's main switches, plus inputs that must be
# rejected with a clear message. Catches wiring, channel-shape, parameter-validation and samplesheet
# errors that the default test profile alone does not exercise.
#
#   tests/run_stub_matrix.sh [workdir]        (needs nextflow on PATH)
set -uo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
root=${1:-$(mktemp -d)}
mkdir -p "$root"
D=$here/tests/data/calling
fails=0
n=0

run() {   # run <expect: ok|fail> <expected message (fail)> <profile> [nextflow args...]
    local expect=$1 msg=$2 profile=$3; shift 3
    n=$((n + 1))
    local d="$root/case$n"
    rm -rf "$d"; mkdir -p "$d"
    # small resource ceilings for CI runners; the v2 cases rely on the test profiles' own ceilings
    local limits=(-c "$here/tests/stub_limits.config")
    [ "${NXF_SYNTAX_PARSER:-}" = v2 ] && limits=()
    ( cd "$d" && nextflow run "$here" -profile "$profile" -stub "${limits[@]}" --outdir o -ansi-log false "$@" > run.log 2>&1 )
    local rc=$?
    local label="[$profile $*]"
    if [ "$expect" = ok ]; then
        if [ $rc -eq 0 ] && grep -q "demorigin finished" "$d/run.log"; then
            echo "PASS $label ($(grep -c WARN "$d/run.log") warnings)"
        else
            echo "FAIL $label (exit $rc) — see $d/run.log"; grep -m5 -E "ERROR|Error|^\s*\*" "$d/run.log" | sed 's/^/     /'
            fails=$((fails + 1))
        fi
    else
        if [ $rc -ne 0 ] && grep -q -- "$msg" "$d/run.log"; then
            echo "PASS $label rejected: $msg"
        else
            echo "FAIL $label should have been rejected with: $msg (exit $rc) — see $d/run.log"
            fails=$((fails + 1))
        fi
    fi
}

# samplesheets for the rejection cases (absolute paths to the bundled test reads)
mk() { awk -F, -v D="$D" 'BEGIN{OFS=","} NR==1{print; next} {$3=D"/"$3; $4=D"/"$4; print}' "$D/samplesheet.csv"; }
mk > "$root/ok.csv"
: > "$root/dummy.g.vcf.gz"
{ mk; echo "P0_0,P0,,,,,2010,,$root/dummy.g.vcf.gz"; } > "$root/gvcf_plus_reads.csv"
{ mk | sed '3s/,P0,/,P1,/'; } > "$root/two_pops.csv"
# year / is_historical given on only one of a sample's rows: applies to all of its rows
mk | awk -F, 'BEGIN{OFS=","} $1=="P1_3"{n++; $6=""; if(n==2) $7=""} {print}' > "$root/year_one_row.csv"
mk | awk -F, 'BEGIN{OFS=","} $1=="P1_3"{n++; if(n==2) $6="false"} {print}' > "$root/hist_disagree.csv"
# a TSV samplesheet made by scripts/make_samplesheet.py from the test reads and a metadata table
awk -F, 'NR==1{print "sample\tpopulation\tyear"; next} !s[$1]++{print $1"\t"$2"\t"$7}' "$D/samplesheet.csv" > "$root/meta.tsv"
python3 "$here/scripts/make_samplesheet.py" reads --reads "$D/reads" --metadata "$root/meta.tsv" \
    --out "$root/made.tsv" --library-regex 'lib[A-Za-z0-9]+' 2> "$root/made.log" || { echo "FAIL make_samplesheet.py"; cat "$root/made.log"; }

# per-sample ploidy: two haploid samples in the samplesheet, three in a --sample_ploidy table
mk | awk -F, 'BEGIN{OFS=","} NR==1{print $0",ploidy"; next} {print $0","(($1=="P0_0"||$1=="P2_0")?"haploid":"")}' > "$root/ploidy.csv"
# (header named like a metadata column; one misspelt name, which must only be warned about)
printf 'Sample_name,ploidy\nP0_0,haploid\nP1_12,haploid\nP3_34,1\nP9_99,haploid\n' > "$root/sample_ploidy.csv"
printf 'sample,ploidy\nP0_0,diploid\n' > "$root/diploid_only.csv"
# population refinement (scripts/refine_populations.py output): P1 split into two lineages, P3 left out
awk 'BEGIN{OFS="\t"; print "sample","original_population","new_population","action","reason"}
     !/^#/ && NF>=2 {np=$2; a="unchanged"
       if ($2=="P1") {np=($1 ~ /[0-4]$/) ? "P1_L1" : "P1_L2"; a="relabelled"}
       if ($2=="P3") {np=""; a="excluded"}
       print $1,$2,np,a,""}' "$here/tests/data/popmap_raw.txt" > "$root/refine_samples.tsv"
{ cat "$here/tests/data/coords.csv"; echo "P1_L1,40.8,-97.0"; echo "P1_L2,41.5,-96.0"; } > "$root/refine_coords.csv"
# a finished run's folder for --refine_populations <previous run> (stub files: the refinement stub keeps every population)
mkdir -p "$root/prevrun/structure" "$root/prevrun/qc" "$root/norun/qc"
: > "$root/prevrun/structure/introductions_regions.tsv"; : > "$root/prevrun/structure/introductions_lineages.tsv"
printf 'sample\tpopulation\n' > "$root/prevrun/qc/sample_qc.tsv"; cp "$root/prevrun/qc/sample_qc.tsv" "$root/norun/qc/"
# --- must succeed
run ok "" test
run ok "" test --population_refinement "$root/refine_samples.tsv" --pop_coords "$root/refine_coords.csv" --pop_sets auto --remove_relatives --sample_years "$here/tests/data/sample_years.csv" --scale_length_by_site_filters
run ok "" test --refine_populations "$root/refine_samples.tsv" --pop_coords "$root/refine_coords.csv" --pop_sets auto
run ok "" test --refine_populations auto --pop_sets auto --remove_relatives
run ok "" test --refine_populations "$root/prevrun" --pop_sets auto
run ok "" test --refine_populations off --pilot
run ok "" test --skip_qc --thin_window null --ploidy haploid --transversions_only
run ok "" test --pilot
run ok "" test --pilot --model_structures "1,1,1;1,2,2" --test_migration
run ok "" test --model_structures '1,1,1;1,2,2' --test_migration --mutation_rate 0.00000001 --callable_length 40000000
run ok "" test_calling
run ok "" test_calling --damage_mask_bp 3 --mutation_rate 0.0000001 --skip_genotype_qc
run ok "" test_calling --damage_mask_bp 0 --exclude_mixed --skip_gadma
run ok "" test_calling --input "$root/ok.csv" --skip_origin
run ok "" test --mutation_rate 0.00000001 --callable_length 40000000 --generation_time 1 --mutation_rate_range '0.000000005,0.00000002' --generation_time_range '0.5,2' --sampling_year 1990
run ok "" test_calling --damage_mask_mode all
run ok "" test --pop_sets auto
# only the tree each set's check supports is fitted (the stub check supports the first population's): one fit per set
run ok "" test --pop_sets auto --topologies supported
count() { grep -oF -- "$1" "$root/case$n/run.log" | wc -l; }
sets=$(count ":TREE_CHECK ("); fits=$(count ":GADMA_INFERENCE:GADMA (")
if [ "$sets" -gt 1 ] && [ "$fits" -eq "$sets" ]; then echo "PASS   $fits fits for $sets population sets"
else echo "FAIL   $fits fits for $sets population sets"; fails=$((fails + 1)); fi
run ok "" test_calling --input "$root/year_one_row.csv"
# absolute units with collection years: MUSEUM_BIAS wiring, and the calling route's callable length
run ok "" test --mutation_rate 0.00000001 --callable_length 40000000 --generation_time 1 --sample_years "$here/tests/data/sample_years.csv"
run ok "" test_calling --mutation_rate 0.00000001 --generation_time_range '0.5,2' --thin_all
run ok "" test_calling --input "$root/made.tsv"
run ok "" test_calling --input "$root/ploidy.csv"
run ok "" test --sample_ploidy "$root/sample_ploidy.csv" --skip_qc
run ok "" test --sample_ploidy "$root/sample_ploidy.csv" --mutation_rate 0.00000001 --callable_length 40000000 --generation_time 1 --sample_years "$here/tests/data/sample_years.csv"
# no --mutation_rate: relative units, with the temporal-signal step and each --dating_rate
run ok "" test --callable_length 40000000 --generation_time_range 0.5,2 --sample_years "$here/tests/data/sample_years.csv"
run ok "" test --callable_length 40000000 --dating_rate temporal --sample_years "$here/tests/data/sample_years.csv"
run ok "" test --temporal_signal false --sample_years "$here/tests/data/sample_years.csv"
run fail "dating_rate" test --dating_rate sometimes
# --- demographic method: DIYABC Random Forest instead of, or beside, GADMA; the haplotype checks' switch
run ok "" test --demography diyabc --diyabc_source P0 --diyabc_regions 'P1,P2,P3' --diyabc_second_arrival P3
diy=$(count ":DIYABC_SIMULATE ("); fits=$(count ":GADMA_INFERENCE:")
if [ "$diy" -ge 2 ] && [ "$fits" -eq 0 ]; then echo "PASS   $diy DIYABC runs, no GADMA"
else echo "FAIL   $diy DIYABC runs, $fits GADMA steps"; fails=$((fails + 1)); fi
# a second question: twice the runs, and its own files beside the first one's
run ok "" test --demography diyabc --diyabc_source P0 --diyabc_regions 'P1,P2,P3' --diyabc_test_origin true
two=$(count ":DIYABC_SIMULATE ("); made=$(ls "$root/case$n"/o/diyabc 2>/dev/null | grep -cE '^(scenarios|scenarios_origin|diyabc_groups|diyabc_origin_groups)\.t')
if [ "$two" -eq $((2 * diy)) ] && [ "$made" -eq 4 ]; then echo "PASS   route and origin side by side"
else echo "FAIL   $two DIYABC runs for two questions, $made of 4 files"; fails=$((fails + 1)); fi
run ok "" test --demography 'gadma,diyabc' --diyabc_source P0 --diyabc_regions 'P1,P2' --sample_years "$here/tests/data/sample_years.csv"
# P3 is left out by the refinement table: DIYABC falls back to the original regions
run ok "" test --demography diyabc --diyabc_source P0 --diyabc_regions 'P2,P3' --refine_populations "$root/refine_samples.tsv" --pop_coords "$root/refine_coords.csv"
run ok "" test --demography none --skip_haplotype_checks
if grep -qE ":(GADMA|DIYABC|HAPLOTYPE)[A-Z_]*" "$root/case$n/run.log"; then echo "FAIL   --demography none ran a model"; fails=$((fails + 1)); fi
printf '[populations]\nP0 P1\n[scenario a | a]\nN1 N1\n0 sample 1\n0 sample 2\nt0 merge 1 2\n' > "$root/histories.txt"
run ok "" test --demography diyabc --diyabc_scenarios "$root/histories.txt" --skip_haplotype_checks
run fail "writes its own histories" test --demography diyabc --diyabc_scenarios "$root/histories.txt" --diyabc_test_origin true
run ok "" test --demography 'gadma,diyabc' --diyabc_source P0 --diyabc_regions 'P1,P2' --pilot
run fail "choose gadma, diyabc" test --demography bpp
run fail "needs to know what to compare" test --demography diyabc
run fail "name population(s) this run does not have: PX" test --demography diyabc --diyabc_source P0 --diyabc_regions 'P1,PX'
run fail "is not one of --diyabc_regions" test --demography diyabc --diyabc_source P0 --diyabc_regions 'P1,P2' --diyabc_second_arrival P4
run fail "takes two or three different populations" test --demography diyabc --diyabc_source P0 --diyabc_regions 'P1,P2,P3,P4'
# Nextflow's strict syntax (the default parser from 26.04): the calling route with lanes and libraries.
# Nextflow 25.10's preview of it drops the params of configs a profile includes (fixed in 26.04), so these run
# on 26.04 or later only.
nxf_ver=$(nextflow -version 2>/dev/null | sed -n 's/.*version \([0-9][0-9]*\.[0-9][0-9]*\).*/\1/p' | head -1)
if [ -n "$nxf_ver" ] && [ "$(printf '%s\n26.04\n' "$nxf_ver" | sort -V | head -1)" = "26.04" ]; then
    NXF_SYNTAX_PARSER=v2 run ok "" test_calling --pop_sets auto
    NXF_SYNTAX_PARSER=v2 run ok "" test --pop_sets auto
else
    echo "SKIP strict-syntax cases (Nextflow ${nxf_ver:-?} < 26.04)"
fi
# --- must be rejected with a clear message
run fail "--damage_mask_bp" test_calling --damage_mask_bp abc
run fail "no longer an option" test --max_cpus 4
run fail "leave --damage_mask_bp unset" test_calling --damage_mask_bp auto
run fail "either --vcf or --input" test --input "$root/ok.csv" --reference "$D/reference.fa"
run fail "rows give different populations" test_calling --input "$root/two_pops.csv"
run fail "a gvcf row must be the sample's only row" test_calling --input "$root/gvcf_plus_reads.csv"
run fail "rows disagree on is_historical" test_calling --input "$root/hist_disagree.csv"
run fail "some samples are marked diploid" test --ploidy haploid --sample_ploidy "$root/diploid_only.csv"
run fail "not in the refined populations" test --population_refinement "$root/refine_samples.tsv" --pop_coords "$root/refine_coords.csv" --pop_sets 'P0,P1,P2'
run fail "has no coordinates for the refined" test --population_refinement "$root/refine_samples.tsv" --pop_sets auto
run fail "which --pilot turns off" test --refine_populations auto --pilot
run fail "PX. in --pop_sets not found among the model populations" test --pop_sets P0,PX,P4
run fail "no introductions_regions.tsv in that folder" test --refine_populations "$root/norun" --pop_sets auto
run fail "no such folder or file" test --refine_populations "$root/missing_run"
run fail "not both" test --refine_populations auto --population_refinement "$root/refine_samples.tsv"
run fail "refine_split_evidence" test --refine_populations auto --refine_split_evidence weak

# --- population selection (1.22.0)
printf 'population,include,latitude,longitude,role,origin\nP0,yes,40.0,-100.0,ingroup,yes\nP1,no,40.8,-97.0,ingroup,no\nP2,yes,41.6,-94.0,ingroup,yes\nP3,,42.4,-91.0,ingroup,yes\nP4,no,43.2,-88.0,ingroup,no\nOUT,yes,,,outgroup,no\n' > "$root/pops.csv"
printf 'P0\nP2\nP4\n' > "$root/pops.txt"
run ok "" test --populations 'P0,P2,P4' --pop_sets 'P0,P2,P4'
run ok "" test --populations "$root/pops.txt" --exclude_samples 'P0_0,P2_1' --pop_sets 'P0,P2,P4'
run ok "" test --populations "$root/pops.csv" --pop_coords false --origin_pops 'P0,P2,P3' --pop_sets 'P0,P2,P3'
run ok "" test_calling --populations 'P0,P1' --projections auto
run fail "which no sample has" test --populations 'P0,P9'
run fail "--origin_pops" test --populations "$root/pops.csv" --pop_coords false --pop_sets 'P0,P2,P3'

# --- any species, any populations: names that look like other things, samples that are numbers; a header line; nothing optional given
awk 'BEGIN{m["P0"]="North_Sea"; m["P1"]="NA"; m["P2"]="on"; m["P3"]="No"; m["P4"]="n1"; m["OUT"]="Out_1"; print "sample population"}
     !/^#/ && NF>=2 {print $1, m[$2]}' "$here/tests/data/popmap_raw.txt" > "$root/names.txt"
awk -F, 'BEGIN{OFS=","; m["P0"]="North_Sea"; m["P1"]="NA"; m["P2"]="on"; m["P3"]="No"; m["P4"]="n1"} NR==1{print; next} {$1=m[$1]; print}' \
    "$here/tests/data/coords.csv" > "$root/names.csv"
run ok "" test --popmap "$root/names.txt" --pop_coords "$root/names.csv" --outgroup_pop Out_1 --pop_sets 'North_Sea,NA,No;on,n1' --projections auto --origin_pops 'NA,No,North_Sea'
mk | awk -F, 'BEGIN{OFS=","} NR==1{print $0",ploidy"; next} {sub(/^P[0-9]*_/,"",$1); $1=$2"00"$1; sub(/^P/,"",$1); print $0",2"}' > "$root/numbers.csv"
run ok "" test_calling --input "$root/numbers.csv" --pop_coords false --skip_origin
awk '$2=="P0" || $2=="P3"' "$here/tests/data/popmap_raw.txt" > "$root/two.txt"
run ok "" test --popmap "$root/two.txt" --outgroup_pop false --ancestral none --pop_coords false --skip_origin --pop_sets false --projections auto --ploidy haploid
if grep -qE ":(PSI_ORIGIN|DIVERSITY_CLINE)" "$root/case$n/run.log"; then echo "FAIL   --skip_origin ran the origin step"; fails=$((fails + 1)); fi
run ok "" test --refine_populations auto --pop_sets auto --pop_coords false --skip_origin
run fail "The origin step needs a location for every population" test --pop_coords false
# projections stay with their populations when the trees reorder them
run ok "" test --pop_sets 'P0,P2,P4' --projections '10,12,8'
if grep -q '"P4","P0","P2"\], "projections": "8,10,12"' "$root/case$n/o/sfs/P0-P2-P4__P4-P0-P2.json"; then echo "PASS   projections follow the populations"
else echo "FAIL   projections: $(cat "$root/case$n"/o/sfs/*.json)"; fails=$((fails + 1)); fi
sed 's/P1$/Île/' "$here/tests/data/popmap_raw.txt" > "$root/accent.txt"
run fail "'Île' -> 'le'" test --popmap "$root/accent.txt"
sed 's/P1$/1/' "$here/tests/data/popmap_raw.txt" > "$root/number.txt"
run fail "'1' -> 'pop1'" test --popmap "$root/number.txt"
{ cat "$here/tests/data/popmap_raw.txt"; echo "P0_0 P3"; } > "$root/twice.txt"
run fail "listed with more than one population: P0_0" test --popmap "$root/twice.txt"
run fail "no sample has this population" test --outgroup_pop Outgroup
run fail "no built-in mutation" test --mutation_rate_default 0.00000002
run fail "give one number of chromosomes for each population" test --pop_sets 'P0,P1'
run fail "need your cluster's partitions" test,slurm_tiered

echo
echo "$((n - fails)) of $n cases passed"
[ $fails -eq 0 ]
