#! /usr/bin/env bash
# dependencies: utag (+ barbell), parallel, faster, nextflow (for -r)
# demultiplex custom utag (CDI/UDI) amplicon libraries with 'utag demux' or 'utag twopass' and lay out the results
# like ont-process-run.sh: processed/fastq/<sample>.fastq.gz, processed/samplesheet.*,
# processed/fastq-stats.tsv and optionally processed/faster-report.html
# utag's summary files (summary.tsv, unexpected.tsv, run_summary.csv, utag.log, inspect.txt) are kept
# in processed/utag (barbell/ intermediates are deleted); utag's run report goes to processed/run_summary.html

# p - path to the reads: fastq_pass, demux, combined or a single barcodeNN folder (searched recursively)
# c - (optional) samplesheet csv or xlsx, see 'utag demux -h'
#------------------------
# sample,plate,well
# Soil_A,1,A1
#------------------------
# without -c every plate-map well is a sample (Plate1-A1 ...)
# m - (optional) demux (default) or twopass: split by ONT barcode first, then by utag inside each ONT bin;
# the samplesheet can then have an ont-barcode column (NB01 or barcode01), reads go to
# processed/fastq/<sample>.fastq.gz, or <ONT bin>-<sample>.fastq.gz if a sample is in several ONT bins
# everything after -- is passed to utag demux/twopass, e.g. -- -c nbd --ont-barcode NB01 -t 16
# or with -m twopass: -- --dorado (reads already in barcodeNN folders), -- -k SQK-NBD114-96

# setup
# set -e
usage="$(basename "$0") [-p fastqpath] [-c samplesheet] [-m demux|twopass] [-h] [-r] [-s subsample] [-- utag options]

Demultiplex utag amplicon libraries with 'utag demux' or 'utag twopass', then cat/rename the per-sample fastq files
and run faster or faster-report on them, like ont-process-run.sh.
Results are saved in 'processed' next to fastqpath (for a barcodeNN folder: 'processed-barcodeNN'
in the run folder).
Options:
    -h  show this help text
    -p  (required) path to fastq_pass, demux, combined or a barcodeNN folder (searched recursively)
    -c  (optional) csv or Excel file with columns 'sample','plate','well' (or 'sample','utag-fwd','utag-rev');
        for -m twopass also 'ont-barcode' (e.g. NB01), without it every ONT bin is searched for all samples
    -m  (optional) demux (default): one utag library; twopass: several ONT barcodes, split by ONT barcode first,
        then by utag inside each ONT bin (files are named <ONT bin>-<sample> if the same
        sample is in several ONT bins, e.g. without 'ont-barcode'). twopass needs one of these after --:
        --dorado (reads already demultiplexed by Dorado/MinKNOW) or -k KIT (e.g. -k SQK-NBD114-96)
    -r  (optional flag) generate faster-report html file
    -s  (optional) subsample fastq files for html report gc, len, qscore and kmer calculations (default: 0.1, can be 0.1 to 1.0)
    --  options after this are passed to 'utag demux' or 'utag twopass' (e.g. -c nbd --ont-barcode NB01 -t 16), not -r/-o/--samplesheet"

makereport=false
subs=0.1
mode=demux

while getopts :hrc:m:p:s: flag
do
   case "${flag}" in
      h) echo "$usage"; exit;;
      c) infile=${OPTARG};;
      m) mode=${OPTARG};;
      p) fastqpath=${OPTARG%/};;
      r) makereport=true;;
      s) subs=${OPTARG};;
      :) printf "missing argument for -%s\n" "$OPTARG" >&2; echo "$usage" >&2; exit 1;;
     \?) printf "illegal option: -%s\n" "$OPTARG" >&2; echo "$usage" >&2; exit 1;;
   esac
done
shift $((OPTIND - 1))
[ "$1" == '--' ] && shift
# remaining "$@" are utag demux/twopass options

if [[ $mode != 'demux' && $mode != 'twopass' ]]; then
  echo "-m must be demux or twopass, not '$mode'" >&2
  echo "$usage" >&2; exit 1
fi

# mandatory arguments
if [ ! "$fastqpath" ]; then
  echo "argument -p must be provided"
  echo "$usage" >&2; exit 1
fi

if [[ ! -d ${fastqpath} ]] || { [ "$infile" ] && [[ ! -f ${infile} ]]; }; then
    echo "File ${infile} or directory ${fastqpath} does not exist" >&2
    exit 2
fi

for bin in utag faster parallel; do
    if ! command -v $bin > /dev/null; then
        echo "$bin not found on PATH" >&2
        exit 2
    fi
done

if [ -z "$(find "$fastqpath" -type f \( -name '*.fastq' -o -name '*.fastq.gz' -o -name '*.fq' -o -name '*.fq.gz' \) | head -1)" ]; then
    echo "Could not find any fastq files in $fastqpath" >&2
    exit 2
fi

# place processed in parent folder of $fastqpath, as ont-process-run.sh does;
# a barcodeNN folder sits inside fastq_pass, so use processed-barcodeNN in the run folder instead
if [[ $(basename "$fastqpath") =~ ^barcode[0-9]+$ ]]; then
    processed=$(dirname "$(dirname "$fastqpath")")/processed-$(basename "$fastqpath")
else
    processed=$(dirname "$fastqpath")/processed
fi

[ -d "$processed" ] && \
echo -e "Processed folder exists, will be deleted ...\n================================================================" && \
rm -rf "$processed"
mkdir -p "$processed/fastq"

# redirect all output to log file and terminal
exec > >(tee "$processed/.ont-process-utag.log") 2>&1

echo -e "Reads folder: $fastqpath\nResults: $processed\n================================================================"

samplesheet_args=()
if [ "$infile" ]; then
    cp "$infile" "$processed/samplesheet.${infile##*.}" # make a copy of the sample sheet
    samplesheet_args=(--samplesheet "$infile")
else
    echo -e "No samplesheet, every plate-map well is a sample...\n================================================================"
fi

# RStudio/Shiny set CLICOLOR_FORCE=1; barbell then writes ANSI codes into its output files
unset CLICOLOR_FORCE FORCE_COLOR

# utag works in a temp folder on local disk: barbell writes large tables and one file per tag pair,
# which is very slow on a network share (run folders usually are). Only the results are moved to
# processed, barbell/ is deleted. Set UTAG_TMPDIR (default: TMPDIR or /tmp) to use another local disk;
# it needs about 2-3x the size of the input reads.
# utag names its run_summary.html after the output folder, so use the run name for it (e.g. run1-barcode01)
tmp_base=${UTAG_TMPDIR:-${TMPDIR:-/tmp}}
utag_tmp=$(mktemp -d "${tmp_base%/}/utag-tmp-XXXXXX") || { echo "could not create a temp folder" >&2; exit 2; }
trap 'rm -rf "$utag_tmp"' EXIT INT TERM
echo -e "utag temp folder: $utag_tmp\n================================================================"
run_label=$(basename "$processed")
run_label=$(basename "$(dirname "$processed")")${run_label#processed}
utag_out="$utag_tmp/$run_label"

echo -e "Running utag $mode ...\n================================================================"
# no --gzip: barbell would compress every per-tag-pair file while trimming; the samples are compressed
# with pigz below instead
if ! utag "$mode" --color never -r "$fastqpath" -o "$utag_out" "${samplesheet_args[@]}" "$@"; then
    echo "utag $mode failed!" >&2
    exit 1
fi

# compress the per-sample files (local disk, in parallel)
if [ -n "$(find "$utag_out" -path "$utag_out/barbell" -prune -o -type f -name '*.fastq' -print | head -1)" ]; then
    echo -e "Compressing sample files ...\n================================================================"
    zip_cmd=$(command -v pigz || echo gzip)
    find "$utag_out/samples" "$utag_out/ont_bins" -type f -name '*.fastq' -print0 2> /dev/null |
        xargs -0 -r $zip_cmd -q
fi

# results are copied, not moved, out of the temp folder (deleted below): it is on another filesystem,
# and mv would try to keep the owner, which network shares refuse ("failed to preserve ownership")
# reads to processed/fastq, the folder name ont-process-run.sh uses: the contents of utag's samples/
# (<sample>.fastq.gz) and ont_bins/ (twopass --pass1-only); utag writes no file for 0-read samples
# twopass writes samples/<ONT bin>/<sample>: move them up into samples/. If any sample is in several ONT bins
# (no ont-barcode in the samplesheet) all files get the ONT bin in their name, so that none is overwritten
if [[ $mode == 'twopass' && -d "$utag_out/samples" ]]; then
    dups=$(tail -n +2 "$utag_out/summary.tsv" | cut -f2 | sort | uniq -d | head -1)
    for f in "$utag_out"/samples/*/*; do
        [ -f "$f" ] || continue
        prefix=''
        [ "$dups" ] && prefix="$(basename "$(dirname "$f")")-"
        mv "$f" "$utag_out/samples/$prefix$(basename "$f")"
    done
    find "$utag_out/samples" -mindepth 1 -type d -empty -delete
fi
for d in samples ont_bins; do
    if [ -d "$utag_out/$d" ] && [ -n "$(ls -A "$utag_out/$d")" ]; then
        cp -R "$utag_out/$d"/* "$processed/fastq/"
    fi
done
# utag's run report (read fate, patterns, metrics, plate heatmap) to processed/
[ -f "$utag_out/run_summary.html" ] && cp "$utag_out/run_summary.html" "$processed/"
mkdir -p "$processed/utag"
# ont_bins.tsv, pass1_*: twopass only
for f in summary.tsv unexpected.tsv decoys.tsv ont_bins.tsv run_summary.csv utag.log \
    barbell/inspect.txt barbell/pass1_kit.log barbell/pass1_inspect.txt; do
    [ -f "$utag_out/$f" ] && cp "$utag_out/$f" "$processed/utag/"
done
rm -rf "$utag_tmp"

# all per-sample (twopass --pass1-only: per-bin) read files
reads_files=()
while IFS= read -r f; do reads_files+=("$f"); done < <(
    find "$processed/fastq" -type f \( -name '*.fastq.gz' -o -name '*.fastq' \) 2> /dev/null | sort)
nsamples=${#reads_files[@]}
[ "$nsamples" -gt 0 ] &&
echo -e '================================================================' &&
echo "Running faster on $nsamples samples ..." &&
echo -e '================================================================' &&
echo -e "file\treads\tbases\tn_bases\tmin_len\tmax_len\tmean_len\tQ1\tQ2\tQ3\tN50\tQ20_percent\tQ30_percent" > "$processed/fastq-stats.tsv" &&
parallel -k faster -ts ::: "${reads_files[@]}" >> "$processed/fastq-stats.tsv" ||
echo "No fastq files found"

if [[ $makereport == 'true' ]]; then
    if [ "$nsamples" -gt 0 ]; then
        echo -e 'Running nextflow ...\n================================================================'
        nf_temp=$(mktemp -d)
        reads_abs=$(realpath "$processed/fastq")
        processed_abs=$(realpath "$processed")
        echo -e "nextflow run angelovangel/faster-report --reads $reads_abs --subsample $subs\n-----------------"
        if ( cd "$nf_temp" && nextflow run angelovangel/faster-report --reads "$reads_abs" --subsample $subs); then
            cp "$nf_temp/output/faster-report.html" "$processed_abs/"
            rm -rf "$nf_temp"
        else
            echo "nextflow faster-report failed!"
            rm -rf "$nf_temp"
        fi
    fi
fi

echo -e "================================================================\nDone!"
