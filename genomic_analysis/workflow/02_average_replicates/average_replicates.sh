#!/bin/bash

input_file="replicate_pairs.txt"
log_file="average_bigwigs.log"
bw_dir="${BW_DIR:-../../data/bigwig_per_replicate}"  # <-- Change this to your actual directory containing .bw files
max_jobs=4  # Adjust this to control how many parallel jobs run at once

mkdir -p logs
echo "Starting bigWig averaging in parallel - $(date)" > "$log_file"

# Function to run bigwigCompare for a replicate pair
run_bigwig_compare() {
  local rep1="$1"
  local rep2="$2"
  local output="$3"
  local log_sub="logs/$(basename "${output%.*}").log"

  echo "Processing: $rep1 + $rep2 -> $output" | tee -a "$log_file"

  if [[ ! -f "$rep1" ]]; then
    echo "ERROR: File not found: $rep1" | tee -a "$log_file"
    return 1
  fi

  if [[ ! -f "$rep2" ]]; then
    echo "ERROR: File not found: $rep2" | tee -a "$log_file"
    return 1
  fi

  bigwigCompare \
    -b1 "$rep1" \
    -b2 "$rep2" \
    --operation mean \
    -o "$output" \
    --binSize 5 \
    --skipNAs \
    > "$log_sub" 2>&1

  if [[ $? -eq 0 ]]; then
    echo "Successfully created: $output" | tee -a "$log_file"
  else
    echo "ERROR while processing: $rep1 and $rep2" | tee -a "$log_file"
  fi
}

# Job control
job_count=0
while read -r rep1 rep2 output; do
  rep1_path="$bw_dir/$rep1"
  rep2_path="$bw_dir/$rep2"
  output_path="$bw_dir/$output"

  run_bigwig_compare "$rep1_path" "$rep2_path" "$output_path" &

  ((job_count++))
  if [[ $job_count -ge $max_jobs ]]; then
    wait
    job_count=0
  fi
done < "$input_file"

# Final wait in case any jobs are still running
wait
echo "Completed - $(date)" >> "$log_file"
