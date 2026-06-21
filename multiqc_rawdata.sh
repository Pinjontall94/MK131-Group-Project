#!/bin/bash
# Author: Sammi Johnson
# Date: 03.05.2026
# License: GPL-3.0-or-later
# Dependencies: bash fastqc multiqc

# Global variables
DATA_DIR="$1"
FASTQC_DIR="$2"

# Input and CWD Validation
if [ $# -ne 2 ] || [ "$PWD" != "/vol/mk131vm02" ] || [ ! -d "$1" ]; then
	echo "Usage: $(basename $0) data_dir output_dir"
	echo "Ensure Rawdata exist, then run this script" 
	exit 0
fi

# Make output directory if it doesn't already exist
if [ ! -d "$2" ]; then
	mkdir "$2"
fi

# functions
fastqc_loop() {
	for file in "$DATA_DIR"/*.fq.gz; do
		echo "$file"
		fastqc "$file" -o "$FASTQC_DIR"
	done
}

generate_report() {
	cd "$FASTQC_DIR"
	multiqc .
}

# Program starts here
fastqc_loop
generate_report
