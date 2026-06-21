#!/bin/bash

PROJ_ROOT="/vol/mk131vm02b"
INPUT_DIR="$PROJ_ROOT/Trimmed_data"
INDEX="$PROJ_ROOT/Reference/kallisto/kallisto_index.idx"
OUTPUT_DIR="$PROJ_ROOT/Alignment/testset/kallisto"

cd $INPUT_DIR

for file in $(ls *.fq.gz | sed -r 's/_[12].fq.gz//' | uniq); do
    date
    echo "Kallisto started for $file"
    kallisto quant -t $(( $(nproc) - 1)) \
        -i $INDEX \
        -o $OUTPUT_DIR/$file'_quant' \
        $file'_1.fq.gz' $file'_2.fq.gz'
done