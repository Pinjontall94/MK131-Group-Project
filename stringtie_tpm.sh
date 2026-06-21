#!/bin/bash

PROJ_ROOT="/vol/mk131vm02b"
DATA_DIR="$PROJ_ROOT/Alignment/testset/hisat2/paired"
REF_DIR="$PROJ_ROOT/Reference"
OUTPUT_DIR="$PROJ_ROOT/TPM/testset/hisat2"
THREADS=$(( $(nproc) - 1))

if [ $PWD != "$PROJ_ROOT" ]; then
	echo "Usage: Please run $(basename $0) in $PROJ_ROOT"
	exit 0
fi

cd "$DATA_DIR"

for i in *.bam; do
  echo "processing $i..."
  date
  stringtie "$i" -p "$THREADS" \
    -G $REF_DIR/Vfaba.Tiffany.v1.gff3 \
    -o $OUTPUT_DIR/$file"_TPM.gtf" \
    -B \
    -A $OUTPUT_DIR/$file"_gene_abundance.txt"
done