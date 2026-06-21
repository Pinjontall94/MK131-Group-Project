#!/bin/bash

PROJ_ROOT="/vol/mk131vm02b"
DATA_DIR="$PROJ_ROOT/Alignment/testset/hisat2/paired"
OUTPUT_DIR="$PROJ_ROOT/TPM/testset/hisat2/featureCounts"
ANNOTATION="/vol/mk131vm02b/Reference/Vfaba.Tiffany.v1.gff3"
THREADS=$(( $(nproc) - 1 ))

if [ $PWD != "$PROJ_ROOT" ]; then 
    echo "Usage: Run $(basename $0) in $PROJ_ROOT"
    exit 0
fi 

cd $DATA_DIR
featureCounts \
    -p \
    --countReadPairs \
    -t gene \
    -g ID \
    -a $ANNOTATION \
    -o counts_genelevel.txt \
    *.bam