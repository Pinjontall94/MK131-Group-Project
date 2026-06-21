#!/bin/bash

PROJ_ROOT="/vol/mk131vm02b"
INPUT_DIR="$PROJ_ROOT/Trimmed_data"
REF_DIR="$PROJ_ROOT/Reference/hisat2"
OUTPUT_DIR="$PROJ_ROOT/Alignment/testset/hisat2"
LOG_DIR="$PROJ_ROOT/logs"

cd $INPUT_DIR

for file in $(ls *.fq.gz | sed -r 's/_[12].fq.gz//' | uniq); do
    date
    echo "Processing $file..."
    hisat2 \
      -1 $file'_1.fq.gz' \
      -2 $file'_2.fq.gz' \
      -p $(( $(nproc) - 1 )) \
      -x $REF_DIR/Vfaba.Tiffany.v1 \
      -S $OUTPUT_DIR/$file'.sam' 2>> $LOG_DIR/'HISAT2_report_'$file
    cd $OUTPUT_DIR

    # make bam (binary sam)
    samtools view -bS $file'.sam' > $file'.bam' 2>> $LOG_DIR/'HISAT2_report_'$file
    echo $file'.bam'
    # dedup
    samtools rmdup -s $file'.bam' $file'_collapsed.bam'
    echo $file'_collapsed.bam'
    rm $file'.sam'
    # sort
    samtools sort $file'_collapsed.bam' -o $file'_sorted.bam'
    rm $file'.bam' $file'_collapsed.bam'
    cd $INPUT_DIR
    echo "Finished processing $file!"
done