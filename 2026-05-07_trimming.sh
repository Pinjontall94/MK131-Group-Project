#!/bin/bash
# Script for QC

datadir="/vol/mk131vm02/Rawdata"
outputdir="/vol/mk131vm02/Trimmed_data"

cd $datadir

for file in $(ls *.fq.gz | sed -r 's/_[12].fq.gz//' | uniq)
do
    echo $file

    java -jar /usr/share/java/trimmomatic.jar PE \
    ${file}_1.fq.gz \
    ${file}_2.fq.gz \
    $outputdir/${file}_paired_trimmed_1.fq.gz \
    $outputdir/${file}_unpaired_trimmed_1.fq.gz \
    $outputdir/${file}_paired_trimmed_2.fq.gz \
    $outputdir/${file}_unpaired_trimmed_2.fq.gz \
    HEADCROP:10 \
    ILLUMINACLIP:$datadir/polyA.fa:2:30:10 \
    MINLEN:36

done