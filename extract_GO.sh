#!/bin/bash
ANNOTATION_DIR=/vol/mk131vm02b/Annotation/output/

cd $ANNOTATION_DIR
awk 'BEGIN{FS="\t"; OFS="\t"}{print $1, $10}' Vfaba.Tiffany.v1.emapper.annotations > V.faba.Tiffany.v1.emapper.GO_extracted.csv