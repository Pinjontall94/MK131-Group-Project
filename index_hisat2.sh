#!/bin/bash

PROJ_ROOT="/vol/mk131vm02b"
REF_DIR="$PROJ_ROOT/Reference"
OUTPUT_DIR="$REF_DIR/hisat2"

if [ $PWD != "$PROJ_ROOT" ]; then
	echo "Usage: Please run $(basename $0) in $PROJ_ROOT"
	exit 0
fi

cd "$REF_DIR"

hisat2-build \
  --large-index \
  --threads $(( $(nproc) - 1 )) \
  Vfaba.Tiffany.v1.transcripts.fa \
  "$OUTPUT_DIR"/Vfaba.Tiffany.v1
