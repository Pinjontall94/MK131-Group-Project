#!/bin/bash

KALLISTO_IDX="$1"
REFERENCE_GENOME="$2"

if [ $# -ne 2 ] || [ ! -f "$REFERENCE_GENOME" ]; then
	echo "Usage: $(basename $0) kallisto_index reference_genome"
	exit 0
fi

kallisto index -i "$KALLISTO_IDX" "$REFERENCE_GENOME"