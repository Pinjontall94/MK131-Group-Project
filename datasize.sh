#!/bin/bash
if [ ! -d "Rawdata" ] || [ $# -ne 0 ]; then
	echo -e "Usage: $0\nUse in /vol/mk131vm02 to check Rawdata size"; exit 0
fi

du -h Rawdata
