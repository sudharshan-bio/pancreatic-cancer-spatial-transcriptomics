#!/bin/bash
set -eu
mkdir -p data
while read -r name; do
  if [ ! -f "data/$name" ]; then
    curl --retry 3 -fsSL "https://ftp.ncbi.nlm.nih.gov/geo/samples/${name:0:7}nnn/${name:0:10}/suppl/$name" -o "data/$name.part"
    mv "data/$name.part" "data/$name"
  fi
done < inputs.txt
if [ ! -f data/hall.gmt ]; then curl -fsSL --retry 3 "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020" -o data/hall.gmt; fi
