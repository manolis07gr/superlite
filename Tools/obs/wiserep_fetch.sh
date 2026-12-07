#!/bin/bash
# fetch all public spectra of a WISeREP object: fetch.sh <name, e.g. 2019hgp>
n=$1; o=$(curl -s --max-time 60 -A "Mozilla/5.0" "https://www.wiserep.org/search?&name=$n" | grep -o 'href="/object/[0-9]*"' | head -1 | grep -o '[0-9]*')
mkdir -p $n; curl -s --max-time 60 -A "Mozilla/5.0" "https://www.wiserep.org/object/$o" | grep -o 'href="https://www.wiserep.org/system/files/uploaded/[^"]*\.\(ascii\|txt\|spec\|dat\|flm\)"' | sed 's/href="//;s/"$//' | sort -u | while read u; do f=$n/$(basename "$u"); [ -s "$f" ] || curl -s -f --max-time 60 -A "Mozilla/5.0" -o "$f" "$u"; sleep 0.5; done
