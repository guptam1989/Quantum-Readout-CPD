#!/usr/bin/env bash
# Raw data not shipped in the zip. Run from the project root. Needs curl, unzip. Each download is verified by size where the server reports it.
set -u
mkdir -p data/motionsense data/wisdm data/pamap2 data/cwru data/afdb
dl() { curl -L -s --retry 5 -C - -o "$2" "$1" || echo "FAILED: $1"; }

dl "https://github.com/mmalekzadeh/motion-sense/raw/master/data/A_DeviceMotion_data.zip" data/motionsense/A_DeviceMotion_data.zip
dl "https://www.cis.fordham.edu/wisdm/includes/datasets/latest/WISDM_ar_latest.tar.gz" data/wisdm/WISDM_ar_latest.tar.gz
dl "https://archive.ics.uci.edu/static/public/231/pamap2+physical+activity+monitoring.zip" data/pamap2/pamap2.zip

# CWRU bearing (file numbers: healthy 97-100; faults 109-112,122-125,135-138,174-177,189-192,201-204,213-217,226-229,238-241)
for i in 97 98 99 100 109 110 111 112 122 123 124 125 135 136 137 138 174 175 176 177 189 190 191 192 201 202 203 204 213 214 215 217 226 227 228 229 238 239 240 241; do
  u="https://engineering.case.edu/sites/default/files/$i.mat"
  want=$(curl -sIL "$u" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
  for t in 1 2 3 4 5 6; do
    have=$(stat -c %s "data/cwru/$i.mat" 2>/dev/null || echo 0)
    [ "$have" = "$want" ] && break
    [ "$have" -gt "${want:-0}" ] && rm -f "data/cwru/$i.mat"
    curl -L -s -C - -o "data/cwru/$i.mat" "$u"
  done
  have=$(stat -c %s "data/cwru/$i.mat" 2>/dev/null || echo 0)
  [ "$have" = "$want" ] || echo "INCOMPLETE: $i.mat ($have of $want)"
done

# MIT-BIH AFDB (set aside; only needed to rerun A3/A4 ECG): see https://physionet.org/content/afdb/1.0.0/
# wget -r -N -c -np -nH --cut-dirs=3 -P data/afdb https://physionet.org/files/afdb/1.0.0/

# parse into caches (needs numpy, scipy)
python -I src/data_a5.py --build motionsense,wisdm,cwru,pamap2
