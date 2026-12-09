#!/bin/bash
# UniRef30 (ColabFold MSA DB) builder — runs as a Compute Engine VM STARTUP SCRIPT.
#
# Downloads + indexes ColabFold's UniRef30 2302 (the prebuilt .db form) onto the attached data disk,
# then shuts the VM down. NO GPU. Idempotent + resumable: safe to reboot/rerun; a finished build is
# skipped. The disk (device-name=uniref30-data) persists after the VM is deleted and is mounted
# READ-ONLY by the GPU fold jobs later. Launched by uniref30_launch.sh.
#
# Watch progress: `gcloud compute ssh uniref30-builder --zone <zone> --command 'sudo tail -f /var/log/uniref30_build.log'`
# Done when the VM STOPS and /mnt/colabfold_db/UNIREF30_READY exists on the disk.
set -euo pipefail
exec > /var/log/uniref30_build.log 2>&1
echo "=== uniref30 build start $(date) on $(hostname) ==="

DEV=/dev/disk/by-id/google-uniref30-data        # the attached data disk (device-name at create time)
MNT=/mnt/colabfold_db

# Format the data disk once (first boot only), then mount it.
if ! blkid "$DEV" >/dev/null 2>&1; then
  echo "formatting $DEV (first boot)"; mkfs.ext4 -F "$DEV"
fi
mkdir -p "$MNT"
mountpoint -q "$MNT" || mount "$DEV" "$MNT"
cd "$MNT"

if [ -f UNIREF30_READY ]; then
  echo "UNIREF30_READY already present — nothing to do"; shutdown -h now; exit 0
fi

# Static mmseqs for the index step (no conda needed on this throwaway VM).
if [ ! -x "$MNT/mmseqs/bin/mmseqs" ]; then
  echo "fetching mmseqs"; wget -q https://mmseqs.com/latest/mmseqs-linux-avx2.tar.gz
  tar xzf mmseqs-linux-avx2.tar.gz && rm -f mmseqs-linux-avx2.tar.gz
fi
export PATH="$MNT/mmseqs/bin:$PATH"
export MMSEQS_FORCE_MERGE=1

dl() {                                           # resumable download, skip if already complete
  if [ -s "$2.done" ]; then echo "have $2"; return 0; fi
  echo "downloading $2"; curl -fSL -C - -o "$2" "$1"; touch "$2.done"
}

# UniRef30 2302 ONLY (prebuilt .db form -> no tsv2exprofiledb). NOT the 2 TB envdb, NOT PDB templates.
dl "https://opendata.mmseqs.org/colabfold/uniref30_2302.db.tar.gz"          uniref30_2302.tar.gz
dl "https://opendata.mmseqs.org/colabfold/uniref30_2302_newtaxonomy.tar.gz" uniref30_2302_newtaxonomy.tar.gz

echo "extracting"
tar -xzf uniref30_2302.tar.gz
tar -xzf uniref30_2302_newtaxonomy.tar.gz
rm -f uniref30_2302.tar.gz uniref30_2302.tar.gz.done   # reclaim ~100 GB after extract

echo "indexing (createindex, CPU)"
mmseqs createindex uniref30_2302_db tmp1 --remove-tmp-files 1

# Taxonomy mapping fix + the symlinks colabfold_search expects (from ColabFold setup_databases.sh).
if [ -f uniref30_2302_db_mapping ]; then
  TAX=$(od -An -N4 -t x4 uniref30_2302_db_mapping | tr -d ' ')
  if [ "$TAX" != "0c170013" ]; then
    mmseqs createbintaxmapping uniref30_2302_db_mapping uniref30_2302_db_mapping.bin
    mv -f -- uniref30_2302_db_mapping.bin uniref30_2302_db_mapping
  fi
fi
ln -sf uniref30_2302_db_mapping  uniref30_2302_db.idx_mapping
ln -sf uniref30_2302_db_taxonomy uniref30_2302_db.idx_taxonomy

touch UNIREF30_READY
sync
echo "=== uniref30 build DONE $(date) — db under $MNT ==="
shutdown -h now
