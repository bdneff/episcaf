#!/bin/bash
# Launch the UniRef30 (ColabFold MSA DB) builder VM. Run this from a checkout of the repo
# (Cloud Shell: `git clone https://github.com/bdneff/episcaf && cd episcaf`), after
# `gcloud config set project <your-project>`. No GPU needed — this is NOT blocked by the GPU quota hold.
#
# It creates a 1 TB data disk + a cheap CPU VM whose startup script (uniref30_build.sh) downloads and
# indexes UniRef30, then SHUTS ITSELF OFF. The disk persists (auto-delete=no) for the GPU fold jobs.
#
#   bash episcaf_service/gcloud/uniref30_launch.sh
#
# Override zone/machine with env vars if needed: ZONE=us-central1-b MACHINE=e2-standard-16 bash ...
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PROJECT="${PROJECT:-$(gcloud config get-value project 2>/dev/null)}"
ZONE="${ZONE:-us-central1-a}"
MACHINE="${MACHINE:-e2-standard-8}"          # 8 vCPU / 32 GB — within a new account's default CPU quota
DISK="${DISK:-uniref30-data}"
VM="${VM:-uniref30-builder}"

[ -n "$PROJECT" ] || { echo "No project set. Run: gcloud config set project <id>"; exit 1; }
echo "project=$PROJECT zone=$ZONE machine=$MACHINE disk=$DISK vm=$VM"

# 1 TB balanced PD: holds the ~400 GB indexed DB + download/extract headroom. Balanced (SSD-class) so
# mmseqs random reads are fast during folding. ~\$0.10/GB-mo -> a few \$ for the days we need it.
gcloud compute disks create "$DISK" --project="$PROJECT" --zone="$ZONE" \
  --size=1000GB --type=pd-balanced 2>/dev/null || echo "(disk $DISK already exists, reusing)"

gcloud compute instances create "$VM" --project="$PROJECT" --zone="$ZONE" \
  --machine-type="$MACHINE" \
  --disk="name=$DISK,device-name=uniref30-data,mode=rw,auto-delete=no" \
  --metadata-from-file=startup-script="$DIR/uniref30_build.sh" \
  --scopes=cloud-platform

cat <<EOF

Launched $VM. It is downloading + indexing UniRef30 now (hours). It SHUTS ITSELF OFF when done.

  Watch the log:
    gcloud compute ssh $VM --zone $ZONE --command 'sudo tail -f /var/log/uniref30_build.log'

  Done when the VM shows status TERMINATED:
    gcloud compute instances describe $VM --zone $ZONE --format='value(status)'

  After it's done, delete the VM (the DATA DISK persists):
    gcloud compute instances delete $VM --zone $ZONE --quiet
EOF
