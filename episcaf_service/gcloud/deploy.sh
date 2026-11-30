#!/usr/bin/env bash
# Run in Cloud Shell from the checkout for the lab project. Deploys the manual-gemini pilot web service.
set -euo pipefail
cd "$(dirname "$0")/../.."
mode=manual-gemini
web_account=episcaf-inbox
project=$(gcloud config get-value project)
region=us-central1
number=$(gcloud projects describe "$project" --format='value(projectNumber)')
web="$web_account@$project.iam.gserviceaccount.com"
requests="episcaf-requests-$number"
results="episcaf-results-$number"
repo="$region-docker.pkg.dev/$project/episcaf-pilot"
tag=$(git rev-parse --short=12 HEAD)
env_vars="EPISCAF_PILOT_MODE=$mode,EPISCAF_REQUEST_BUCKET=$requests,EPISCAF_RESULT_BUCKET=$results,EPISCAF_DISCOTOPE=biolib"
web_image="$repo/web:$tag"
web_resources=(--memory=2Gi --cpu=2 --timeout=300)
apis=(run.googleapis.com iam.googleapis.com cloudbuild.googleapis.com artifactregistry.googleapis.com storage.googleapis.com)
gcloud services enable "${apis[@]}"
gcloud iam service-accounts describe "$web" >/dev/null 2>&1 ||
  gcloud iam service-accounts create "$web_account"
for bucket in "$requests" "$results"; do
  gcloud storage buckets describe "gs://$bucket" >/dev/null 2>&1 ||
    gcloud storage buckets create "gs://$bucket" --location="$region" --uniform-bucket-level-access --public-access-prevention
done
gcloud artifacts repositories describe episcaf-pilot --location="$region" >/dev/null 2>&1 ||
  gcloud artifacts repositories create episcaf-pilot --repository-format=docker --location="$region"
gcloud storage buckets add-iam-policy-binding "gs://$requests" --member="serviceAccount:$web" --role=roles/storage.objectUser >/dev/null
gcloud storage buckets add-iam-policy-binding "gs://$results" --member="serviceAccount:$web" --role=roles/storage.objectViewer >/dev/null
gcloud builds submit . --config=episcaf_service/gcloud/build-web.yaml --substitutions="_WEB=$web_image"
gcloud run deploy episcaf-pilot --image="$web_image" --region="$region" --service-account="$web" --allow-unauthenticated \
  --min-instances=0 "${web_resources[@]}" --set-env-vars="$env_vars"
pilot_url=$(gcloud run services describe episcaf-pilot --region="$region" --format='value(status.url)')
printf 'episcaf: %s/home.html\n' "$pilot_url"
