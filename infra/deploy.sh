#!/bin/bash
# Deploys the datasets stacks (bucket, then CloudFront) in us-east-1. One stage: prod.
#   AWS_PROFILE=<profile> ./deploy.sh --plan     create the change sets only, change nothing
#   AWS_PROFILE=<profile> ./deploy.sh            deploy
# The account is whichever the profile signs in to; it is not written in any file.
set -euo pipefail
cd "$(dirname "$0")"

EXEC_FLAG=""; [ "${1:-}" = "--plan" ] && EXEC_FLAG="--no-execute-changeset"
: "${AWS_PROFILE:?set AWS_PROFILE to the profile for this app}"
export AWS_DEFAULT_REGION=us-east-1
aws sts get-caller-identity --query Arn --output text >/dev/null || { echo "not signed in"; exit 1; }

deploy() {  # deploy <stack suffix> <template>
    echo "=== $1 ==="
    aws cloudformation deploy \
        --template-file "./$2" \
        --stack-name "modmaps3d-datasets-$1" \
        --no-fail-on-empty-changeset $EXEC_FLAG
}

deploy s3 datasets-s3.yml
# The CloudFront stack's bucket policy needs the bucket to exist, so a plan of it waits for the real bucket.
if [ -n "$EXEC_FLAG" ]; then echo "Plan only: review the change sets in the CloudFormation console."; exit 0; fi
deploy cdn datasets-cloudfront.yml
aws cloudformation describe-stacks --stack-name modmaps3d-datasets-cdn \
    --query "Stacks[0].Outputs[].[OutputKey,OutputValue]" --output text
