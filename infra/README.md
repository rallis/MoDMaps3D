# infra/: datasets in AWS

Large published data (distances of the 2026 Vertebrata and Viruses maps) lives in a private S3 bucket, `modmaps3d-datasets` (us-east-1), and is served by CloudFront. The site is still static: it only fetches files from that address.

| File | Creates |
|---|---|
| `datasets-s3.yml` | The bucket: private, encrypted, kept if the stack is deleted |
| `datasets-cloudfront.yml` | The distribution, an Origin Access Control (only it can read the bucket), and CORS for `https://rallis.github.io` and the local server on port 8027 |
| `deploy.sh` | `AWS_PROFILE=<profile> ./deploy.sh [--plan]` deploys both (stacks `modmaps3d-datasets-s3` and `-cdn`) |

The account is whichever the profile signs in to; no account id is in these files. Files go under `<map id>/`, in the 100 x 100 blocks that `dists/` uses. CORS names scheme, host and port only, and does not stop `curl`; the data is public.
