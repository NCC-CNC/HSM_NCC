# One-time GCP setup: let GitHub Actions push the image to Artifact Registry

`.github/workflows/image.yaml` builds and tests the image after every push to `batch-automation` and pushes
it to `northamerica-northeast2-docker.pkg.dev/hip-computer-400213/sdm/sdm:<commit sha>`. Until the steps
below are done, it builds and tests but skips the push.

GitHub signs in to Google Cloud with **Workload Identity Federation**: for each run, GitHub issues a
short-lived token that Google accepts only from this repository and branch. No key is created or stored.
The service account it acts as can only write images to the `sdm` repository.

Cost: nothing for the identity setup; Artifact Registry storage is about USD 0.10 per GB per month
(images are a few GB; old ones can be cleaned up with a policy, step 7 below).

All steps in the GCP console (console.cloud.google.com), project **hip-computer-400213**.

## 1. Enable the APIs

APIs & Services → Library, search for and **Enable** each:
- Artifact Registry API
- IAM Service Account Credentials API
- Security Token Service API

## 2. Create the image repository

Artifact Registry → Repositories → **+ Create repository**:
- Name: `sdm`
- Format: Docker; Mode: Standard
- Location type: Region → `northamerica-northeast2 (Toronto)`
- Encryption: Google-managed; leave the rest as default → **Create**

## 3. Create the service account

IAM & Admin → Service Accounts → **+ Create service account**:
- Name: `github-image-push` (ID fills in), description "GitHub Actions: push HSM images"
- **Create and continue**; skip "Grant this service account access to project" (no project roles) → **Done**

Give it write access to the `sdm` repository only: Artifact Registry → Repositories → tick `sdm` →
**Permissions** (info panel on the right; "Show info panel" if hidden) → **Add principal**:
- New principals: `github-image-push@hip-computer-400213.iam.gserviceaccount.com`
- Role: **Artifact Registry Writer** → **Save**

## 4. Create the identity pool and GitHub provider

IAM & Admin → Workload Identity Federation → **Get started** / **+ Create pool**:
- Name: `github`, Pool ID: `github` → **Continue**
- Provider: **OpenID Connect (OIDC)**
  - Provider name: `github-actions`, Provider ID: `github-actions`
  - Issuer (URL): `https://token.actions.githubusercontent.com`
  - Audiences: Default audience → **Continue**
- Attribute mapping (add the second and third rows with **Add mapping**):
  - `google.subject` = `assertion.sub`
  - `attribute.repository` = `assertion.repository`
  - `attribute.ref` = `assertion.ref`
- Attribute conditions → **Add condition**:
  `assertion.repository == "NCC-CNC/HSM_NCC" && assertion.ref == "refs/heads/batch-automation"`
- **Save**

(When the project later moves to `main`, change the condition to also allow `refs/heads/main`.)

## 5. Let the provider act as the service account

On the `github` pool page → **Grant access** → **Grant access using service account impersonation**:
- Service account: `github-image-push`
- Select principals: attribute name `repository`, attribute value `NCC-CNC/HSM_NCC` → **Save**
- If a dialog asks to configure your application, **Dismiss**.

## 6. Tell GitHub where to sign in

Find the provider's full name: on the pool page click the `github-actions` provider; copy the
**resource name**, which looks like
`projects/123456789012/locations/global/workloadIdentityPools/github/providers/github-actions`
(the number is the project number, not `hip-computer-400213`).

GitHub → NCC-CNC/HSM_NCC → Settings → Secrets and variables → Actions → **Variables** tab →
**New repository variable** (variables, not secrets: nothing here is sensitive):
- `GCP_WIF_PROVIDER` = the resource name above
- `GCP_PUSH_SA` = `github-image-push@hip-computer-400213.iam.gserviceaccount.com`

## 7. Optional: clean up old images

Artifact Registry → `sdm` → **Edit repository** → Cleanup policies → **Add a cleanup policy**:
"Keep most recent versions", keep count 10. Leave **Dry run** on first to see what it would delete.

## Check

Push `batch-automation` (or GitHub → Actions → image → **Run workflow** on `batch-automation`). When the
run finishes, Artifact Registry → `sdm` → `sdm` should list an image tagged with the commit SHA.
