# How to publish this repository on GitHub

This guide assumes you have a GitHub account and `git` installed locally.

## Option A — using the GitHub website (easiest)

1. **Create a new empty repository on GitHub**

   Go to https://github.com/new and:
   - Repository name: `prelude-pd-power`
   - Description: `Reproducible power calculations for the PRELUDE-PD MJFF grant proposal`
   - Visibility: **Public** (so reviewers can see it)
   - **Do NOT initialise with README, .gitignore, or licence** (we already have all three)
   - Click "Create repository"

2. **Push the code from your local machine**

   On your computer, in a terminal, navigate to wherever you've saved this folder, then:

   ```bash
   cd prelude-pd-power
   git init
   git add .
   git commit -m "Initial commit: PRELUDE-PD power calculations"
   git branch -M main
   git remote add origin https://github.com/YOUR-USERNAME/prelude-pd-power.git
   git push -u origin main
   ```

   Replace `YOUR-USERNAME` with your actual GitHub username.

3. **Update the README links**

   In the file `README.md`, search for `<your-username>` and replace with your real GitHub username (3 occurrences). Also do the same in `CITATION.cff`. Then commit and push:

   ```bash
   git add README.md CITATION.cff
   git commit -m "Update repository URL"
   git push
   ```

## Option B — using GitHub CLI (`gh`)

If you have [GitHub CLI](https://cli.github.com/) installed:

```bash
cd prelude-pd-power
git init
git add .
git commit -m "Initial commit: PRELUDE-PD power calculations"
gh repo create prelude-pd-power --public --source=. --remote=origin --push
```

This creates the repo and pushes in one step.

## After pushing

1. **Verify the GitHub Actions workflow runs**

   Go to the "Actions" tab on your repository page. Within a minute or two, you should see a green checkmark indicating that the test suite passed across Python 3.9 through 3.12.

2. **Add a Zenodo DOI (recommended)**

   For a proper citable artefact, link your repo to [Zenodo](https://zenodo.org/account/settings/github/):
   - Sign in with GitHub
   - Toggle the switch on `prelude-pd-power` to ON
   - Create a release on GitHub (Releases → "Draft a new release" → tag v1.0.0)
   - Zenodo will mint a DOI for the release. You can then cite this DOI in the grant proposal.

3. **Add the GitHub URL to the proposal**

   In the proposal's "Sample Size, Power, and Statistical Methods" section, you can add a line like:

   > Code reproducing all power calculations is publicly available at
   > https://github.com/YOUR-USERNAME/prelude-pd-power (DOI: 10.5281/zenodo.XXXXXXX).

## Recommended repository settings on GitHub

- **About panel** (top-right of repo page, click the ⚙ icon):
  - Description: `Reproducible power calculations for the PRELUDE-PD MJFF grant proposal`
  - Topics: `parkinsons-disease`, `power-analysis`, `sample-size`, `reproducibility`, `immune-profiling`
  - Tick "Releases" and "Packages" if relevant

- **Branch protection** (Settings → Branches): not strictly necessary for a small read-only repo, but if you expect collaborators to contribute, enable "Require pull request before merging" on `main`.

## Where this repository lives in the proposal

The Imperial Computational Research Associate (the FTE we are requesting from MJFF for cross-site analytical integration) will maintain this repository through the project lifetime. As Aim 4 single-cell analyses are completed, results-generating notebooks and supplementary code can be added under a `notebooks/` directory and tagged into versioned releases.

## Quick checklist before grant submission

- [ ] Repository is public
- [ ] README has correct GitHub URL (no `<your-username>` placeholders)
- [ ] CITATION.cff has correct repository URL
- [ ] CI tests pass (green checkmark in Actions tab)
- [ ] At least one tagged release (e.g. v1.0.0)
- [ ] Zenodo DOI minted (optional but recommended)
- [ ] GitHub URL cited in the proposal text
