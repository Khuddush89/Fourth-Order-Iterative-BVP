# Upload to GitHub

1. Extract the ZIP. Open `Fourth-Order-Iterative-BVP/`; this folder contains `README.md` and the hidden `.github/` directory.
2. Create an empty GitHub repository, for example `Fourth-Order-Iterative-BVP`. Do not initialize a second README or license.
3. Upload the **contents** of this folder at the repository root. GitHub Desktop or Git preserves `.github/` and is convenient for the image assets. Do not upload the ZIP itself as the only repository file.
4. Replace `YOUR_USERNAME` in the README clone example. Add the real `repository-code` URL in `CITATION.cff`. Leave unknown paper metadata and DOI fields unset until confirmed.
5. The included MIT license covers the computational companion. The main paper remains separately maintained.
6. Enable Actions if your account requires it. The CI runs on push and pull requests; the full reproduction can be started manually in Actions.
7. Optional: set the social preview to `assets/banners/header.png`, and use topics such as `boundary-value-problems`, `greens-function`, `nystrom-method`, `fixed-point`, `scientific-computing` and `reproducible-research`.
8. When ready, create a software release and assign a real DOI through your chosen archive. Update citation metadata only after assignment.

## Git command alternative

Run inside the extracted root, replacing `YOUR_USERNAME` with your real GitHub username:

```bash
git init
git add .
git commit -m "Add computational companion and reproducible results"
git branch -M main
git remote add origin https://github.com/YOUR_USERNAME/Fourth-Order-Iterative-BVP.git
git push -u origin main
```

This package has not been pushed to GitHub. Live GitHub rendering and hosted Actions will occur after upload; all local links and media formats are checked before packaging. Badges describe static metadata, not a fabricated CI status. Add a real CI badge after the first hosted run if desired.

[README](../README.md)
