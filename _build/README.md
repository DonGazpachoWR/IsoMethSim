# IsoMethSim website (gh-pages branch)

This branch holds the website served at
<https://dongazpachowr.github.io/IsoMethSim/>.

- `index.html`, `assets/`: hand-written landing page (no build step).
  `assets/js/playground.js` ports the two-group, independent-CpG case of
  `sim_methyl_counts()` to the browser.
- `manual/`: pkgdown reference, tutorial and news, generated.
- `assets/data/site-data.js`: version, release notes and validation tables,
  generated from `DESCRIPTION`, `NEWS.md` and `dev/results/`.

To refresh the generated parts after a new commit on `main`:

```bash
# From the package clone (IsoMethSim/):
git worktree add ../IsoMethSim-site gh-pages   # once
../IsoMethSim-site/_build/build.sh             # documents HEAD of ../IsoMethSim
cd ../IsoMethSim-site && git add -A && git commit -m "Rebuild site" && git push
```

`build.sh [package_repo] [commit]` documents one commit (default `HEAD` of
`../IsoMethSim`) and never uses uncommitted changes, so the site matches
GitHub. It needs R with pkgdown and the package dependencies, and Python 3.
