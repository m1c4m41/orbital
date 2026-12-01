# Orbital — 3D organic chemistry lab

A static website (no build step, no backend, nothing external — three.js is bundled in `lib/`).

| Tab | What it does |
|---|---|
| ① Build | Draw in 2D, see it in 3D. Wedge/dash stereo with R/S labels, automatic charges, atomic & hybrid orbital explorer. |
| ② Chair flips & isomers | Cyclohexane studio: flip the chair, axial/equatorial, 1,3-diaxial strain, cis/trans, E2 anti-periplanar check. |
| ③ SN1 · SN2 · E1 · E2 | Pick substrate, nucleophile, solvent, temperature → major/minor products (incl. R/S and E/Z) → step-by-step 3D animation. |

Your drawing and settings are saved in your own browser (`localStorage`); new visitors start with an empty canvas.

## Run locally
```bash
python3 serve.py        # http://localhost:8791 — no caching, auto-reloads when you save a file
```
(Opening `index.html` directly also works.)

## Publish on GitHub Pages
1. Create an empty repo on GitHub (e.g. `orbital`) and push this folder to its `main` branch:
   ```bash
   git remote add origin https://github.com/<you>/orbital.git
   git push -u origin main
   ```
2. In the repo: **Settings → Pages → Build and deployment → Source: GitHub Actions**.
3. The *Deploy to GitHub Pages* workflow runs on every push to `main`. Your site appears at `https://<you>.github.io/orbital/`.

All paths are relative, so it works under a `/<repo>/` sub-path or on a custom domain.
