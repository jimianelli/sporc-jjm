# sporc-jjm

Standalone SPoRC-based exploration repository for SPRFMO jack mackerel alternative model runs.

## GitHub Pages

This repository is configured as a simple static site:

- `index.html` redirects to `SPRFMO_jack_mackerel_alternative.html`
- `SPRFMO_jack_mackerel_alternative.html` is the main rendered document

## Why not pkgdown?

`pkgdown` is mainly intended for documenting/installable R packages. This project is currently a report/workflow repository (Quarto + scripts + model outputs), not an R package API site, so direct static publishing of the Quarto HTML is the cleaner fit.

If this later becomes an R package with exported functions and reference docs, adopting `pkgdown` would be appropriate.
