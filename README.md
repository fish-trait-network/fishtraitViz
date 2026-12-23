# fishtraitViz

Shiny app to explore imputed life-history traits, with their uncertainty, for
about 35,000 fish taxa. The estimates come from the
[fish-trait-network](https://github.com/fish-trait-network).

**Open the app:** https://tokami-fishtraitviz.share.connect.posit.cloud/

## Features

- Compare estimates and standard deviations for up to 8 taxa
- Plot trait distributions and pairwise covariances
- Download all results as a zip file (csv and pdf)
- Switch between database versions archived on Zenodo

Many traits are on a transformed scale, e.g. `log(natural_mortality)`. See the
app's *Metadata* tab for units and descriptions.

## Run locally

```sh
git clone https://github.com/fish-trait-network/fishtraitViz.git
cd fishtraitViz
```

Then start R in that folder:

```r
renv::restore()  # install the package versions in renv.lock
shiny::runApp()
```

The first launch downloads the trait database from Zenodo, so it needs an
internet connection and may take a minute.

## Use the data in R

To work with the estimates directly, use
[fishtraitR](https://github.com/fish-trait-network/fishtraitR).

## Citation

Thorson et al. (in prep). The blind man and the elephantfish: A collaborative
framework estimates bioenergetics and consumption rates for all fishes.

Please also cite the database version you used; its DOI is shown in the app's
*Information* tab.

To cite the app itself, use "Cite this repository" on GitHub.

## Issues and license

Report problems or suggest features via
[GitHub issues](https://github.com/fish-trait-network/fishtraitViz/issues).
Licensed under GPL-3. The plotting code is adapted from
[phylosem](https://github.com/James-Thorson-NOAA/phylosem).
