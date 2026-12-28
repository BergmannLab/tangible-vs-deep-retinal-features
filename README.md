<div align="center">

# Comparing tangible retinal image characteristics with deep learning features reveals their complementarity for gene association and disease prediction

Code by **Michael Beyeler** [@mjbeyeler](https://github.com/mjbeyeler) and
**David Presby** [@presbyd](https://github.com/presbyd)

This work is embedded in the [**VascX Consortium**](#more-work-from-the-vascx-consortium), which studies the vasculature across scales, from capillaries to conduit arteries.

[![Article](https://img.shields.io/badge/Nature%20Genetics-Article-BD2736?style=flat-square)](https://doi.org/10.1038/s41588-026-02837-y)
[![Data](https://img.shields.io/badge/Zenodo-Figure%20source%20data-1682D4?style=flat-square)](https://doi.org/10.5281/zenodo.22688789)
[![Summary statistics](https://img.shields.io/badge/Summary%20statistics-1%E2%80%AF109%20studies-0A6EAA?style=flat-square)](https://drive.google.com/drive/folders/1JxgQlr_tAQkBa50OanwA7Ke6XWXLg3o8)
[![License](https://img.shields.io/badge/Code-GPL--3.0-6E7781?style=flat-square)](LICENSE)
[![Powered by Pixi](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://pixi.sh)

<a href="assets/figures/fig1.png"><img src="assets/figures/fig1.png" alt="Figure 1" height="85"></a>
<a href="assets/figures/fig2_lv.png"><img src="assets/figures/fig2_lv.png" alt="Figure 2" height="85"></a>
<a href="assets/figures/fig3.png"><img src="assets/figures/fig3.png" alt="Figure 3" height="85"></a>
<a href="assets/figures/fig4_per_tif.png"><img src="assets/figures/fig4_per_tif.png" alt="Figure 4" height="85"></a>
<a href="assets/figures/fig5_disease.png"><img src="assets/figures/fig5_disease.png" alt="Figure 5" height="85"></a>
<a href="assets/figures/fig6_feature_combinations.png"><img src="assets/figures/fig6_feature_combinations.png" alt="Figure 6" height="85"></a>

[**Rebuild the figures**](#rebuild-the-figures) · [**Data and models**](#data-and-models) · [**Citation**](#citation) · [**Software**](#the-software-behind-the-results)

</div>

This repository contains the code for our paper in *Nature Genetics*.

- One command rebuilds all six main figures from public data.
- The GWAS results, the fine-tuned models and the software behind them are linked below.

## Rebuild the figures

- Runs on Linux, Windows and macOS (Apple silicon, 14.5 or newer).
- Requires about 7 GB of disk space and an internet connection.
- No programming experience or data access request is needed.

### Step 1. Install pixi

<a href="https://pixi.sh/latest/installation/"><img src="assets/pixi-logo.svg" alt="Install pixi" height="30" align="right"></a>

[Pixi](https://pixi.sh) is a free package manager. It installs Python, R and everything else the
figures need, in fixed versions.

The logo on the right links to its documentation. If you prefer conda, see
[Without pixi](#without-pixi).

**macOS and Linux:** run this in a terminal.

```bash
curl -fsSL https://pixi.sh/install.sh | sh
```

**Windows:** run this in PowerShell.

```powershell
powershell -ExecutionPolicy Bypass -c "irm -useb https://pixi.sh/install.ps1 | iex"
```

Then open a new terminal window. Steps 2 and 3 are the same on all systems.

### Step 2. Download the code

```bash
git clone https://github.com/BergmannLab/tangible-vs-deep-retinal-features
cd tangible-vs-deep-retinal-features
```

### Step 3. Build the figures

```bash
pixi run figures
```

The figures are saved in `results/main_figures`.

> [!NOTE]
> - The first run downloads the software and the data and takes 10 to 20 minutes, depending on
>   your connection.
> - The yellow warnings at the start are expected.
> - Each run replaces the figures from the previous one.

<a name="without-pixi"></a>
<details>
<summary>Without pixi</summary>

<br>

All six figures can also be built with conda or mamba.

### Step 1. Install conda

Skip this step if conda or mamba is already installed.

**Windows:** download and run the
[Miniforge installer](https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Windows-x86_64.exe).
Then open **Miniforge Prompt** from the Start menu and use it for steps 2 and 3.

**macOS and Linux:** run this in a terminal.

```bash
curl -fsSL -o miniforge.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash miniforge.sh -b
~/miniforge3/bin/conda init --all
```

Then open a new terminal window.

### Step 2. Download the code

With git, use the same two lines as [above](#step-2-download-the-code). Without git, click
**Code** and then **Download ZIP** at the top of this page and unpack the file. Then type `cd`,
a space and the path of the unpacked folder to go there.

### Step 3. Build the figures

Run these lines one at a time. The first run takes 10 to 20 minutes, depending on your
connection.

```bash
conda env create -f environment.yml
conda activate tif-figures
python 05_figures/main/build_all.py
```

The figures are saved in `results/main_figures`. Later runs only need the last two lines. To
build selected figures, add their numbers: `python 05_figures/main/build_all.py 3 5`.

</details>

## What you get

Each figure is saved as a PDF and a PNG.

| Figure | What it shows | File name |
|:--|:--|:--|
| 1 | Overview of the study | `fig1` |
| 2 | Measured traits compared with the latent variables of RETFound | `fig2_lv` |
| 3 | Associated variants, genes and pathways | `fig3` |
| 4 | Heritability and associated genes for each trait | `fig4_per_tif` |
| 5 | Associations with diseases and risk factors | `fig5_disease` |
| 6 | Prediction of diseases and risk factors | `fig6_feature_combinations` |

## Troubleshooting

| Message | Solution |
|:--|:--|
| `pixi: command not found` | Open a new terminal window and run `cd tangible-vs-deep-retinal-features`. |
| `curl: command not found` | In step 1, run `wget -qO- https://pixi.sh/install.sh \| sh` instead. |
| `git` is not found or not recognized | Click **Code** and then **Download ZIP** at the top of this page. Unpack the file, open a terminal (PowerShell on Windows) in that folder and continue with step 3. |
| Yellow warnings | These are expected and do not affect the figures. |
| `STOPPED` or `FAILED` | Run `pixi run figures` again. If the error persists, please [open an issue](https://github.com/BergmannLab/tangible-vs-deep-retinal-features/issues) and include the full message. |

## Data and models

| | What | Where |
|:--|:--|:--|
| 📊 | **The numbers behind every figure, and far more.** Scores for **25 819 genes across 1 058 traits**, and **31 120 scored pathways**. Look up your gene, test your pathway, mine it for targets. No GWAS of your own required. | [📦 Zenodo](https://doi.org/10.5281/zenodo.22688789) |
| 🧬 | **1 109 genome-wide studies, in full.** 17 measured traits, 17 deep traits and 1 024 latent dimensions. Run genetic correlation, Mendelian randomisation or colocalisation against any of them. GRCh37, *n* = 41 526. | [📂 Google Drive](https://drive.google.com/drive/folders/1JxgQlr_tAQkBa50OanwA7Ke6XWXLg3o8)<br>GWAS Catalog to follow |
| ✨ | **Our fine-tuned RETFound models.** Turn a colour fundus photograph into 17 interpretable vascular traits, and use them as a starting point for questions we never asked. | [🤗 Hugging Face](https://huggingface.co/PresbyD/RETFOUND_TIFs) |

**Which model to use:** to replicate the results in your own cohort, use the matching model for
each.

- The 17 deep traits come from our fine-tuned models.
- The 1 024 latent dimensions come from the original pre-trained RETFound.

**Sample overlap:** all GWAS were run in the same UK Biobank participants.

- Genetic correlations between them are within-sample.
- Mendelian randomisation between them is not two-sample.
- They also overlap with other UK Biobank studies.

**Individual-level data**, such as images, are available on application to UK Biobank, the
Rotterdam Study and CoLaus.

## Citation

If you use this work, please cite the paper: <https://doi.org/10.1038/s41588-026-02837-y>.
**Cite this repository**, at the top right of the GitHub page, provides a formatted reference.

## License

The code is released under **GPL-3.0** ([`LICENSE`](LICENSE)).
Copyright © 2026 Michael Beyeler, David Presby and Sven Bergmann.

The fine-tuned models inherit the **CC BY-NC 4.0** license of *RETFound*: non-commercial use
only, with attribution.

## Authors of the paper

Michael Beyeler ([@mjbeyeler](https://github.com/mjbeyeler)), Olga Trofimova ([@ot710](https://github.com/ot710)), Dennis Bontempi ([@denbonte](https://github.com/denbonte)), José Vargas Quiros ([@josedvq](https://github.com/josedvq)), Ilenia Meloni, Bart Liefers, Adham Elwakil, Sacha Bors ([@SachaBors](https://github.com/SachaBors)), Ian Quintas ([@laquinte1906](https://github.com/laquinte1906)), Leah Böttger ([@LeahBoettger](https://github.com/LeahBoettger)), Ilaria Iuliani ([@ilaria-iuliani](https://github.com/ilaria-iuliani)), Sofía Ortín Vela ([@OVSofia](https://github.com/OVSofia)), Federica Conedera, Mattia Tomasoni ([@mattiat](https://github.com/mattiat)), Ciara Bergin, Reinier Schlingemann, Caroline Klaver, [VascX Consortium](#more-work-from-the-vascx-consortium), David Presby ([@presbyd](https://github.com/presbyd)), Sven Bergmann ([@ftsven](https://github.com/ftsven)).

## More work from the VascX Consortium

Related studies from the same collaboration:

| | | |
|:--|:--|:--|
| 🕸️ | **VascX vessel models.** Improved pixel-wise segmentation of arteries, veins, optic disc and fovea, and the vascular feature extraction built on it. *Vargas Quiros et al.*, TVST 2025 | [**Paper**](https://doi.org/10.1167/tvst.14.7.19) · [**Models**](https://github.com/Eyened/rtnls_vascx_models) |
| ⏳ | **Retinal biological age, and the sex-specific age gap.** The residual of predicted against chronological age as an ageing marker, with its clinical and genetic signatures resolved separately in women and men. *Trofimova et al.*, Nat Commun 2026 | [**Paper**](https://doi.org/10.1038/s41467-026-77102-1) · [**Code**](https://github.com/ot710/retinal-age) |
| ♀️♂️ | **Sex-specific disease association and genetic architecture.** Retinal vascular traits analysed per sex rather than pooled, where averaging the sexes conceals the effect. *Böttger et al.* 2025 | [**Preprint**](https://doi.org/10.1101/2025.07.16.665150) · [**Code**](https://github.com/BergmannLab/SexStrat) |
| 🔬 | **Capillary-level phenotyping by OCT-A.** Optical coherence tomography angiography resolves capillary networks that fundus photography cannot, and this establishes how reproducibly AI-derived measurements of them transfer between devices and centres. *De Clerck et al.* 2026, Jules-Gonin | [**Preprint**](https://doi.org/10.21203/rs.3.rs-9106265/v1) |
| 📡 | **From microvasculature to a conduit artery.** Carotid lumen diameter segmented from B-mode ultrasound, then its genetic architecture and cardiovascular associations, at a vessel scale the retina cannot reach. *Ortín Vela et al.* 2025 | [**Preprint**](https://doi.org/10.1101/2025.01.07.25320106) |

---

## Make it your own

**Build selected figures**, for example 3 and 5:

```bash
pixi run figures 3 5
```

**Change a figure:** each figure has its own script in `05_figures/main/`. Edit the script and run it:

```bash
pixi run python 05_figures/main/fig2_lv.py          # Python
pixi run -e r Rscript 05_figures/main/fig3_snp.R    # R, for the panels of Figure 3
```

<details>
<summary>What is in which folder</summary>

<br>

```
05_figures/
├── main/            one script per main figure (Python and R)
└── lib/             shared helpers the figure scripts call
tools/pascalx/       gene and pathway scoring: our PascalX wrappers, the installer that
                     builds it from the pinned commit, and params.yaml, which carries every
                     parameter the published scoring ran with
results/
└── main_figures/    vectorized publication figures
src/                 plot style, label placement, data fetching, configuration
config.yaml          palettes, page geometry, type sizes, data locations
pixi.toml pixi.lock  the environment, pinned to the published versions
environment.yml      the same for conda, with the Python versions in requirements.txt
```

</details>

## The software behind the results

All analyses used published software, listed here with the versions we ran.

<details>
<summary>Show the software and versions</summary>

<br>

#### Retinal feature extraction

| Software | Role | Pinned at |
|:--|:--|:--|
| [**Retina-phenotypes**](https://doi.org/10.1038/s41467-024-52334-1) | segmentation and morphometry → mTIFs — described in Ortín Vela, Beyeler *et al.*, *Nat Commun* **15** | 2024 |
| [**lwnet**](https://github.com/mjbeyeler/lwnet) — our fork of [agaldran/lwnet](https://github.com/agaldran/lwnet) | artery/vein masks | `d1beff2` |
| [**optic-nerve-cnn**](https://github.com/mjbeyeler/optic-nerve-cnn) — our fork of [seva100/optic-nerve-cnn](https://github.com/seva100/optic-nerve-cnn) | optic-disc centre and size | `403aefa` |
| [**ARIA**](https://doi.org/10.1371/journal.pone.0032435) | centrelines, diameters, tortuosity — vendored in the pipeline, needs MATLAB | `328853d` |

<table><tr><td>

ℹ️ **Note**<br>
The two forks above are ours only in the packaging. Please cite the upstream work, not the forks.

</td></tr></table>

#### Genomics

| Software | Role | Pinned at |
|:--|:--|:--|
| [**BGENIE**](https://jmarchini.org/software/) | the GWAS | `v1.3` |
| [**LDSC**](https://github.com/bulik/ldsc) | heritability, genetic correlation | `v1.0.1` · `aa33296` |
| [**PascalX**](https://github.com/BergmannLab/PascalX) | gene and pathway scoring | `0.0.5` · `79ecec69` |
| [**logarithmic-thinning**](https://github.com/BergmannLab/logarithmic-thinning) | Manhattan and QQ point reduction | `v1.0.0` |
| [**MSigDB**](https://www.gsea-msigdb.org/) · **UK10K** | gene sets · LD reference panel | `v7.2` · GRCh37 |

Model and analysis parameters are in the paper's Methods; machine-specific locations are in
`config.yaml`.

</details>
