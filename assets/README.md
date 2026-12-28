# Images carried with the README

## `pixi-logo.svg`

The pixi logo, vendored rather than hot-linked. The README uses it as the link to pixi's
installation instructions, and a logo that lives at someone else's URL is a broken image the
day that URL moves — on the one page a reader who has never used pixi will be looking at.

It is a self-contained SVG: no raster data, no external references, so it renders from a
clone with no network.

| | |
|:--|:--|
| Upstream | [prefix-dev/pixi](https://github.com/prefix-dev/pixi) — `docs/assets/pixi-logo.svg` |
| Retrieved | 14 September 2026 |
| Licence | BSD-3-Clause, © 2023 prefix.dev GmbH — see `LICENSE-pixi.txt` |

BSD-3-Clause asks that the copyright notice and licence text travel with a redistribution,
which is what `LICENSE-pixi.txt` is for. prefix.dev publishes no separate trademark or brand
policy; the logo is used here for what it is — a link to the pixi project's own site.

## `figures/`

Reduced copies of the six main figures, made from the files that
`pixi run figures` writes to `results/main_figures/`.
