# biVI

biVI is by Maria Carilli, Gennady Gorin, Yongin Choi, Tara Chari and Lior Pachter. This package is the `BIVI/` folder
of [pachterlab/CGCCP_2023](https://github.com/pachterlab/CGCCP_2023) at commit
[8e4b6c9](https://github.com/pachterlab/CGCCP_2023/tree/8e4b6c99e3bda5d664bea51b89302357538e5bd5/BIVI), packaged with
the authors' agreement ([pachterlab/CGCCP_2023#5](https://github.com/pachterlab/CGCCP_2023/issues/5)). The model code
is theirs, unchanged. If you use biVI, please cite their paper (see [Citation](#citation)).

biVI combines scVI's variational autoencoder with biophysical models of transcription, splicing and degradation. It
models each gene's unspliced (nascent) and spliced (mature) counts together. Its latent space is an embedding of the
cells, and its decoder gives each cell's and gene's parameters of the chosen model, such as burst size and relative
splicing and degradation rates. It is built on [scvi-tools](https://scvi-tools.org): `biVI` subclasses scVI's model
and trains, saves and loads as scVI does.

The paper's demo, `Example/Demo.ipynb` in the original repository, shows how to get the counts and how to train a
model.

## Installation

```bash
pip install "bivi @ git+https://github.com/cellgeni/biVI@0.1.1"
```

or, in a uv project:

```bash
uv add "bivi @ git+https://github.com/cellgeni/biVI@0.1.1"
```

The distribution is `bivi`; the import name stays `BIVI`, as in the paper.

## Usage

biVI reads one count matrix, `X`: the unspliced counts of every gene, then the spliced counts of the same genes, in
the same order (cells × 2 genes). The counts must be raw, non-negative integers. The authors'
[advice](https://github.com/pachterlab/CGCCP_2023/issues/2) on which counts are which:

- for cells, spliced = mature + ambiguous and unspliced = nascent;
- for nuclei, unspliced = nascent + ambiguous and spliced = mature.

```python
from BIVI.biVI import biVI

biVI.setup_anndata(adata, batch_key="sample")  # batch_key is optional
model = biVI(adata, mode="Bursty", n_latent=10, n_layers=3)
model.train(max_epochs=400, train_size=0.9, plan_kwargs={"n_epochs_kl_warmup": 200})

latent = model.get_latent_representation()   # cells × n_latent
params = model.get_likelihood_parameters()   # unspliced_means, spliced_means, burst_size, ...
model.save("bivi_model", save_anndata=False)
model = biVI.load("bivi_model", adata=adata)
```

`mode` is the model of transcription:

| `mode` | Model | Parameters from `get_likelihood_parameters()` |
|---|---|---|
| `Bursty` (default) | bursty transcription, through a pre-trained network (nnNB) shipped with the package | `burst_size`, `rel_splicing_rate`, `rel_degradation_rate` |
| `NBcorr` | extrinsic noise: two correlated negative binomials | `alpha`, `rel_splicing_rate`, `rel_degradation_rate` |
| `Poisson` | constitutive transcription: two independent Poissons | `rel_splicing_rate`, `rel_degradation_rate` |

Each mode also returns `unspliced_means` and `spliced_means`. The model also has `NB` (two uncorrelated negative
binomials) and `custom` (`custom_dist`, a log-likelihood function).

The class defaults come from scVI: `n_latent` 10, `n_hidden` 128, `n_layers` 1 and `dropout_rate` 0.1. The paper and
its demo used three layers, KL warm-up over half the epochs and `train_size` 0.9. The demo trains for 100 epochs at a
learning rate of 1e-3, the paper for 400 epochs at 1e-5.

## Known issues

- **The Bursty likelihood's gradient overflows in float32** when a gene's unspliced mean falls below about 1e-13.
  The conditional moments divide by `mu1**2`, so their derivative has a 1/mu1³ term. One infinite gradient makes
  every weight NaN at the next step. Skipping the optimiser step whenever a gradient is not finite (for example, a
  Lightning callback passed to `model.train(callbacks=...)`) trains the model to the end. The likelihood is left as
  published until a fix is chosen: [#1](https://github.com/cellgeni/biVI/issues/1).
- **The nnNB network loads onto the GPU at import whenever PyTorch sees one.** To train on the CPU on a machine with
  a GPU, hide it before PyTorch starts (`CUDA_VISIBLE_DEVICES=""`).
  - With several GPUs, the model and the network can end up on different devices
    ([pachterlab/CGCCP_2023#1](https://github.com/pachterlab/CGCCP_2023/issues/1)).
- **The model code prints as it runs:** the package's path at import, and its arguments and mode when a model is
  created. PyTorch warns that `nnNB_module.py` indexes with a list, which is deprecated.

Questions about the model itself are best asked in the
[original repository](https://github.com/pachterlab/CGCCP_2023/issues). Report problems with this package
[here](https://github.com/cellgeni/biVI/issues).

## What this package changes

Only the packaging; `BIVI/` holds the model code exactly as at 8e4b6c9. This repository starts from the history of
that folder, so the authors' commits are kept.

- **`pyproject.toml`** (built with uv) replaces `setup.py`.
- **Dependencies:** it declares the dependencies the code imports (scvi-tools, PyTorch, anndata, NumPy, SciPy,
  pandas, `importlib_resources`). `setup.py`'s scanpy and loompy, which the code does not import, are gone.
  - scvi-tools may be any version from 1.2.2 (the paper's pin) up to the 1.5 series.
- **The nnNB weights** (`BIVI/models/best_model_MODEL.zip`) ship in the wheel.
- **Compiled `__pycache__` files** are no longer in the repository.
- **Tests** (`tests/`): the Bursty, NBcorr and Poisson modes train on synthetic counts, save and reload.

## Development

```bash
uv sync
uv run pytest
```

## Citation

If you use biVI, please cite:

> Maria Carilli, Gennady Gorin, Yongin Choi, Tara Chari and Lior Pachter. Biophysical modeling with variational
> autoencoders for bimodal, single-cell RNA sequencing data. *Nature Methods* 21, 1466–1469 (2024).
> [doi:10.1038/s41592-024-02365-9](https://doi.org/10.1038/s41592-024-02365-9)

```bibtex
@article{carilli2024biophysical,
  title   = {Biophysical modeling with variational autoencoders for bimodal, single-cell {RNA} sequencing data},
  author  = {Carilli, Maria and Gorin, Gennady and Choi, Yongin and Chari, Tara and Pachter, Lior},
  journal = {Nature Methods},
  volume  = {21},
  number  = {8},
  pages   = {1466--1469},
  year    = {2024},
  doi     = {10.1038/s41592-024-02365-9}
}
```

biVI builds on scVI:

> Romain Lopez, Jeffrey Regier, Michael B. Cole, Michael I. Jordan and Nir Yosef. Deep generative modeling for
> single-cell transcriptomics. *Nature Methods* 15, 1053–1058 (2018).
> [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)

GitHub's "Cite this repository" (from `CITATION.cff`) gives the biVI paper.

## Licence

BSD-2-Clause, as the original repository: Copyright (c) 2023, Pachter Lab (see [LICENSE](LICENSE)). The packaging
is under the same licence.
