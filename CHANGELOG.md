# Changelog

Versions follow semantic versioning, at 0.x for now: a breaking change bumps the minor version, anything else the
patch.

## 0.1.1 (unreleased)

The first release as a package of its own: biVI's `BIVI/` folder from pachterlab/CGCCP_2023 at commit 8e4b6c9 (its
`setup.py` said 0.1.0), with its model code unchanged.

- Packaged with uv (`pyproject.toml`, `uv.lock`) instead of `setup.py`; the distribution is `bivi`, the import name
  stays `BIVI`.
- Dependencies are those the code imports: scvi-tools (1.2.2 to the 1.5 series, where `setup.py` pinned 1.2.2),
  PyTorch, anndata, NumPy, SciPy, pandas and `importlib_resources`; scanpy and loompy are no longer required.
- The nnNB weights ship in the wheel; the committed `__pycache__` files are gone.
- Tests: the Bursty, NBcorr and Poisson modes train on synthetic counts, save and reload.
