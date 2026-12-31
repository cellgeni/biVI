"""biVI's three modes train for a few epochs on synthetic counts, then save and reload to the same latent space."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scvi
import torch

from BIVI.biVI import biVI

N_CELLS, N_GENES, N_LATENT = 120, 20, 4

# The Bursty likelihood's network (nnNB) is put on the GPU at import whenever PyTorch sees one, so the model trains on
# the same device.
ACCELERATOR = "gpu" if torch.cuda.is_available() else "cpu"


@pytest.fixture(scope="module")
def adata():
    """Unspliced then spliced counts of the same genes, side by side, in two batches."""
    rng = np.random.default_rng(4)
    rate = rng.gamma(2.0, 2.0, size=(1, N_GENES)) * rng.lognormal(0.0, 0.3, size=(N_CELLS, 1))
    unspliced = rng.poisson(0.3 * rate)
    spliced = rng.poisson(rate)
    obs = pd.DataFrame({"batch": pd.Categorical(np.repeat(["a", "b"], N_CELLS // 2))},
                       index=[f"cell{i}" for i in range(N_CELLS)])
    var = pd.DataFrame(index=[f"gene{i}-u" for i in range(N_GENES)] + [f"gene{i}" for i in range(N_GENES)])
    return ad.AnnData(X=np.hstack([unspliced, spliced]).astype(np.float32), obs=obs, var=var)


@pytest.mark.parametrize("mode", ["Bursty", "NBcorr", "Poisson"])
def test_train_save_load(adata, mode, tmp_path):
    scvi.settings.seed = 4
    data = adata.copy()
    biVI.setup_anndata(data, batch_key="batch")
    model = biVI(data, mode=mode, n_latent=N_LATENT, n_hidden=16, n_layers=1)
    model.train(max_epochs=3, batch_size=32, train_size=0.9, accelerator=ACCELERATOR, devices=1,
                plan_kwargs={"n_epochs_kl_warmup": 1})
    assert np.isfinite(model.history["elbo_train"].to_numpy(dtype=float)).all()

    latent = model.get_latent_representation()
    assert latent.shape == (N_CELLS, N_LATENT)
    assert np.isfinite(latent).all()
    params = model.get_likelihood_parameters()
    for key in ("unspliced_means", "spliced_means", "rel_splicing_rate", "rel_degradation_rate"):
        assert params[key].shape == (N_CELLS, N_GENES), key

    model.save(tmp_path / "model", save_anndata=False)
    loaded = biVI.load(tmp_path / "model", adata=data)
    assert loaded.module.mode == mode
    np.testing.assert_allclose(loaded.get_latent_representation(), latent, rtol=1e-5, atol=1e-6)
