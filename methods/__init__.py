"""Method adapters for the scDRBench dimensionality-reduction workflow."""

from .pca import run_pca
from .tsne import run_tsne
from .phate import run_phate
from .umap import run_umap
from .pacmap import run_pacmap
from .localpacmap import run_localpacmap
from .scvi import run_scvi
from .ldvae import run_ldvae
from .cellvgae import run_cellvgae
from .scgnn import run_scgnn

__all__ = [
    "run_pca",
    "run_tsne",
    "run_phate",
    "run_umap",
    "run_pacmap",
    "run_localpacmap",
    "run_scvi",
    "run_ldvae",
    "run_cellvgae",
    "run_scgnn",
]
