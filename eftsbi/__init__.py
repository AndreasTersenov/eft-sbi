"""Stage-0 exact linear-Gaussian analysis for EFT-structured misspecification-robust SBI."""
from .geometry import canonical_correlations, orthogonalize_templates, orthonormal_basis
from .model import (BandScheme, LadderScheme, Model, band_scales,
                    bump_contamination, noise_sigma, normalize_contamination,
                    signal_matrix, suppression_contamination)
from .posterior import Posterior, no_ct_posterior, projection_posterior
