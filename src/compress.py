"""Shared classical compressor (Stage 1/2): z-scored descriptors -> PCA(8, not whitened) -> angles.

angle = pi/2 + arctan(z / s), s = one global scale (RMS of all training PCA scores).
Fitted once on change-free training windows and frozen.
PCA is implemented with NumPy SVD (scikit-learn's compiled modules are blocked by Windows Application Control).
"""
import numpy as np


class DescriptorPCACompressor:
    def __init__(self, d=8):
        self.d = d

    def fit(self, desc):  # desc (N, F) change-free training descriptors
        self.mu = desc.mean(0)
        self.sd = desc.std(0) + 1e-12
        X = (desc - self.mu) / self.sd
        self.pmean = X.mean(0)
        U, S, Vt = np.linalg.svd(X - self.pmean, full_matrices=False)
        self.components = Vt[: self.d]
        # deterministic sign convention (largest-magnitude loading positive)
        sgn = np.sign(self.components[np.arange(self.d), np.abs(self.components).argmax(1)])
        self.components *= sgn[:, None]
        var = S ** 2 / (len(X) - 1)
        self.explained_variance_ratio = var[: self.d] / var.sum()
        z = self.features(desc)
        self.s = float(np.sqrt((z ** 2).mean()))
        return self

    def features(self, desc):
        return ((desc - self.mu) / self.sd - self.pmean) @ self.components.T

    def angles(self, desc):
        return np.pi / 2 + np.arctan(self.features(desc) / self.s)
