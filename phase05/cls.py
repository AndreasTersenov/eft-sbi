"""Tomographic C_ell engine: CAMB P(k,z) + own Limber integrator.

Own Limber (rather than CAMB source windows) because the baryon suppression must
multiply P(k,z) INSIDE the integrand; validated against CAMB's lensing source
windows in tests/test_phase05_cls.py. All Limber internals in h-units (Mpc/h),
so CAMELS ratios R(k[h/Mpc], z) apply directly.

Flattening convention everywhere: BAND-MAJOR, flat[band * npairs + pair].
"""
import hashlib
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .survey import bin_nz, ell_bands, pair_indices

C_KMS = 299792.458
H_FIX = 0.6711
OB_FIX = 0.049
FIDUCIAL = {"Om": 0.30, "s8": 0.80, "ns": 0.9624}   # CAMELS fiducial cosmology


def flatten_band_major(arr_pairs_bands):
    """(npairs, nbands) -> (n_d,) with flat[b * npairs + p]."""
    return np.ascontiguousarray(arr_pairs_bands.T).ravel()


class ClEngine:
    def __init__(self, survey, zmax=4.0, nz_int=600, nz_pk=40, nk=400,
                 kmax_hmpc=30.0, n_ell=240, cache_dir="data/cls_cache"):
        self.survey = survey
        self.zmax, self.nz_pk, self.nk = zmax, nz_pk, nk
        self.kmax_hmpc = kmax_hmpc
        self.z = np.linspace(0.01, zmax, nz_int)
        self.nz_bins = bin_nz(survey, self.z)
        self.pairs = pair_indices(survey.nbins)
        self.ells = np.geomspace(0.8 * survey.lmin, 1.2 * survey.lmax, n_ell)
        self.zpk = np.linspace(0.0, zmax, nz_pk)
        self.kh = np.geomspace(1e-4, kmax_hmpc, nk)
        self.cache_dir = Path(cache_dir) if cache_dir else None
        self._mem = {}

    # ------------------------------------------------------------- background
    def _efunc(self, Om, z):
        return np.sqrt(Om * (1 + z) ** 3 + (1 - Om))

    def _chi_h(self, Om, z):
        """Comoving distance in Mpc/h (flat LCDM, matter+Lambda)."""
        zg = np.linspace(0.0, z.max(), 2048)
        integ = C_KMS / 100.0 / self._efunc(Om, zg)
        chi = np.concatenate([[0.0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(zg))])
        return np.interp(z, zg, chi)

    # ------------------------------------------------------------- CAMB P(k,z)
    def _key(self, p):
        s = (f"Om{p['Om']:.6f}_s8{p['s8']:.6f}_ns{p['ns']:.6f}_k{self.kmax_hmpc}"
             f"_nk{self.nk}_z{self.zmax}_{self.nz_pk}")
        return hashlib.md5(s.encode()).hexdigest()[:16]

    def pk_grid(self, params):
        """log P(k,z) on (zpk, kh), P in (Mpc/h)^3; CAMB nonlinear (takahashi)."""
        key = self._key(params)
        if key in self._mem:
            return self._mem[key]
        if self.cache_dir and (self.cache_dir / f"{key}.npz").exists():
            logP = np.load(self.cache_dir / f"{key}.npz")["logP"]
            self._mem[key] = logP
            return logP

        import camb

        Om, s8, ns = params["Om"], params["s8"], params["ns"]
        h = H_FIX
        common = dict(H0=100 * h, ombh2=OB_FIX * h**2, omch2=(Om - OB_FIX) * h**2,
                      ns=ns, mnu=0.0, halofit_version="takahashi")
        # exact linear rescaling: sigma8^2 proportional to As
        pars = camb.set_params(As=2e-9, WantTransfer=True, **common)
        pars.set_matter_power(redshifts=[0.0], kmax=3.0)
        s8_0 = camb.get_results(pars).get_sigma8_0()
        As = 2e-9 * (s8 / s8_0) ** 2

        pars = camb.set_params(As=As, WantTransfer=True, NonLinear=camb.model.NonLinear_both,
                               **common)
        PK = camb.get_matter_power_interpolator(
            pars, nonlinear=True, hubble_units=True, k_hunit=True,
            kmax=self.kmax_hmpc * h, zmax=self.zmax, var1="delta_tot", var2="delta_tot")
        logP = np.log(np.maximum(PK.P(self.zpk, self.kh), 1e-300))
        self._mem[key] = logP
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            np.savez(self.cache_dir / f"{key}.npz", logP=logP)
        return logP

    # ------------------------------------------------------------- Limber
    def cl_pairs_fine(self, params, ratio_fn=None):
        """(ells, cls (npairs, n_ell)): C_ell^{ij} with optional P -> P * R(k_h, z)."""
        Om = params["Om"]
        z = self.z
        chi = self._chi_h(Om, z)
        E = self._efunc(Om, z)
        logP_itp = RegularGridInterpolator(
            (self.zpk, np.log(self.kh)), self.pk_grid(params),
            bounds_error=False, fill_value=-690.0)

        # lensing efficiency g_i(z) = int_z dz' n_i(z') (1 - chi/chi')
        A = np.array([_revcum(self.nz_bins[i], z) for i in range(self.survey.nbins)])
        B = np.array([_revcum(self.nz_bins[i] / chi, z) for i in range(self.survey.nbins)])
        g = A - chi[None, :] * B
        pref = 1.5 * Om * (100.0 / C_KMS) ** 2
        q = pref * (1 + z)[None, :] * chi[None, :] * g          # (nbins, nz)

        kh = (self.ells[:, None] + 0.5) / chi[None, :]          # (n_ell, nz)
        pts = np.stack([np.broadcast_to(z, kh.shape).ravel(), np.log(kh).ravel()], axis=1)
        P = np.exp(logP_itp(pts)).reshape(kh.shape)
        if ratio_fn is not None:
            P = P * ratio_fn(kh, np.broadcast_to(z, kh.shape))
        dchi_dz = C_KMS / 100.0 / E

        cls = np.empty((len(self.pairs), self.ells.size))
        for p, (i, j) in enumerate(self.pairs):
            w = q[i] * q[j] / chi**2 * dchi_dz                  # (nz,)
            cls[p] = np.trapezoid(P * w[None, :], z, axis=1)
        return self.ells, cls

    def cl_bands(self, params, ratio_fn=None):
        """Band powers (npairs, nbands): (2l+1)-weighted average over integer ells."""
        ells, cls = self.cl_pairs_fine(params, ratio_fn)
        edges, _, _ = ell_bands(self.survey)
        out = np.empty((len(self.pairs), self.survey.nbands))
        for b in range(self.survey.nbands):
            li = np.arange(int(np.floor(edges[b])), int(np.floor(edges[b + 1])))
            w = 2.0 * li + 1.0
            for p in range(len(self.pairs)):
                cl_i = np.exp(np.interp(np.log(li), np.log(ells), np.log(cls[p])))
                out[p, b] = np.sum(w * cl_i) / np.sum(w)
        return out

    # ------------------------------------------------------------- derived inputs
    def signal_matrix(self, params, rel_step=0.04):
        """d C_band / d theta for theta = (Om, s8, ns), central differences.
        Returns (n_d, 3), band-major."""
        cols = []
        for name in ("Om", "s8", "ns"):
            step = rel_step * params[name]
            hi = dict(params, **{name: params[name] + step})
            lo = dict(params, **{name: params[name] - step})
            dcl = (self.cl_bands(hi) - self.cl_bands(lo)) / (2 * step)
            cols.append(flatten_band_major(dcl))
        return np.stack(cols, axis=1)

    def u_template(self, params, ratio_fn):
        """Raw contamination Delta C = C[P*R] - C[P], (n_d,) band-major."""
        return (flatten_band_major(self.cl_bands(params, ratio_fn))
                - flatten_band_major(self.cl_bands(params)))

    # ------------------------------------------------------------- validation ref
    def camb_source_window_cls(self, params, lmax=2000):
        """CAMB's own lensing-window C_ell (validation reference only; disk-cached
        because the Stop hook re-runs the suite and this is the slowest call)."""
        key = f"srcwin_{self._key(params)}_l{lmax}_nb{self.survey.nbins}"
        if self.cache_dir and (self.cache_dir / f"{key}.npz").exists():
            dat = np.load(self.cache_dir / f"{key}.npz")
            return {(i, j): dat[f"{i}_{j}"] for (i, j) in self.pairs}

        import camb
        from camb.sources import SplinedSourceWindow

        Om, s8, ns = params["Om"], params["s8"], params["ns"]
        h = H_FIX
        common = dict(H0=100 * h, ombh2=OB_FIX * h**2, omch2=(Om - OB_FIX) * h**2,
                      ns=ns, mnu=0.0, halofit_version="takahashi")
        pars = camb.set_params(As=2e-9, WantTransfer=True, **common)
        pars.set_matter_power(redshifts=[0.0], kmax=3.0)
        s8_0 = camb.get_results(pars).get_sigma8_0()
        pars = camb.set_params(As=2e-9 * (s8 / s8_0) ** 2, WantTransfer=True,
                               NonLinear=camb.model.NonLinear_both, **common)
        pars.set_for_lmax(lmax + 200)
        pars.SourceWindows = [
            SplinedSourceWindow(source_type="lensing", z=self.z, W=self.nz_bins[i])
            for i in range(self.survey.nbins)]
        res = camb.get_results(pars)
        d = res.get_source_cls_dict(lmax=lmax, raw_cl=True)
        out = {(i, j): d[f"W{i+1}xW{j+1}"] for (i, j) in self.pairs}
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            np.savez(self.cache_dir / f"{key}.npz",
                     **{f"{i}_{j}": v for (i, j), v in out.items()})
        return out


def _revcum(f, z):
    """g(z) = int_z^{zmax} f(z') dz' via reverse cumulative trapezoid."""
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(z)
    return np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
