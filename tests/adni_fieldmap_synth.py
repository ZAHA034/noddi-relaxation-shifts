"""Synthetic field-map sessions for the tests of plan 19-6 (decomp/adni/fieldmap19.py, pipeline.py field-map path, orchestrate.py
--fieldmap). Nothing here comes from any real person.

Sidecars follow what dcm2niix writes for a Siemens GRE field map («Field Mapping», ADNI3 Advanced Prisma protocol: TE1 4.92 ms,
TE2 7.38 ms, magnitude and phase reconstructed): the magnitude series gives two files with EchoNumber 1 and 2 and their EchoTime,
ImageType with «M»; the phase-difference series (the next series number) gives one file with ImageType «P», EchoNumber 2,
EchoTime of the second echo and EchoTime1 · EchoTime2. Echo times are in seconds, as dcm2niix writes them. The phase values use
the range of current dcm2niix for Siemens phase (-4096 to 4094 for -pi to pi).

make_session() writes one staging folder (main series, field-map role files, READY) for the real-tool run: a small head with
white matter (one fibre direction), grey matter, ventricles and scalp; the main series is distorted along its phase-encoding axis
by a smooth field (a positive blob in front and a gentle gradient) through displacement = field (Hz) x readout time (voxels),
pulled from the undistorted image at y - DISTORT_SIGN x displacement. DISTORT_SIGN is a convention of this phantom only; it does
not tell the sign of real data (plan 19-6 fixes that with the pilot).
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np

TE1, TE2 = 0.00492, 0.00738                     # s, ADNI3 Advanced Prisma «Field Mapping»
TRT = 0.05                                      # s, total readout time of the synthetic main series
DISTORT_SIGN = 1
SHELLS = [0] + [500] * 6 + [1000] * 12 + [0] + [2000] * 12 + [0]


def mag_sidecar(echo: int, series_number: int = 5) -> dict:
    return dict(Modality="MR", MagneticFieldStrength=3, Manufacturer="Siemens", ManufacturersModelName="Prisma_fit",
                SeriesDescription="Field Mapping", ProtocolName="Field Mapping", ScanningSequence="GR", SequenceVariant="SP",
                SequenceName="*fm2d2r", ImageType=["ORIGINAL", "PRIMARY", "M", "ND"], SeriesNumber=series_number,
                SliceThickness=3, EchoNumber=echo, EchoTime=TE1 if echo == 1 else TE2, RepetitionTime=0.571, FlipAngle=60,
                PhaseEncodingDirection="i", ConversionSoftware="dcm2niix")


def phase_sidecar(series_number: int = 6) -> dict:
    return dict(Modality="MR", MagneticFieldStrength=3, Manufacturer="Siemens", ManufacturersModelName="Prisma_fit",
                SeriesDescription="Field Mapping", ProtocolName="Field Mapping", ScanningSequence="GR", SequenceVariant="SP",
                SequenceName="*fm2d2r", ImageType=["ORIGINAL", "PRIMARY", "P", "ND"], SeriesNumber=series_number,
                SliceThickness=3, EchoNumber=2, EchoTime=TE2, EchoTime1=TE1, EchoTime2=TE2, RepetitionTime=0.571, FlipAngle=60,
                PhaseEncodingDirection="i", ConversionSoftware="dcm2niix")


def dcm2niix_fieldmap(mag_dir, phase_dir, mag_sn: int = 5, ph_sn: int = 6, shape=(6, 6, 5), with_e2: bool = True,
                      phase_json: dict = None) -> dict:
    """The files dcm2niix (-f %p_%s) writes for one Siemens GRE field map: <name>_<sn>_e1 and _e2 (magnitude) in mag_dir and
    <name>_<sn>_e2_ph (phase difference) in phase_dir (ADNI keeps the two series in separate image folders); phase_dir None
    leaves the phase difference out. Tiny images. Returns the sidecar paths by role (e1, e2, ph)."""
    import nibabel as nib
    files = [("e1", mag_dir, f"Field_Mapping_{mag_sn}_e1", mag_sidecar(1, mag_sn))]
    if with_e2:
        files.append(("e2", mag_dir, f"Field_Mapping_{mag_sn}_e2", mag_sidecar(2, mag_sn)))
    if phase_dir is not None:
        files.append(("ph", phase_dir, f"Field_Mapping_{ph_sn}_e2_ph", phase_json if phase_json is not None else phase_sidecar(ph_sn)))
    out = {}
    for role, d, stem, sc in files:
        d = pathlib.Path(d)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{stem}.json").write_text(json.dumps(sc))
        nib.save(nib.Nifti1Image(np.ones(shape, np.int16), np.eye(4)), str(d / f"{stem}.nii.gz"))
        out[role] = d / f"{stem}.json"
    return out


# ------------------------------------------------------------------------------------------------ a session for the real tools
def _affine(vox: float, shape, offset=(0.0, 0.0, 0.0)):
    a = np.diag([vox, vox, vox, 1.0])
    a[:3, 3] = [-(n - 1) * vox / 2.0 + o for n, o in zip(shape, offset)]
    return a


def _world(shape, aff):
    ijk = np.stack(np.meshgrid(*[np.arange(n) for n in shape], indexing="ij"), -1).astype(float)
    return ijk @ aff[:3, :3].T + aff[:3, 3]


def field_hz(xyz, amp: float = 45.0) -> np.ndarray:
    """A smooth off-resonance field (Hz): a positive blob in front and below (as above the sinuses) and a gentle gradient."""
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
    return amp * np.exp(-(x ** 2 + (y - 40.0) ** 2 + (z + 20.0) ** 2) / (2 * 18.0 ** 2)) + 0.15 * y


def _tissue(xyz):
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
    r = np.sqrt((x / 52.0) ** 2 + (y / 64.0) ** 2 + (z / 46.0) ** 2)
    head, brain = r < 1.12, r < 1.0
    wm = r < 0.62
    vent = (np.sqrt((x / 8.0) ** 2 + (y / 18.0) ** 2 + (z / 9.0) ** 2) < 1.0)
    return dict(scalp=head & ~brain, brain=brain, wm=wm & ~vent, gm=brain & ~wm, csf=vent & brain)


def _dirs(n: int, rng) -> np.ndarray:
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def make_session(sess, seed: int = 7, vox: float = 4.0, shape=(32, 36, 27), fmap_vox: float = 3.5, fmap_shape=(34, 40, 28),
                 dte_in_ready: bool = True) -> dict:
    """One staging folder as orchestrate.prepare --fieldmap leaves it (main series without a reverse series, fmap_mag, fmap_phase,
    READY). The main series has an odd number of slices, so the padded grid is used. Returns the truth (field range, b-values)."""
    import nibabel as nib
    from scipy import ndimage as ndi
    sess = pathlib.Path(sess)
    sess.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    # main series: true images on the diffusion grid, then the distortion along j
    aff = _affine(vox, shape)
    xyz = _world(shape, aff)
    t = _tissue(xyz)
    s0 = np.zeros(shape)
    s0[t["scalp"]], s0[t["gm"]], s0[t["wm"]], s0[t["csf"]] = 0.25, 1.0, 0.75, 1.8
    bvals = np.array(SHELLS, float)
    g = np.zeros((len(bvals), 3))
    g[bvals > 0] = _dirs(int((bvals > 0).sum()), rng)
    dwi = np.zeros(shape + (len(bvals),))
    for i, (b, v) in enumerate(zip(bvals, g)):
        b_ms = b * 1e-3                                         # b in ms/um^2 against D in um^2/ms
        wm_sig = np.exp(-b_ms * (1.7 * v[0] ** 2 + 0.35 * (v[1] ** 2 + v[2] ** 2)))
        sig = np.where(t["wm"], wm_sig, np.where(t["csf"], np.exp(-b_ms * 3.0), np.where(t["gm"], np.exp(-b_ms * 0.8),
                                                                                         np.exp(-b_ms * 1.0))))
        dwi[..., i] = s0 * sig
    f = field_hz(xyz)
    disp = DISTORT_SIGN * f * TRT                               # voxels along +j
    jj = np.arange(shape[1])[None, :, None] - disp
    ii = np.broadcast_to(np.arange(shape[0])[:, None, None], shape)
    kk = np.broadcast_to(np.arange(shape[2])[None, None, :], shape)
    jj = np.broadcast_to(jj, shape)
    dist = np.stack([ndi.map_coordinates(dwi[..., i], [ii, jj, kk], order=1, mode="constant") for i in range(len(bvals))], -1)
    sigma = 0.015
    dist = np.sqrt((dist + rng.normal(0, sigma, dist.shape)) ** 2 + rng.normal(0, sigma, dist.shape) ** 2)
    nib.save(nib.Nifti1Image((dist * 1000).astype(np.int16), aff), str(sess / "main.nii.gz"))
    (sess / "main.bval").write_text(" ".join(f"{int(b)}" for b in bvals) + "\n")
    (sess / "main.bvec").write_text("\n".join(" ".join(f"{x:.6f}" for x in g[:, c]) for c in range(3)) + "\n")
    (sess / "main.json").write_text(json.dumps(dict(Manufacturer="Siemens", ManufacturersModelName="Prisma_fit",
                                                    SeriesDescription="Axial MB DTI", EchoTime=0.071, RepetitionTime=3.4,
                                                    PhaseEncodingDirection="j", TotalReadoutTime=TRT, SeriesNumber=8)))
    # field map: its own grid (other voxel size and a small offset), undistorted magnitude, wrapped phase difference
    faff = _affine(fmap_vox, fmap_shape, offset=(1.3, -0.8, 0.6))
    fxyz = _world(fmap_shape, faff)
    ft = _tissue(fxyz)
    mag = np.zeros(fmap_shape)
    mag[ft["scalp"]], mag[ft["gm"]], mag[ft["wm"]], mag[ft["csf"]] = 0.9, 0.7, 0.85, 0.45
    mag = np.sqrt((mag + rng.normal(0, 0.02, fmap_shape)) ** 2 + rng.normal(0, 0.02, fmap_shape) ** 2)
    head = ft["scalp"] | ft["brain"]
    phi = 2 * math.pi * field_hz(fxyz) * (TE2 - TE1)
    phi = np.where(head, phi, rng.uniform(-math.pi, math.pi, fmap_shape))            # noise phase outside the head
    phi = (phi + math.pi) % (2 * math.pi) - math.pi
    raw = np.clip(np.round(phi / math.pi * 4096), -4096, 4094).astype(np.int16)
    nib.save(nib.Nifti1Image((mag * 1000).astype(np.int16), faff), str(sess / "fmap_mag.nii.gz"))
    nib.save(nib.Nifti1Image(raw, faff), str(sess / "fmap_phase.nii.gz"))
    (sess / "fmap_mag.json").write_text(json.dumps(mag_sidecar(1)))
    (sess / "fmap_phase.json").write_text(json.dumps(phase_sidecar()))
    ready = dict(has_rev=False, rev_polarity="none", has_t1=False, has_flair=False, te=71, batch="batch_001", has_fmap=True,
                 fmap_dte_ms=round((TE2 - TE1) * 1000, 3) if dte_in_ready else None)
    (sess / "READY").write_text(json.dumps(ready))
    inside = t["brain"]
    return dict(field_min=float(f[inside].min()), field_max=float(f[inside].max()), disp_max=float(np.abs(disp[inside]).max()),
                n_vol=len(bvals))
