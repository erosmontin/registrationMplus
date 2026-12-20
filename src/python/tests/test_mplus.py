"""Targeted tests of the mplus nanobind API (run by CTest as python_api)."""
import json
import os
import subprocess
import tempfile
import threading
import unittest

import numpy as np
import SimpleITK as sitk

import mplus


def rotation(axis, degrees):
    a = np.deg2rad(degrees)
    c, s = np.cos(a), np.sin(a)
    i, j = [k for k in range(3) if k != axis]
    r = np.eye(3)
    r[i, i], r[i, j], r[j, i], r[j, j] = c, -s, s, c
    return r


OBLIQUE = rotation(2, 20) @ rotation(0, 10)


def grid_points(shape, spacing, origin, direction):
    """Physical points (z, y, x, 3) of an image grid."""
    z, y, x = np.meshgrid(*[np.arange(n) for n in shape], indexing="ij")
    index = np.stack([x, y, z], -1).astype(float)
    d = np.asarray(direction).reshape(3, 3)
    return np.asarray(origin) + (index * spacing) @ d.T


def phantom(p):
    """Asymmetric smooth body with a sharp ellipsoid and an off-centre blob (as core_phantom.h)."""
    x, y, z = p[..., 0], p[..., 1], p[..., 2]
    e = (x / 18) ** 2 + (y / 12) ** 2 + (z / 9) ** 2
    b = (x - 9) ** 2 + (y + 6) ** 2 + (z - 4) ** 2
    return 100 / (1 + np.exp((e - 1) * 12)) + 80 * np.exp(-b / 50) + 0.6 * x + 0.3 * y


def labels_of(p):
    x, y, z = p[..., 0], p[..., 1], p[..., 2]
    e = (x / 18) ** 2 + (y / 12) ** 2 + (z / 9) ** 2
    b = (x - 9) ** 2 + (y + 6) ** 2 + (z - 4) ** 2
    return np.where(b < 25, 2, np.where(e < 1, 1, 0)).astype(np.int16)


def centred_image(n, spacing, direction=np.eye(3), value=phantom, mapping=lambda p: p):
    d = np.asarray(direction)
    origin = -d @ (np.full(3, spacing * (n - 1) / 2))
    shape = (n, n, n)
    p = grid_points(shape, spacing, origin, d.ravel())
    return mplus.Image(value(mapping(p)).astype(np.float32 if value is phantom else np.int16),
                       (spacing,) * 3, origin, d.ravel())


# Known fixed->moving similarity transform.
KNOWN_R = rotation(2, 5)
KNOWN_T = np.array([3.0, -2.0, 1.5])


def known(p):
    return p @ KNOWN_R.T + KNOWN_T


def mse_stage(kind, **extra):
    stage = {"transform": kind,
             "metric": {"mi": {"weight": 0}, "mse": {"weight": 1, "sampling": 0.5}},
             "levels": [{"shrink": 2, "smoothing_mm": 1.0}, {"shrink": 1, "smoothing_mm": 0.0}]}
    stage.update(extra)
    return stage


SIMILARITY = {"threads": 2, "stages": [mse_stage(
    "similarity", initializer="geometry",
    optimizer={"iterations": 300, "minimum_step": 1e-3, "maximum_step": 2.0, "translation_scale": 1e-3})]}


def sitk_transform_file(tmp, transform, name):
    path = os.path.join(tmp, name)
    sitk.WriteTransform(transform, path)
    return mplus.read_transform(path)


class GeometryTest(unittest.TestCase):
    """Conventions against SimpleITK: points, oblique/unequal grids, labels, composition."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="mplus_py_")
        affine = sitk.AffineTransform(3)
        affine.SetMatrix((OBLIQUE * 1.05).ravel())
        affine.SetTranslation((2.0, -1.0, 3.0))
        affine.SetCenter((1.0, 2.0, -1.0))
        cls.sitk_affine = affine
        bspline = sitk.BSplineTransformInitializer(sitk.Image([8, 8, 8], sitk.sitkFloat32), [3, 3, 3])
        bspline.SetParameters(np.random.default_rng(1).normal(0, 1.5, bspline.GetNumberOfParameters()).tolist())
        cls.sitk_composite = sitk.CompositeTransform([affine, bspline])
        cls.affine = sitk_transform_file(cls.tmp, affine, "affine.tfm")
        cls.composite = sitk_transform_file(cls.tmp, cls.sitk_composite, "composite.h5")
        cls.moving = centred_image(24, 2.0, OBLIQUE)
        cls.reference = centred_image(20, 2.5, rotation(1, 15))  # different grid and orientation

    def test_points_and_composition_match_sitk(self):
        pts = np.random.default_rng(0).uniform(-20, 20, (50, 3))
        for ours, theirs in [(self.affine, self.sitk_affine), (self.composite, self.sitk_composite)]:
            expected = np.array([theirs.TransformPoint(p.tolist()) for p in pts])
            np.testing.assert_allclose(ours.transform_points(pts), expected, atol=1e-9)
            back = mplus.to_sitk_transform(ours)
            np.testing.assert_allclose([back.TransformPoint(p.tolist()) for p in pts], expected, atol=1e-9)
        self.assertEqual([c["type"].split("_")[0] for c in self.composite.components()],
                         ["AffineTransform", "BSplineTransform"])

    def test_warp_matches_sitk_on_oblique_unequal_grids(self):
        ours = mplus.warp(self.moving, self.affine, self.reference)
        theirs = sitk.Resample(self.moving.to_sitk(), self.reference.to_sitk(), self.sitk_affine, sitk.sitkLinear,
                               0.0, sitk.sitkFloat32)
        self.assertEqual(ours.array.shape, self.reference.array.shape)
        self.assertEqual(ours.geometry, self.reference.geometry)
        np.testing.assert_allclose(ours.array, sitk.GetArrayFromImage(theirs), atol=1e-3)
        self.assertGreater(np.abs(ours.array).max(), 10)

    def test_noncontiguous_and_sitk_inputs(self):
        flipped = mplus.Image(self.moving.array[:, :, ::-1], self.moving.spacing, self.moving.origin,
                              self.moving.direction)
        self.assertFalse(flipped.array.flags.c_contiguous)
        a = mplus.warp(flipped, self.affine, self.reference).array
        b = mplus.warp(mplus.Image(flipped.array.copy(), *self.moving.geometry), self.affine, self.reference).array
        np.testing.assert_array_equal(a, b)
        c = mplus.warp(self.moving.to_sitk(), self.affine, self.reference.to_sitk()).array
        np.testing.assert_array_equal(c, mplus.warp(self.moving, self.affine, self.reference).array)

    def test_labels_nearest_neighbour(self):
        labels = centred_image(24, 2.0, OBLIQUE, value=labels_of)
        out = mplus.warp_labels(labels, self.composite, self.reference)
        self.assertEqual(out.array.dtype, np.int16)
        theirs = sitk.Resample(labels.to_sitk(), self.reference.to_sitk(), self.sitk_composite,
                               sitk.sitkNearestNeighbor, 0, sitk.sitkInt16)
        np.testing.assert_array_equal(out.array, sitk.GetArrayFromImage(theirs))
        self.assertEqual(set(np.unique(out.array)), {0, 1, 2})

    def test_displacement_field(self):
        u = mplus.displacement_field(self.composite, self.reference)
        p = grid_points(self.reference.array.shape, 2.5, self.reference.origin, self.reference.direction)
        expected = self.composite.transform_points(p.reshape(-1, 3)).reshape(p.shape) - p
        self.assertEqual(u.shape, self.reference.array.shape + (3,))
        np.testing.assert_allclose(u, expected, atol=1e-4)

    def test_transform_file_round_trip(self):
        path = os.path.join(self.tmp, "again.h5")
        self.composite.write(path)
        pts = np.random.default_rng(2).uniform(-15, 15, (20, 3))
        np.testing.assert_allclose(mplus.read_transform(path).transform_points(pts),
                                   self.composite.transform_points(pts), atol=1e-9)

    def test_errors(self):
        with self.assertRaises(ValueError):
            mplus.Image(np.zeros((4, 4)))
        with self.assertRaises(ValueError):
            mplus.warp(mplus.Image(np.zeros((4, 4, 4)), direction=np.zeros(9)), self.affine, self.reference)
        with self.assertRaises(ValueError):
            mplus.warp(self.moving, self.affine, self.reference, interpolation="cubic")
        with self.assertRaises(ValueError):
            mplus.warp_labels(mplus.Image(np.full((4, 4, 4), 0.5)), self.affine, self.reference)
        with self.assertRaises(TypeError):
            mplus.warp([1, 2], self.affine, self.reference)
        with self.assertRaises(mplus.ConfigError):
            mplus.resolve_config({"stages": [{"transform": "bspline"}, {"transform": "rigid"}]})
        with self.assertRaises(mplus.ConfigError):
            mplus.resolve_config({"stages": [{"transform": "rigid"}]}, preset="affine")
        with self.assertRaises(ValueError):
            mplus.register(self.moving, self.moving, fixed_labels=self.moving)
        with self.assertRaises(ValueError):
            mplus.register(self.moving, self.moving, SIMILARITY, initial=self.composite)
        with self.assertRaises(mplus.ConfigError):
            mplus.register(self.moving, self.moving, {"stages": [{"transform": "rigid", "metric": {
                "label": {"weight": 1}}}]})


class RegistrationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Oblique fixed image sampled at known(x): registration must recover x_m = known(x_f).
        cls.fixed = centred_image(32, 2.0, OBLIQUE, mapping=known)
        cls.moving = centred_image(48, 2.0)  # larger field of view covering the oblique fixed image
        cls.result = mplus.register(cls.fixed, cls.moving, SIMILARITY)

    def mapping_error(self, transform):
        p = grid_points((8, 8, 8), 4.0, (-14, -14, -14), np.eye(3).ravel()).reshape(-1, 3)
        return np.linalg.norm(transform.transform_points(p) - known(p), axis=1)

    def test_recovers_known_similarity(self):
        err = self.mapping_error(self.result.transform)
        self.assertLess(err.mean(), 0.3, err.mean())
        self.assertEqual(len(self.result.reports), 2)
        self.assertEqual(self.result.config["stages"][0]["transform"], "similarity")
        before = np.abs(self.fixed.array - mplus.warp(self.moving, mplus.read_transform(
            self._identity()), self.fixed).array).mean()
        after = np.abs(self.fixed.array - mplus.warp(self.moving, self.result.transform, self.fixed).array).mean()
        self.assertLess(after, 0.3 * before)

    def _identity(self):
        path = os.path.join(tempfile.mkdtemp(prefix="mplus_py_"), "identity.tfm")
        sitk.WriteTransform(sitk.AffineTransform(3), path)
        return path

    def test_deterministic_and_concurrent(self):
        results = [None, None]

        def run(i):
            results[i] = mplus.register(self.fixed, self.moving, SIMILARITY).transform

        threads = [threading.Thread(target=run, args=(i,)) for i in range(2)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        reference = self.result.transform.components()[0]["parameters"]
        for r in results:
            self.assertEqual(r.components()[0]["parameters"], reference)

    def test_bspline_reuses_initial_transform(self):
        linear = mplus.read_transform(self._linear_file())
        config = {"threads": 2, "stages": [mse_stage("bspline", grid={"spacing_mm": 16.0, "border_knots": 2},
                                                     optimizer={"iterations": 15, "evaluations": 15},
                                                     levels=[{"shrink": 1, "smoothing_mm": 0.0}])]}
        result = mplus.register(self.fixed, self.moving, config, initial=linear)
        types = [c["type"].split("_")[0] for c in result.transform.components()]
        self.assertEqual(types[-1], "BSplineTransform")
        self.assertLess(self.mapping_error(result.transform).mean(), 0.4)

    def test_bspline_approximates_displacement_field(self):
        # The registered similarity as a dense field, absorbed into the B-spline (no double application).
        field = mplus.displacement_transform(mplus.displacement_field(self.result.transform, self.fixed), self.fixed)
        config = {"threads": 2, "stages": [mse_stage("bspline", initializer="approximate",
                                                     grid={"spacing_mm": 16.0, "border_knots": 1},
                                                     optimizer={"iterations": 5, "evaluations": 5},
                                                     levels=[{"shrink": 1, "smoothing_mm": 0.0}])]}
        result = mplus.register(self.fixed, self.moving, config, initial=field)
        types = [c["type"].split("_")[0] for c in result.transform.components()]
        self.assertEqual(types, ["BSplineTransform"])
        self.assertEqual(len(result.fits), 1)
        self.assertLess(result.fits[0]["max_mm"], 0.05)
        self.assertEqual(result.config["stages"][0]["initializer"], "approximate")

    def test_landmark_initialisation(self):
        f = np.random.default_rng(3).uniform(-12, 12, (8, 3))
        result = mplus.register(self.fixed, self.moving, SIMILARITY, landmarks=(f, known(f)))
        self.assertLess(self.mapping_error(result.transform).mean(), 0.3)

    def _linear_file(self):
        path = os.path.join(tempfile.mkdtemp(prefix="mplus_py_"), "linear.h5")
        self.result.transform.write(path)
        reread = mplus.read_transform(path).components()
        sitk.WriteTransform(mplus.to_sitk_transform(self.result.transform), path.replace(".h5", ".tfm"))
        self.assertEqual(reread[0]["parameters"], self.result.transform.components()[0]["parameters"])
        return path.replace(".h5", ".tfm")

    @unittest.skipUnless(os.environ.get("MPLUS_CLI"), "MPLUS_CLI not set")
    def test_cli_parity(self):
        tmp = tempfile.mkdtemp(prefix="mplus_py_")
        sitk.WriteImage(self.fixed.to_sitk(), os.path.join(tmp, "fixed.nii.gz"))
        sitk.WriteImage(self.moving.to_sitk(), os.path.join(tmp, "moving.nii.gz"))
        with open(os.path.join(tmp, "plan.json"), "w") as f:
            json.dump(SIMILARITY, f)
        subprocess.run([os.environ["MPLUS_CLI"], "register", os.path.join(tmp, "fixed.nii.gz"),
                        os.path.join(tmp, "moving.nii.gz"), "-c", os.path.join(tmp, "plan.json"), "-t",
                        os.path.join(tmp, "cli.h5"), "-q"], check=True)
        cli = mplus.read_transform(os.path.join(tmp, "cli.h5")).components()
        ours = mplus.register(sitk.ReadImage(os.path.join(tmp, "fixed.nii.gz")),
                              sitk.ReadImage(os.path.join(tmp, "moving.nii.gz")), SIMILARITY).transform.components()
        self.assertEqual(cli[0]["parameters"], ours[0]["parameters"])
        self.assertEqual(cli[0]["fixed_parameters"], ours[0]["fixed_parameters"])


if __name__ == "__main__":
    unittest.main()
