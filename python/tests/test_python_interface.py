import unittest

import numpy as np

import eikonal_solver as es


class EikonalPythonInterfaceTests(unittest.TestCase):
    def test_shape_layout_and_order(self):
        nx = 41
        ny = 37
        dx = 10e-3
        centre = (2e-3, -3e-3)
        c = 1500.0
        slowness = np.full((nx, ny), 1.0 / c)
        sources = np.array([
            [-73e-3, 34e-3],
            [61e-3, -42e-3],
        ])

        x = (np.arange(nx) - (nx - 1) / 2) * dx + centre[0]
        y = (np.arange(ny) - (ny - 1) / 2) * dx + centre[1]
        X = x[:, None]
        Y = y[None, :]
        analytic = np.empty((nx, ny, sources.shape[0]), order="F")
        for source in range(sources.shape[0]):
            analytic[:, :, source] = np.hypot(
                X - sources[source, 0], Y - sources[source, 1]
            ) / c

        default = es.solve(slowness, dx, centre, sources)
        second = es.solve(slowness, dx, centre, sources, order=2)
        first = es.solve(slowness, dx, centre, sources, order=1)

        self.assertEqual(default.shape, (nx, ny, sources.shape[0]))
        self.assertTrue(default.flags.f_contiguous)
        self.assertTrue(np.array_equal(default, second))
        self.assertLess(
            np.sqrt(np.mean((second - analytic) ** 2)),
            np.sqrt(np.mean((first - analytic) ** 2)),
        )

    def test_single_source_stays_source_last(self):
        slowness = np.full((11, 9), 1.0 / 1500.0)
        result = es.solve(slowness, 1e-3, (0.0, 0.0), (0.0, 0.0))
        self.assertEqual(result.shape, (11, 9, 1))

    def test_linear_source_initialisation(self):
        nx = 7
        ny = 7
        dx = 0.1
        centre = (0.03, -0.02)
        x = (np.arange(nx) - (nx - 1) / 2) * dx + centre[0]
        y = (np.arange(ny) - (ny - 1) / 2) * dx + centre[1]
        X = x[:, None]
        Y = y[None, :]

        base = 1.0 / 1500.0
        ax = 1.2e-4
        ay = -0.8e-4
        slowness = base + ax * X + ay * Y
        source = np.array([x[3] + 0.31 * dx, y[2] + 0.63 * dx])
        field = es.solve(slowness, dx, centre, source)[:, :, 0]
        source_slowness = base + ax * source[0] + ay * source[1]

        for ix in (3, 4):
            for iy in (2, 3):
                distance = np.hypot(x[ix] - source[0], y[iy] - source[1])
                expected = distance * 0.5 * (
                    source_slowness + slowness[ix, iy]
                )
                self.assertAlmostEqual(field[ix, iy], expected, delta=5e-18)

    def test_ray_projection_matches_source_by_source(self):
        nx = 61
        ny = 55
        dx = 1e-3
        centre = (2e-3, -3e-3)
        ds = 0.4e-3
        c = 1500.0
        sources = np.array([
            [-12.3e-3, 4.7e-3],
            [10.2e-3, -11.4e-3],
        ])
        receivers = np.array([
            [18.4e-3, 11.2e-3],
            [21.1e-3, -15.5e-3],
            [-3.2e-3, 19.4e-3],
        ])
        residuals = np.array([
            [0.15, -0.10],
            [0.30, -0.25],
            [0.45, -0.40],
        ])

        x = (np.arange(nx) - (nx - 1) / 2) * dx + centre[0]
        y = (np.arange(ny) - (ny - 1) / 2) * dx + centre[1]
        X = x[:, None]
        Y = y[None, :]
        times = np.empty((nx, ny, sources.shape[0]), order="F")
        for source in range(sources.shape[0]):
            times[:, :, source] = np.hypot(
                X - sources[source, 0], Y - sources[source, 1]
            ) / c

        parallel = es.project_rays(
            times, dx, centre, sources, receivers, residuals, ds
        )
        serial = np.zeros((nx, ny), order="F")
        for source in range(sources.shape[0]):
            serial += es.project_rays(
                times[:, :, source : source + 1],
                dx,
                centre,
                sources[source],
                receivers,
                residuals[:, source : source + 1],
                ds,
            )

        self.assertEqual(parallel.shape, (nx, ny))
        self.assertTrue(parallel.flags.f_contiguous)
        scale = max(float(np.max(np.abs(serial))), 1.0)
        self.assertLessEqual(float(np.max(np.abs(parallel - serial))), 1e-12 * scale)

    def test_straight_ray_projection_geometry_and_scaling(self):
        n = 21
        dx = 1e-3
        ds = 0.4e-3
        centre = (0.0, 0.0)
        coordinates = (np.arange(n) - (n - 1) / 2) * dx
        X, Y = np.meshgrid(coordinates, coordinates, indexing="ij")
        source = np.array([[-6.3e-3, 0.0]])
        receiver = np.array([[6.2e-3, 0.0]])
        times = np.hypot(X - source[0, 0], Y - source[0, 1])[:, :, None]

        positive = es.project_rays(
            times, dx, centre, source, receiver, [[2.0]], ds
        )
        negative = es.project_rays(
            times, dx, centre, source, receiver, [[-1.5]], ds
        )

        centre_index = n // 2
        expected_cross_section = dx * np.array([1.0, 2.0, 1.0])
        np.testing.assert_allclose(
            positive[centre_index, centre_index - 1 : centre_index + 2],
            expected_cross_section,
            rtol=0.0,
            atol=1e-15,
        )
        occupied_y = np.flatnonzero(np.any(positive != 0.0, axis=0))
        np.testing.assert_array_equal(
            occupied_y,
            np.arange(centre_index - 1, centre_index + 2),
        )
        np.testing.assert_allclose(negative, -0.75 * positive, rtol=0.0, atol=1e-15)

    def test_validation(self):
        slowness = np.full((11, 9), 1.0 / 1500.0)
        dx = 1e-3
        max_x = (slowness.shape[0] - 1) * dx / 2
        with self.assertRaises(ValueError):
            es.solve(slowness, dx, (0.0, 0.0), (max_x + 1e-6, 0.0))
        with self.assertRaises(ValueError):
            es.solve(slowness, 0.0, (0.0, 0.0), (0.0, 0.0))
        with self.assertRaises(ValueError):
            es.solve(slowness, dx, (0.0, 0.0), (0.0, 0.0), order=3)


if __name__ == "__main__":
    unittest.main()
