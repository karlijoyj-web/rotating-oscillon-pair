"""Small CPU checks for new and archived clock-and-capture launches."""
from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np

from launch import CASES, Experiment, collide, make_layers


def centered_velocity(field, old, dx, dt):
    interior = np.s_[1:-1, 1:-1]
    acceleration = collide.wave.acceleration(field, dx)
    return (field[interior] - old[interior])/dt + .5*dt*acceleration


class LaunchTests(unittest.TestCase):
    def test_record_without_centre_uses_the_archived_baseline(self):
        baseline = next(case for case in CASES if case.name == 'baseline')
        self.assertEqual(baseline.center, 'original')
        self.assertEqual(Experiment.from_record('{"name":"baseline"}'), baseline)
        self.assertEqual(Experiment('new').center, 'quadratic')

    def test_field_and_boosted_velocity_through_each_centre(self):
        # q(t,r) = 2 + t + 3r², p(t,r) = 1. Only the inner continuation is exact.
        times = np.array([0., 10.])
        radii = np.array([.05, .15, .25])
        field = 2 + times[:, None] + 3*radii**2
        history = times, radii, field, np.ones_like(field)
        case = Experiment('new', phase=15.6)
        gamma = 1 / np.sqrt(1 - case.speed**2)
        dx = .02
        dt = dx / 4
        offsets = dx * np.arange(-4, 5)
        beta = np.ones((len(offsets), len(offsets)))

        for side in (-1, 1):
            x = side*11.89/2 + offsets
            y = side*20 + offsets
            geometry = (x, y, dx, dt, beta, np.pad(beta, 1, mode='edge'))
            with self.subTest(side=side), patch('launch.geometry', return_value=geometry), \
                    patch.object(collide.wave.throw, 'breath_table', return_value=history):
                *_, q, old = make_layers('h', case)
                *_, legacy_q, legacy_old = make_layers('h', replace(case, center='original'))
                *_, inverted_q, inverted_old = make_layers('h', replace(case, invert=True))
                np.testing.assert_array_equal(inverted_q, -q)
                np.testing.assert_array_equal(inverted_old, -old)

                along = gamma * (side*y[:, None] - 20)
                radius2 = (x - side*11.89/2)**2 + along**2
                inside = radius2 < radii[0]**2
                time = collide.wave.throw.TMID + np.deg2rad(case.phase)/collide.wave.PITCH + case.speed*along
                expected_q = 2 + time + 3*radius2
                expected_p = np.broadcast_to(gamma*(1 + 6*case.speed*along), inside.shape)
                p = centered_velocity(q, old, dx, dt)
                legacy_p = centered_velocity(legacy_q, legacy_old, dx, dt)

                np.testing.assert_allclose(q[1:-1, 1:-1][inside], expected_q[inside], rtol=0, atol=1e-12)
                np.testing.assert_allclose(p[inside], expected_p[inside], rtol=0, atol=1e-11)
                np.testing.assert_array_equal(q[1:-1, 1:-1][~inside], legacy_q[1:-1, 1:-1][~inside])
                np.testing.assert_allclose(p[~inside], legacy_p[~inside], rtol=0, atol=1e-11)


if __name__ == '__main__':
    unittest.main()
