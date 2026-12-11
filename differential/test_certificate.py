#!/usr/bin/env python3
"""Acceptance tests, including deliberate failures, run without importing the producer."""

import copy
import json
from pathlib import Path
import unittest

from check_certificate import InvalidCertificate, check


class DifferentialCertificateTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.baseline = json.loads(Path(__file__).with_name("paley12_differential.json").read_text())

    def test_full_certificate(self):
        self.assertEqual(check(self.baseline), {
            "order": 12, "generators": 66, "rank": 2, "kernel_dimension": 64,
            "entries": 144, "comparisons": 10296, "minimum_raw_gap": 4, "maximum_raw_gap": 2824
        })

    def test_incorrect_hadamard(self):
        cert = copy.deepcopy(self.baseline)
        cert["hadamard"][3][4] *= -1
        with self.assertRaisesRegex(InvalidCertificate, "Hadamard Gram identity failed"):
            check(cert)

    def test_rank_deficient_jacobian(self):
        cert = copy.deepcopy(self.baseline)
        cert["energy_jacobian"][1] = cert["energy_jacobian"][0][:]
        with self.assertRaisesRegex(InvalidCertificate, "Energy Jacobian has deficient rank"):
            check(cert)

    def test_nonseparating_nonzero_kernel_tangent(self):
        cert = copy.deepcopy(self.baseline)
        tangent = cert["kernel_basis_rows"][0]
        self.assertTrue(any(tangent))
        self.assertTrue(all(sum(x*y for x, y in zip(tangent, row)) == 0 for row in cert["energy_jacobian"]))
        cert["tangent_generator_coordinates"] = tangent
        cert["tangent_basis_coordinates"] = [1] + [0]*63
        cert["tangent_skew_matrix"] = [[0]*12 for _ in range(12)]
        for x, (i, j) in zip(tangent, cert["generators"], strict=True):
            cert["tangent_skew_matrix"][i][j] = x
            cert["tangent_skew_matrix"][j][i] = -x
        cert["entry_square_derivative_vector"] = [
            sum(a*b for a, b in zip(row, tangent)) for row in cert["entry_square_jacobian"]
        ]
        self.assertLess(len(set(cert["entry_square_derivative_vector"])), 144)
        with self.assertRaisesRegex(InvalidCertificate, "Nonseparating tangent"):
            check(cert)

    def test_single_bad_pair_minor(self):
        cert = copy.deepcopy(self.baseline)
        cert["unordered_pair_certificates"][-1][3] *= -1
        with self.assertRaisesRegex(InvalidCertificate, "Invalid comparison minor"):
            check(cert)


if __name__ == "__main__":
    unittest.main()
