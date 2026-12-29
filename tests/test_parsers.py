#!/usr/bin/env python
##############################################################################
#
# diffpy.structure  by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas, Chris Farrow
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE_DANSE.txt for license information.
#
##############################################################################
"""Unit tests for structure.parsers module."""

import os
import re
import tempfile
import unittest
import warnings

import numpy
import pytest

from diffpy.structure import Atom, Lattice, Structure
from diffpy.structure.structureerrors import StructureFormatError

# ----------------------------------------------------------------------------


class TestP_xyz(unittest.TestCase):
    """Test Parser for xyz file format."""

    @pytest.fixture(autouse=True)
    def prepare_fixture(self, datafile):
        self.datafile = datafile

    def setUp(self):
        self.stru = Structure()
        self.format = "xyz"
        self.tmpnames = []
        return

    def tearDown(self):
        for f in self.tmpnames:
            os.remove(f)
        return

    def mktmpfile(self):
        with tempfile.NamedTemporaryFile(delete=False) as ftmp:
            self.tmpnames.append(ftmp.name)
        return self.tmpnames[-1]

    def test_read_xyz(self):
        """Check reading of normal xyz file."""
        stru = self.stru
        stru.read(self.datafile("bucky.xyz"), self.format)
        s_els = [a.element for a in stru]
        self.assertEqual(stru.title, "bucky-ball")
        self.assertEqual(s_els, 60 * ["C"])
        return

    def test_read_xyz_bad(self):
        """Check exceptions when reading invalid xyz file."""
        stru = self.stru
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("bucky-bad1.xyz"),
            self.format,
        )
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("bucky-bad2.xyz"),
            self.format,
        )
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("bucky-plain.xyz"),
            self.format,
        )
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("hexagon-raw.xy"),
            self.format,
        )
        return

    def test_writeStr_xyz(self):
        """Check string representation of normal xyz file."""
        stru = self.stru
        stru.title = "test of writeStr"
        stru.lattice = Lattice(1.0, 2.0, 3.0, 90.0, 90.0, 90.0)
        stru[:] = [Atom("H", [1.0, 1.0, 1.0]), Atom("Cl", [3.0, 2.0, 1.0])]
        s1 = stru.write_structure(self.format)
        s1 = re.sub("[ \t]+", " ", s1)
        s0 = "2\n%s\nH 1 2 3\nCl 3 4 3\n" % stru.title
        self.assertEqual(s1, s0)
        return

    def test_write_xyz(self):
        """Check writing of normal xyz file."""
        stru = self.stru
        stru.title = "test of writeStr"
        stru.lattice = Lattice(1.0, 2.0, 3.0, 90.0, 90.0, 90.0)
        stru[:] = [Atom("H", [1.0, 1.0, 1.0]), Atom("Cl", [3.0, 2.0, 1.0])]
        filename = self.mktmpfile()
        stru.write(filename, self.format)
        with open(filename) as fp:
            f_s = fp.read()
        f_s = re.sub("[ \t]+", " ", f_s)
        s_s = "2\n%s\nH 1 2 3\nCl 3 4 3\n" % stru.title
        self.assertEqual(f_s, s_s)
        return


# End of class TestP_xyz

# ----------------------------------------------------------------------------


class TestP_rawxyz(unittest.TestCase):
    """Test Parser for rawxyz file format."""

    @pytest.fixture(autouse=True)
    def prepare_fixture(self, datafile):
        self.datafile = datafile

    def setUp(self):
        self.stru = Structure()
        self.format = "rawxyz"
        return

    def test_read_plainxyz(self):
        """Check reading of a plain xyz file."""
        stru = self.stru
        stru.read(self.datafile("bucky-plain.xyz"), self.format)
        s_els = [a.element for a in stru]
        self.assertEqual(stru.title, "bucky-plain")
        self.assertEqual(s_els, 60 * ["C"])
        return

    def test_read_plainxyz_bad(self):
        """Check exceptions when reading invalid plain xyz file."""
        stru = self.stru
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("bucky-plain-bad.xyz"),
            self.format,
        )
        return

    def test_read_rawxyz(self):
        """Check reading of raw xyz file."""
        stru = self.stru
        stru.read(self.datafile("bucky-raw.xyz"), self.format)
        s_els = [a.element for a in stru]
        self.assertEqual(stru.title, "bucky-raw")
        self.assertEqual(s_els, 60 * [""])
        stru.read(self.datafile("hexagon-raw.xyz"), self.format)
        zs = [a.xyz[-1] for a in stru]
        self.assertEqual(zs, 6 * [0.0])
        return

    def test_read_rawxyz_bad(self):
        """Check exceptions when reading unsupported xy file."""
        stru = self.stru
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("hexagon-raw-bad.xyz"),
            self.format,
        )
        self.assertRaises(
            StructureFormatError,
            stru.read,
            self.datafile("hexagon-raw.xy"),
            self.format,
        )
        return

    def test_writeStr_rawxyz(self):
        """Check writing of normal xyz file."""
        stru = self.stru
        stru.title = "test of writeStr"
        stru.lattice = Lattice(1.0, 2.0, 3.0, 90.0, 90.0, 90.0)
        # plain version
        stru[:] = [Atom("H", [1.0, 1.0, 1.0])]
        s1 = stru.write_structure(self.format)
        s1 = re.sub("[ \t]+", " ", s1)
        s0 = "H 1 2 3\n"
        # brutal raw version
        stru[0].element = ""
        s1 = stru.write_structure(self.format)
        s0 = "1 2 3\n"
        self.assertEqual(s1, s0)
        return


# End of class TestP_rawxyz

# ----------------------------------------------------------------------------


class TestP_pdb(unittest.TestCase):
    """Test Parser for PDB file format."""

    @pytest.fixture(autouse=True)
    def prepare_fixture(self, datafile):
        self.datafile = datafile

    def setUp(self):
        self.stru = Structure()
        self.format = "pdb"
        self.places = 3

    def test_read_pdb_arginine(self):
        """Check reading of arginine PDB file."""
        stru = self.stru
        stru.read(self.datafile("arginine.pdb"), self.format)
        f_els = [
            "N",
            "C",
            "C",
            "O",
            "C",
            "C",
            "C",
            "N",
            "C",
            "N",
            "N",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "H",
            "O",
            "H",
        ]
        s_els = [a.element for a in stru]
        self.assertEqual(s_els, f_els)
        s_lat = [
            stru.lattice.a,
            stru.lattice.b,
            stru.lattice.c,
            stru.lattice.alpha,
            stru.lattice.beta,
            stru.lattice.gamma,
        ]
        f_lat = [1.0, 1.0, 1.0, 90.0, 90.0, 90.0]
        self.assertEqual(s_lat, f_lat)
        a0 = stru[0]
        self.assertTrue(numpy.allclose(a0.xyz, [0.735, 2.219, 1.389]))

    def test_rwStr_pdb_adjacent_coordinates(self):
        """Check adjacent fixed-width ATOM and HETATM coordinates."""
        coordinates = [
            # C1: negative y that fills its field up to x, expect (1, -100, 2)
            (1, -100, 2),
            # C2: negative z that fills its field up to y, expect (1, 2, -100)
            (1, 2, -100),
            # C3: full-width negative x, y and z, expect all three values
            (-999.999, -999.999, -999.999),
            # C4: full-width positive x, y and z, expect all three values
            (9999.999, 9999.999, 9999.999),
        ]
        for xyz in coordinates:
            self.stru.add_new_atom("Ni", xyz=xyz)
        s = self.stru.write_structure(self.format)
        # Each case is read back from both ATOM and HETATM records,
        # expect the same coordinates from either record type
        for record in ("ATOM", "HETATM"):
            with self.subTest(record=record):
                stru = Structure()
                stru.read_structure(s.replace("ATOM  ", "%-6s" % record), self.format)
                self.assertTrue(numpy.allclose(stru.xyz_cartn, coordinates, atol=5e-4, rtol=0))

    def test_read_pdb_non_orthogonal(self):
        """Check reading of PDB coordinates in non-orthogonal cells."""
        cases = [
            # C1: hexagonal cell, atom in the ac plane, expect y = 0
            ((4.76, 4.76, 12.99, 90, 90, 120), (1.457, 0.0, 3.248), (0.306, 0, 0.25)),
            # C2: triclinic cell, expect the coordinates calculated with gemmi
            ((7.1, 8.2, 9.3, 75, 98, 110), (-0.239, 2.168, 2.691), (0.1, 0.2, 0.3)),
        ]
        for cell, xyz_cartn, xyz in cases:
            with self.subTest(cell=cell):
                lines = [
                    "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1" % cell,
                    "ATOM      1  O   UNK A   1    %8.3f%8.3f%8.3f  1.00 20.00           O" % xyz_cartn,
                ]
                stru = Structure()
                stru.read_structure("\n".join(lines), self.format)
                self.assertTrue(numpy.allclose(stru[0].xyz, xyz, atol=2e-4, rtol=0))
                self.assertTrue(numpy.allclose(stru[0].xyz_cartn, xyz_cartn, atol=1e-8, rtol=0))
                self.assertEqual(stru.lattice.cell_parms(), cell)

    def test_read_pdb_anisou_non_orthogonal(self):
        """Check conversion of ANISOU to the lattice system."""
        lines = [
            "CRYST1    7.100    8.200    9.300  75.00  98.00 110.00 P 1",
            "ATOM      1  O   UNK A   1      -0.239   2.168   2.691  1.00 20.00           O",
            "ANISOU    1  O   UNK A   1      100    200    300     40    -30     20       O",
        ]
        self.stru.read_structure("\n".join(lines), self.format)
        # expected values were calculated with gemmi
        expected = [
            [0.01355364, 0.010519, -0.00045759],
            [0.010519, 0.01963098, -0.00486171],
            [-0.00045759, -0.00486171, 0.03],
        ]
        self.assertTrue(numpy.allclose(self.stru[0].U, expected, atol=1e-7, rtol=0))

    def test_rwStr_pdb_non_orthogonal(self):
        """Check writing of PDB coordinates and ANISOU in a hexagonal
        cell."""
        stru = Structure(lattice=Lattice(4.76, 4.76, 12.99, 90, 90, 120))
        U = numpy.array([[0.01, 0.005, 0], [0.005, 0.01, 0], [0, 0, 0.03]])
        stru.add_new_atom("Al", xyz=[0, 0, 0.352], U=U)
        stru.add_new_atom("O", xyz=[0.306, 0, 0.25], Uisoequiv=0.02)
        s = stru.write_structure(self.format)
        records = [line for line in s.split("\n") if line.startswith(("ATOM", "ANISOU"))]
        # C1: anisotropic atom, expect ATOM and ANISOU with Cartesian U11 = U22, U12 = 0
        # C2: isotropic atom, expect only ATOM, with the a vector along x
        self.assertEqual([line.split()[0] for line in records], ["ATOM", "ANISOU", "ATOM"])
        self.assertEqual([int(w) for w in records[1][28:70].split()], [100, 100, 300, 0, 0, 0])
        self.assertEqual([float(w) for w in records[2][30:54].split()], [1.457, 0.0, 3.248])
        # C3: the output read back, expect the original structure
        stru2 = Structure()
        stru2.read_structure(s, self.format)
        self.assertTrue(numpy.allclose(stru2.xyz, stru.xyz, atol=2e-4, rtol=0))
        self.assertTrue(numpy.allclose(stru2.U, stru.U, atol=1e-4, rtol=0))

    def test_read_pdb_scale_anisou(self):
        """Check reading of ANISOU in the orientation defined by
        SCALE."""
        # the triclinic cell from test_read_pdb_anisou_non_orthogonal
        cryst1 = "CRYST1    7.100    8.200    9.300  75.00  98.00 110.00 P 1"
        # C1: SCALE for the default PDB orientation
        # C2: SCALE, coordinates and ANISOU rotated by 90 degrees about z,
        #     expect the same fractional coordinates and the same U
        cases = [
            [
                "SCALE1      0.140845  0.051263  0.008377        0.00000",
                "SCALE2      0.000000  0.129778 -0.030247        0.00000",
                "SCALE3      0.000000  0.000000  0.111494        0.00000",
                "ATOM      1  O   UNK A   1      -0.239   2.168   2.691  1.00 20.00           O",
                "ANISOU    1  O   UNK A   1      100    200    300     40    -30     20       O",
            ],
            [
                "SCALE1     -0.051263  0.140845  0.008377        0.00000",
                "SCALE2     -0.129778  0.000000 -0.030247        0.00000",
                "SCALE3      0.000000  0.000000  0.111494        0.00000",
                "ATOM      1  O   UNK A   1      -2.168  -0.239   2.691  1.00 20.00           O",
                "ANISOU    1  O   UNK A   1      200    100    300    -40    -20    -30       O",
            ],
        ]
        expected = [
            [0.01355364, 0.010519, -0.00045759],
            [0.010519, 0.01963098, -0.00486171],
            [-0.00045759, -0.00486171, 0.03],
        ]
        for lines in cases:
            with self.subTest(scale1=lines[0]):
                stru = Structure()
                stru.read_structure("\n".join([cryst1] + lines), self.format)
                self.assertTrue(numpy.allclose(stru[0].xyz, [0.1, 0.2, 0.3], atol=2e-4, rtol=0))
                self.assertTrue(numpy.allclose(stru[0].U, expected, atol=1e-6, rtol=0))

    def test_read_pdb_warning(self):
        """Check the warning about a missing SCALE."""
        atom = "ATOM      1  O   UNK A   1       1.457   0.000   3.248  1.00 20.00           O"
        hexagonal = "CRYST1    4.760    4.760   12.990  90.00  90.00 120.00 P 1"
        orthorhombic = "CRYST1    4.760    5.760   12.990  90.00  90.00  90.00 P 1"
        # C1: non-orthogonal cell without SCALE, expect a warning
        with pytest.warns(UserWarning, match="no SCALE records"):
            Structure().read_structure("\n".join([hexagonal, atom]), self.format)
        # C2: orthogonal cell without SCALE, expect no warning
        # C3: non-orthogonal cell with SCALE as written by diffpy.structure, expect no warning
        stru = Structure(lattice=Lattice(4.76, 4.76, 12.99, 90, 90, 120))
        stru.add_new_atom("O", xyz=[0.306, 0, 0.25])
        for s in ("\n".join([orthorhombic, atom]), stru.write_structure(self.format)):
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                Structure().read_structure(s, self.format)

    def test_write_pdb_scale(self):
        """Check writing of SCALE records and reading them back."""
        cases = [
            # C1: hexagonal cell, expect 1/a, 1/(a sqrt(3)), 1/(b sin(gamma)) and 1/c
            (
                (4.76, 4.76, 12.99, 90, 90, 120),
                [[0.210084, 0.121292, 0], [0, 0.242584, 0], [0, 0, 0.076982]],
            ),
            # C2: large cell where the digits of SCALE do not give the exact cell parameters,
            #     expect that the cell parameters are read from CRYST1
            (
                (333.4, 410.7, 512.9, 90, 100, 90),
                [[0.002999, 0, 0.000529], [0, 0.002435, 0], [0, 0, 0.00198]],
            ),
            # C3: orthogonal cell, expect no SCALE records
            ((333.4, 410.7, 512.9, 90, 90, 90), []),
        ]
        for cell, scale in cases:
            with self.subTest(cell=cell):
                stru = Structure(lattice=Lattice(*cell))
                stru.add_new_atom("O", xyz=[0.1, 0.2, 0.3])
                s = stru.write_structure(self.format)
                lines = [line for line in s.split("\n") if line.startswith("SCALE")]
                self.assertEqual([line[:6] for line in lines], ["SCALE1", "SCALE2", "SCALE3"][: len(scale)])
                self.assertEqual([len(line) for line in lines], [80] * len(scale))
                self.assertEqual([[float(w) for w in line[10:40].split()] for line in lines], scale)
                self.assertEqual([float(line[45:55]) for line in lines], [0] * len(scale))
                stru2 = Structure()
                stru2.read_structure(s, self.format)
                self.assertTrue(numpy.allclose(stru2.lattice.cell_parms(), cell, atol=1e-8, rtol=0))
                self.assertTrue(numpy.allclose(stru2.xyz, stru.xyz, atol=2e-4, rtol=0))

    def test_write_pdb_baserot(self):
        """Check writing from a lattice with a custom baserot."""
        cell = (7.1, 8.2, 9.3, 75, 98, 110)
        # rotation by 90 degrees about x followed by 30 degrees about z
        c, s = numpy.sqrt(0.75), 0.5
        baserot = numpy.dot([[1, 0, 0], [0, 0, 1], [0, -1, 0]], [[c, s, 0], [-s, c, 0], [0, 0, 1]])
        U = [[0.01, 0.002, 0.001], [0.002, 0.02, -0.003], [0.001, -0.003, 0.03]]
        outputs = []
        for lattice in (Lattice(*cell), Lattice(*cell, baserot=baserot)):
            stru = Structure(lattice=lattice)
            stru.add_new_atom("O", xyz=[0.1, 0.2, 0.3], U=U)
            outputs.append(stru.write_structure(self.format))
        # C1: expect the same file, in the default PDB orientation, for any baserot
        self.assertEqual(outputs[0], outputs[1])
        atom = [line for line in outputs[1].split("\n") if line.startswith("ATOM")][0]
        self.assertEqual([float(w) for w in atom[30:54].split()], [-0.239, 2.168, 2.691])
        # C2: the output read back, expect the original structure
        stru2 = Structure()
        stru2.read_structure(outputs[1], self.format)
        self.assertTrue(numpy.allclose(stru2[0].xyz, [0.1, 0.2, 0.3], atol=2e-4, rtol=0))
        self.assertTrue(numpy.allclose(stru2[0].U, U, atol=1e-4, rtol=0))

    def test_rwStr_pdb_sigatm(self):
        """Check that SIGATM has Cartesian standard deviations."""
        sigxyz = [0.001, 0.002, 0.003]
        cases = [
            # C1: orthogonal cell, expect the fractional values times a, b and c
            ((10, 20, 30, 90, 90, 90), [0.01, 0.04, 0.09]),
            # C2: hexagonal cell, expect that the errors along a and b add in quadrature
            ((4, 4, 6, 90, 90, 120), [0.006, 0.007, 0.018]),
        ]
        for cell, expected in cases:
            with self.subTest(cell=cell):
                stru = Structure(lattice=Lattice(*cell))
                stru.add_new_atom("O", xyz=[0.1, 0.2, 0.3])
                stru[0].sigxyz = numpy.array(sigxyz)
                s = stru.write_structure(self.format)
                line = [line for line in s.split("\n") if line.startswith("SIGATM")][0]
                self.assertEqual([float(w) for w in line[30:54].split()], expected)
                stru2 = Structure()
                stru2.read_structure(s, self.format)
                # SIGATM has 3 decimals
                self.assertTrue(numpy.allclose(stru2[0].sigxyz, sigxyz, atol=2e-4, rtol=0))

    def test_rwStr_pdb_CdSe(self):
        """Check conversion to PDB file format."""
        stru = self.stru
        stru.read(self.datafile("CdSe_bulk.stru"), "pdffit")
        s = stru.write_structure(self.format)
        # all lines should be 80 characters long
        linelens = [len(line) for line in s.split("\n") if line != ""]
        self.assertEqual(linelens, len(linelens) * [80])
        # now clean and re-read structure
        stru = Structure()
        stru.read_structure(s, self.format)
        s_els = [a.element for a in stru]
        f_els = ["Cd", "Cd", "Se", "Se"]
        self.assertEqual(s_els, f_els)
        s_lat = [
            stru.lattice.a,
            stru.lattice.b,
            stru.lattice.c,
            stru.lattice.alpha,
            stru.lattice.beta,
            stru.lattice.gamma,
        ]
        f_lat = [4.235204, 4.235204, 6.906027, 90.0, 90.0, 120.0]
        self.assertTrue(numpy.allclose(s_lat, f_lat, atol=5e-4))
        a0 = stru[0]
        s_Uii = [a0.U[i, i] for i in range(3)]
        f_Uii = [0.01303035, 0.01303035, 0.01401959]
        self.assertTrue(numpy.allclose(s_Uii, f_Uii, atol=5e-4))
        s_sigUii = [a0.sigU[i, i] for i in range(3)]
        f_sigUii = [0.00011127, 0.00011127, 0.00019575]
        self.assertTrue(numpy.allclose(s_sigUii, f_sigUii, atol=5e-4))
        s_title = stru.title
        f_title = "Cell structure file of CdSe #186"
        self.assertEqual(s_title, f_title)


# End of class TestP_pdb

# ----------------------------------------------------------------------------


class TestP_xcfg(unittest.TestCase):
    """Test Parser for XCFG file format."""

    @pytest.fixture(autouse=True)
    def prepare_fixture(self, datafile):
        self.datafile = datafile

    def setUp(self):
        self.stru = Structure()
        self.format = "xcfg"
        self.places = 6

    def test_read_xcfg(self):
        """Check reading of BubbleRaft XCFG file."""
        stru = self.stru
        stru.read(self.datafile("BubbleRaftShort.xcfg"), self.format)
        f_els = 500 * ["Ar"]
        s_els = [a.element for a in stru]
        self.assertEqual(s_els, f_els)
        self.assertAlmostEqual(stru.distance(82, 357), 47.5627, 3)
        s_lat = [
            stru.lattice.a,
            stru.lattice.b,
            stru.lattice.c,
            stru.lattice.alpha,
            stru.lattice.beta,
            stru.lattice.gamma,
        ]
        f_lat = [127.5, 119.5, 3.0, 90.0, 90.0, 90.0]
        self.assertTrue(numpy.allclose(s_lat, f_lat))
        return

    def test_rwStr_xcfg_CdSe(self):
        """Check conversion to XCFG file format."""
        stru = self.stru
        stru.read(self.datafile("CdSe_bulk.stru"), "pdffit")
        s = stru.write_structure(self.format)
        stru = Structure()
        stru.read_structure(s, self.format)
        s_els = [a.element for a in stru]
        f_els = ["Cd", "Cd", "Se", "Se"]
        self.assertEqual(s_els, f_els)
        s_lat = [
            stru.lattice.a,
            stru.lattice.b,
            stru.lattice.c,
            stru.lattice.alpha,
            stru.lattice.beta,
            stru.lattice.gamma,
        ]
        f_lat = [4.235204, 4.235204, 6.906027, 90.0, 90.0, 120.0]
        self.assertTrue(numpy.allclose(s_lat, f_lat))
        a0 = stru[0]
        s_Uii = [a0.U[i, i] for i in range(3)]
        f_Uii = [0.01303035, 0.01303035, 0.01401959]
        self.assertTrue(numpy.allclose(s_Uii, f_Uii))


# End of class TestP_xcfg

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
