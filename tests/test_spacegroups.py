#!/usr/bin/env python
##############################################################################
#
# diffpy.structure  Complex Modeling Initiative
#                   (c) 2019 Brookhaven Science Associates,
#                   Brookhaven National Laboratory.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Unit tests for diffpy.structure.spacegroups."""

import unittest

import numpy

from diffpy.structure.spacegroups import (
    FindSpaceGroup,
    GetSpaceGroup,
    SpaceGroupList,
    _hash_symop_list,
    _hashSymOpList,
    find_space_group,
    get_origin_choice_2_hall_symbol,
    get_origin_choice_2_space_group,
    get_space_group,
    has_two_origin_choices,
)

# ----------------------------------------------------------------------------


class TestRoutines(unittest.TestCase):

    def setUp(self):
        return

    def test_old_alt_name(self):
        "check GetSpaceGroup lookup from deprecated alt_name values"
        # alt_name values which do not map to short_name or pdb_name
        altnames_sgnos = (
            ("P M 3", 200),
            ("P N 3", 201),
            ("F M 3", 202),
            ("F D 3", 203),
            ("I M 3", 204),
            ("P A 3", 205),
            ("I A 3", 206),
            ("P M 3 M", 221),
            ("P N 3 N", 222),
            ("P M 3 N", 223),
            ("P N 3 M", 224),
            ("F M 3 M", 225),
            ("F M 3 C", 226),
            ("F D 3 M", 227),
            ("F D 3 C", 228),
            ("I M 3 M", 229),
            ("I A 3 D", 230),
        )
        for name, sgno in altnames_sgnos:
            self.assertIs(get_space_group(sgno), get_space_group(name))
        return

    def test_GetSpaceGroup(self):
        "check GetSpaceGroup function"
        from diffpy.structure.spacegroups import sg125

        self.assertRaises(ValueError, GetSpaceGroup, 0)
        self.assertRaises(ValueError, GetSpaceGroup, 300)
        self.assertRaises(ValueError, GetSpaceGroup, "300")
        self.assertIs(sg125, GetSpaceGroup(125))
        self.assertIs(sg125, GetSpaceGroup("125"))
        self.assertIs(sg125, GetSpaceGroup("P4/nbm"))
        self.assertIs(sg125, GetSpaceGroup("P 4/n 2/b 2/m"))
        # old alt_name
        self.assertIs(sg125, GetSpaceGroup("P 4/N B M"))
        # upper case pdb_name
        self.assertIs(sg125, GetSpaceGroup("P 4/N 2/B 2/M"))
        return

    def test_get_space_group(self):
        "check get_space_group function"
        from diffpy.structure.spacegroups import sg125

        self.assertRaises(ValueError, get_space_group, 0)
        self.assertRaises(ValueError, get_space_group, 300)
        self.assertRaises(ValueError, get_space_group, "300")
        self.assertIs(sg125, get_space_group(125))
        self.assertIs(sg125, get_space_group("125"))
        self.assertIs(sg125, get_space_group("P4/nbm"))
        self.assertIs(sg125, get_space_group("P 4/n 2/b 2/m"))
        # old alt_name
        self.assertIs(sg125, get_space_group("P 4/N B M"))
        # upper case pdb_name
        self.assertIs(sg125, get_space_group("P 4/N 2/B 2/M"))
        return

    def test_has_two_origin_choices(self):
        "check has_two_origin_choices function"
        two_origin_numbers = [number for number in range(1, 231) if has_two_origin_choices(number)]
        expected_numbers = [48, 50, 59, 68, 70, 85, 86, 88, 125, 126, 129, 130]
        expected_numbers += [133, 134, 137, 138, 141, 142, 201, 203, 222, 224, 227, 228]
        self.assertEqual(expected_numbers, two_origin_numbers)
        return

    def test_get_origin_choice_2_hall_symbol(self):
        "check get_origin_choice_2_hall_symbol function"
        self.assertEqual("-F 4vw 2vw 3", get_origin_choice_2_hall_symbol(227))
        self.assertEqual("-P 2ab 2a", get_origin_choice_2_hall_symbol(59))
        # space group with one origin choice
        self.assertRaises(ValueError, get_origin_choice_2_hall_symbol, 225)
        return

    def test_get_origin_choice_2_space_group(self):
        "check get_origin_choice_2_space_group function"
        fd3m_origin_2 = get_origin_choice_2_space_group(227)
        self.assertEqual(227, fd3m_origin_2.number)
        self.assertEqual("Fd-3m:2", fd3m_origin_2.short_name)
        self.assertEqual(192, len(fd3m_origin_2.symop_list))

        # the origin of origin choice 2 is a center of inversion, which
        # origin choice 1 has at 1/8, 1/8, 1/8
        def has_inversion_at_origin(spacegroup):
            return any(
                numpy.allclose(op.R, -numpy.identity(3)) and numpy.allclose(op.t, 0)
                for op in spacegroup.iter_symops()
            )

        for number in range(1, 231):
            if not has_two_origin_choices(number):
                continue
            with self.subTest(number=number):
                origin_choice_1 = get_space_group(number)
                origin_choice_2 = get_origin_choice_2_space_group(number)
                self.assertFalse(has_inversion_at_origin(origin_choice_1))
                self.assertTrue(has_inversion_at_origin(origin_choice_2))
                self.assertEqual(
                    len(origin_choice_1.symop_list), len({str(op) for op in origin_choice_2.symop_list})
                )
        # get_space_group still returns origin choice 1
        self.assertEqual("Fd-3m", get_space_group(227).short_name)
        # space group with one origin choice
        self.assertRaises(ValueError, get_origin_choice_2_space_group, 225)
        return

    def test_FindSpaceGroup(self):
        "check FindSpaceGroup function"
        sg123 = get_space_group(123)
        ops123 = list(sg123.iter_symops())
        self.assertRaises(ValueError, FindSpaceGroup, [])
        self.assertRaises(ValueError, FindSpaceGroup, 2 * ops123)
        self.assertIs(sg123, FindSpaceGroup(ops123))
        sg123r = FindSpaceGroup(ops123[::-1])
        self.assertIsNot(sg123, sg123r)
        self.assertIsNot(sg123.symop_list, sg123r.symop_list)
        self.assertEqual(ops123[::-1], sg123r.symop_list)
        self.assertEqual(_hash_symop_list(sg123.symop_list), _hash_symop_list(sg123r.symop_list))
        self.assertIs(sg123, FindSpaceGroup(ops123[::-1], shuffle=True))
        return

    def test_find_space_group(self):
        "check find_space_group function"
        sg123 = get_space_group(123)
        ops123 = list(sg123.iter_symops())
        self.assertRaises(ValueError, find_space_group, [])
        self.assertRaises(ValueError, find_space_group, 2 * ops123)
        self.assertIs(sg123, find_space_group(ops123))
        sg123r = find_space_group(ops123[::-1])
        self.assertIsNot(sg123, sg123r)
        self.assertIsNot(sg123.symop_list, sg123r.symop_list)
        self.assertEqual(ops123[::-1], sg123r.symop_list)
        self.assertEqual(_hash_symop_list(sg123.symop_list), _hash_symop_list(sg123r.symop_list))
        self.assertIs(sg123, find_space_group(ops123[::-1], shuffle=True))
        return

    def test__hashSymOpList(self):
        "verify _hashSymOpList is unique for each spacegroup"
        hset = set(_hashSymOpList(sg.symop_list) for sg in SpaceGroupList)
        self.assertEqual(len(SpaceGroupList), len(hset))
        return

    def test__hash_symop_list(self):
        "verify _hash_symop_list is unique for each spacegroup"
        hset = set(_hash_symop_list(sg.symop_list) for sg in SpaceGroupList)
        self.assertEqual(len(SpaceGroupList), len(hset))
        return

    def test_spacegroup_representation(self):
        """Verify SpaceGroup.__repr__()."""
        self.assertEqual(
            repr(get_space_group(1)),
            "SpaceGroup #1 (P1, Triclinic). Symmetry matrices: 1, point sym. matr.: 1",
        )
        self.assertEqual(
            repr(get_space_group(3)),
            "SpaceGroup #3 (P2, Monoclinic). Symmetry matrices: 2, point sym. matr.: 2",
        )
        self.assertEqual(
            repr(get_space_group(16)),
            ("SpaceGroup #16 (P222, Orthorhombic). Symmetry matrices: 4, point sym. " "matr.: 4"),
        )
        self.assertEqual(
            repr(get_space_group(75)),
            "SpaceGroup #75 (P4, Tetragonal). Symmetry matrices: 4, point sym. matr.: 4",
        )
        self.assertEqual(
            repr(get_space_group(143)),
            "SpaceGroup #143 (P3, Trigonal). Symmetry matrices: 3, point sym. matr.: 3",
        )
        self.assertEqual(
            repr(get_space_group(168)),
            "SpaceGroup #168 (P6, Hexagonal). Symmetry matrices: 6, point sym. matr.: 6",
        )
        self.assertEqual(
            repr(get_space_group(229)),
            ("SpaceGroup #229 (Im-3m, Cubic). Symmetry matrices: 96, point sym. " "matr.: 48"),
        )
        return


# End of class TestRoutines

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
