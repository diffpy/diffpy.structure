**Added:**

* Add ``get_origin_choice_2_space_group``, ``get_origin_choice_2_hall_symbol`` and ``has_two_origin_choices`` to ``diffpy.structure.spacegroups`` for the 24 space groups that have two origin choices.
* Warn when a CIF file uses a space group with two origin choices and does not say which origin it uses.

**Changed:**

* CIF files that list symmetry operations which do not match a tabulated space group setting are now expanded with the listed operations. The space group number and symbol in the file were used before.

**Deprecated:**

* <news item>

**Removed:**

* <news item>

**Fixed:**

* Expand CIF files in origin choice 2 correctly, when the origin is given by the listed symmetry operations, by the Hall symbol of origin choice 2, or by a ``:1``, ``:2``, ``S`` or ``Z`` qualifier of the Hermann-Mauguin symbol.

**Security:**

* <news item>
