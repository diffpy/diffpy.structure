**Added:**

* <news item>

**Changed:**

* <news item>

**Deprecated:**

* <news item>

**Removed:**

* <news item>

**Fixed:**

* PDB files now have the standard deviations of positions in ``SIGATM`` records
  in angstrom instead of fractional coordinates. Reading them back gives the
  original ``Atom.sigxyz``, also for non-orthogonal cells.
  Files written by diffpy.structure 3.5.1 or earlier have fractional values in
  ``SIGATM``. They are read as angstrom, as before, so ``Atom.sigxyz`` is too
  small for these files.

**Security:**

* <news item>
