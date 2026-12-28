**Added:**

* Write ``SCALE1``, ``SCALE2`` and ``SCALE3`` records to PDB files of non-orthogonal cells, so that the orientation of the cell is unambiguous.
* Warn when a PDB file with a non-orthogonal cell has no ``SCALE`` records.

**Changed:**

* PDB files with a non-orthogonal cell and no ``SCALE`` records are now read in the standard PDB orientation. Files written by diffpy.structure 3.5.1 or earlier for such cells use a different orientation and are therefore read differently than before. To convert them, read them with the earlier version and save them in another format. diffpy.structure 3.5.1 and earlier also misread the ``ANISOU`` records of non-orthogonal cells, even if there are ``SCALE`` records.

**Deprecated:**

* <news item>

**Removed:**

* <news item>

**Fixed:**

* Read and write PDB coordinates of non-orthogonal cells in the standard PDB orientation, with a along x and b in the xy plane.
* Convert PDB ANISOU records between their Cartesian axes and the lattice system used by ``Atom.U``.
* Read PDB files of large cells whose ``SCALE`` records differ from ``CRYST1`` only by rounding.

**Security:**

* <news item>
