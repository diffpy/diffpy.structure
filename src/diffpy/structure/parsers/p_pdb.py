#!/usr/bin/env python
##############################################################################
#
# diffpy.structure  by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2008 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE_DANSE.txt for license information.
#
##############################################################################
"""Basic parser for PDB structure format.

Note
----
References:
    https://www.wwpdb.org/documentation/file-format-content/format23/v2.3.html
    https://www.wwpdb.org/documentation/file-format-content/format30/index.html
"""

import sys
import warnings

import numpy
from numpy import pi

from diffpy.structure import Lattice, Structure
from diffpy.structure.parsers import StructureParser
from diffpy.structure.structureerrors import StructureFormatError
from diffpy.utils._deprecator import build_deprecation_message, deprecated

base = "diffpy.structure.P_pdb"
removal_version = "4.0.0"
parseLines_deprecation_msg = build_deprecation_message(
    base,
    "parseLines",
    "parse_lines",
    removal_version,
)
toLines_deprecation_msg = build_deprecation_message(
    base,
    "toLines",
    "to_lines",
    removal_version,
)
titleLines_deprecation_msg = build_deprecation_message(
    base,
    "titleLines",
    "title_lines",
    removal_version,
)
cryst1Lines_deprecation_msg = build_deprecation_message(
    base,
    "cryst1Lines",
    "cryst1_lines",
    removal_version,
)
atomLines_deprecation_msg = build_deprecation_message(
    base,
    "atomLines",
    "atom_lines",
    removal_version,
)


class P_pdb(StructureParser):
    """Simple parser for PDB format.

    The parser understands following PDB records: `TITLE, CRYST1, SCALE1,
    SCALE2, SCALE3, ATOM, SIGATM, ANISOU, SIGUIJ, TER, HETATM, END`.

    Attributes
    ----------
    format : str
        The format name, default "pdb".
    orderOfRecords : list
        The ordered list of PDB record labels.
    validRecords : dict
        The set of valid PDB record labels.
    """

    # Static data members
    orderOfRecords = [
        "HEADER",
        "OBSLTE",
        "TITLE",
        "CAVEAT",
        "COMPND",
        "SOURCE",
        "KEYWDS",
        "EXPDTA",
        "AUTHOR",
        "REVDAT",
        "SPRSDE",
        "JRNL",
        "REMARK",
        "REMARK",
        "REMARK",
        "REMARK",
        "DBREF",
        "SEQADV",
        "SEQRES",
        "MODRES",
        "HET",
        "HETNAM",
        "HETSYN",
        "FORMUL",
        "HELIX",
        "SHEET",
        "TURN",
        "SSBOND",
        "LINK",
        "HYDBND",
        "SLTBRG",
        "CISPEP",
        "SITE",
        "CRYST1",
        "ORIGX1",
        "ORIGX2",
        "ORIGX3",
        "SCALE1",
        "SCALE2",
        "SCALE3",
        "MTRIX1",
        "MTRIX2",
        "MTRIX3",
        "TVECT",
        "MODEL",
        "ATOM",
        "SIGATM",
        "ANISOU",
        "SIGUIJ",
        "TER",
        "HETATM",
        "ENDMDL",
        "CONECT",
        "MASTER",
        "END",
    ]

    validRecords = dict.fromkeys(orderOfRecords)

    def __init__(self):
        StructureParser.__init__(self)
        self.format = "pdb"
        return

    @deprecated(parseLines_deprecation_msg)
    def parseLines(self, lines):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.structure.P_pdb.parse_lines instead.
        """
        return self.parse_lines(lines)

    def parse_lines(self, lines):
        """Parse list of lines in PDB format.

        Parameters
        ----------
        lines : list of str
            List of lines in PDB format.

        Returns
        -------
        Structure
            Parsed structure instance.

        Raises
        ------
        StructureFormatError
            Invalid PDB record.
        """
        try:
            stru = Structure()
            scaleU = numpy.zeros(3, dtype=float)
            has_scale = False
            p_nl = 0
            for line in lines:
                p_nl += 1
                # skip blank lines
                if not line.strip():
                    continue
                # make sure line has 80 characters
                if len(line) < 80:
                    line = "%-80s" % line
                words = line.split()
                record = words[0]
                if record == "TITLE":
                    continuation = line[8:10]
                    if continuation.strip():
                        stru.title += line[10:].rstrip()
                    else:
                        stru.title = line[10:].rstrip()
                elif record == "CRYST1":
                    a = float(line[7:15])
                    b = float(line[15:24])
                    c = float(line[24:33])
                    alpha = float(line[33:40])
                    beta = float(line[40:47])
                    gamma = float(line[47:54])
                    stru.lattice.set_latt_parms(a, b, c, alpha, beta, gamma)
                    # orientation to be used unless there are SCALE records
                    baserot = numpy.linalg.solve(stru.lattice.stdbase, _get_pdb_base(stru.lattice))
                    stru.lattice.set_latt_parms(baserot=baserot)
                elif record == "SCALE1":
                    sc = numpy.zeros((3, 3), dtype=float)
                    sc[0, :] = [float(x) for x in line[10:40].split()]
                    scaleU[0] = float(line[45:55])
                elif record == "SCALE2":
                    sc[1, :] = [float(x) for x in line[10:40].split()]
                    scaleU[1] = float(line[45:55])
                elif record == "SCALE3":
                    sc[2, :] = [float(x) for x in line[10:40].split()]
                    scaleU[2] = float(line[45:55])
                    has_scale = True
                    # keep the CRYST1 lattice if SCALE only repeats its default
                    # orientation, because SCALE is less precise for large cells
                    if not numpy.allclose(sc, stru.lattice.recbase.T, atol=1e-6, rtol=0):
                        base = numpy.transpose(numpy.linalg.inv(sc))
                        abcABGcryst = numpy.array(stru.lattice.cell_parms())
                        stru.lattice.set_new_latt_base_vec(base)
                        abcABGscale = numpy.array(stru.lattice.cell_parms())
                        reldiff = numpy.fabs(1.0 - abcABGscale / abcABGcryst)
                        if not numpy.all(reldiff < 1.0e-4):
                            emsg = "%d: " % p_nl + "SCALE and CRYST1 are not consistent."
                            raise StructureFormatError(emsg)
                    if numpy.any(scaleU != 0.0):
                        emsg = "Origin offset not yet implemented."
                        raise NotImplementedError(emsg)
                elif record in ("ATOM", "HETATM"):
                    name = line[12:16].strip()
                    rc = [float(line[i : i + 8]) for i in range(30, 54, 8)]
                    try:
                        occupancy = float(line[54:60])
                    except ValueError:
                        occupancy = 1.0
                    try:
                        B = float(line[60:66])
                        uiso = B / (8 * pi**2)
                    except ValueError:
                        uiso = 0.0
                    element = line[76:78].strip()
                    if element == "":
                        # get element from the first 2 characters of name
                        element = line[12:14].strip()
                        element = element[0].upper() + element[1:].lower()
                    stru.add_new_atom(element, occupancy=occupancy, label=name)
                    last_atom = stru.get_last_atom()
                    last_atom.xyz_cartn = rc
                    last_atom.Uisoequiv = uiso
                elif record == "SIGATM":
                    sigrc = [float(x) for x in line[30:54].split()]
                    sigxyz = _get_fractional_sigmas(sigrc, stru.lattice)
                    try:
                        sigo = float(line[54:60])
                    except ValueError:
                        sigo = 0.0
                    try:
                        sigB = float(line[60:66])
                        sigU = numpy.identity(3) * sigB / (8 * pi**2)
                    except ValueError:
                        sigU = numpy.zeros((3, 3), dtype=float)
                    last_atom.sigxyz = sigxyz
                    last_atom.sigo = sigo
                    last_atom.sigU = sigU
                elif record == "ANISOU":
                    last_atom.anisotropy = True
                    Uij = [float(x) * 1.0e-4 for x in line[28:70].split()]
                    U11, U22, U33, U12, U13, U23 = Uij
                    Ucartn = numpy.array([[U11, U12, U13], [U12, U22, U23], [U13, U23, U33]])
                    # ANISOU is in the same Cartesian system as the coordinates
                    rnb = stru.lattice.recnormbase
                    last_atom.U = numpy.dot(rnb.T, numpy.dot(Ucartn, rnb))
                elif record == "SIGUIJ":
                    sigUij = [float(x) * 1.0e-4 for x in line[28:70].split()]
                    for i in range(3):
                        last_atom.sigU[i, i] = sigUij[i]
                    last_atom.sigU[0, 1] = last_atom.sigU[1, 0] = sigUij[3]
                    last_atom.sigU[0, 2] = last_atom.sigU[2, 0] = sigUij[4]
                    last_atom.sigU[1, 2] = last_atom.sigU[2, 1] = sigUij[5]
                elif record in P_pdb.validRecords:
                    pass
                else:
                    emsg = "%d: invalid record name '%r'" % (p_nl, record)
                    raise StructureFormatError(emsg)
        except (ValueError, IndexError):
            emsg = "%d: invalid PDB record" % p_nl
            exc_type, exc_value, exc_traceback = sys.exc_info()
            e = StructureFormatError(emsg)
            raise e.with_traceback(exc_traceback)
        if len(stru) and not has_scale and not _has_default_pdb_orientation(stru.lattice):
            warnings.warn(
                "The PDB data have a non-orthogonal cell, but no SCALE records. "
                "The coordinates are read in the default PDB orientation, with a "
                "along x and b in the xy plane. They are wrong if the file was "
                "written by diffpy.structure 3.5.1 or earlier.  In that case read "
                "the file with that version, save it in another format and write "
                "it again with the current version of diffpy.structure.",
                stacklevel=2,
            )
        return stru

    @deprecated(titleLines_deprecation_msg)
    def titleLines(self, stru):
        """Build lines corresponding to `TITLE` record."""
        return self.title_lines(stru)

    def title_lines(self, stru):
        """Build lines corresponding to `TITLE` record."""
        lines = []
        title = stru.title
        while title != "":
            stop = len(title)
            # maximum length of title record is 60
            if stop > 60:
                stop = title.rfind(" ", 10, 60)
                if stop < 0:
                    stop = 60
            if len(lines) == 0:
                continuation = "  "
            else:
                continuation = "%2i" % (len(lines) + 1)
            lines.append("%-80s" % ("TITLE   " + continuation + title[0:stop]))
            title = title[stop:]
        return lines

    @deprecated(cryst1Lines_deprecation_msg)
    def cryst1Lines(self, stru):
        """Build lines corresponding to `CRYST1` record."""
        return self.cryst1_lines(stru)

    def cryst1_lines(self, stru):
        """Build lines corresponding to `CRYST1` record."""
        lines = []
        latpar = (
            stru.lattice.a,
            stru.lattice.b,
            stru.lattice.c,
            stru.lattice.alpha,
            stru.lattice.beta,
            stru.lattice.gamma,
        )
        if latpar != (1.0, 1.0, 1.0, 90.0, 90.0, 90.0):
            line = "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f" % latpar
            lines.append("%-80s" % line)
        return lines

    def scale_lines(self, stru):
        """Build lines corresponding to `SCALE1`, `SCALE2` and `SCALE3`
        records.

        The records define the orientation of the cell that is used for the
        coordinates in `ATOM` and `ANISOU` records.

        Parameters
        ----------
        stru : Structure
            Structure to be converted.

        Returns
        -------
        list of str
            The three `SCALE` lines or an empty list if there is no
            `CRYST1` record or if the cell is orthogonal.
        """
        lines = []
        cryst1 = self.cryst1_lines(stru)
        if cryst1:
            # use the rounded cell so that SCALE is consistent with CRYST1
            fields = [cryst1[0][i:j] for i, j in ((6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54))]
            lattice = Lattice(*[float(x) for x in fields])
            # orthogonal cells have the same orientation without SCALE
            if lattice.alpha == lattice.beta == lattice.gamma == 90:
                return lines
            scale = numpy.linalg.inv(_get_pdb_base(lattice)).T
            # adding zero turns negative zeros to positive
            for i, row in enumerate(numpy.around(scale, 6) + 0.0):
                line = "SCALE%i    %10.6f%10.6f%10.6f     %10.5f" % (i + 1, *row, 0.0)
                lines.append("%-80s" % line)
        return lines

    @deprecated(atomLines_deprecation_msg)
    def atomLines(self, stru, idx):
        """Build `ATOM` records and possibly `SIGATM`, `ANISOU` or
        `SIGUIJ` records for `structure` stru `atom` number aidx."""
        return self.atom_lines(stru, idx)

    def atom_lines(self, stru, idx):
        """Build `ATOM` records and possibly `SIGATM`, `ANISOU` or
        `SIGUIJ` records for `structure` stru `atom` number aidx."""
        lines = []
        a = stru[idx]
        ad = a.__dict__
        pdbbase = _get_pdb_base(stru.lattice)
        rc = numpy.dot(a.xyz, pdbbase)
        B = a.Bisoequiv
        atomline = (
            "ATOM  "  # 1-6
            + "%(serial)5i "  # 7-11, 12
            + "%(name)-4s"  # 13-16
            + "%(altLoc)c"  # 17
            + "%(resName)-3s "  # 18-20, 21
            + "%(chainID)c"  # 22
            + "%(resSeq)4i"  # 23-26
            + "%(iCode)c   "  # 27, 28-30
            + "%(x)8.3f%(y)8.3f%(z)8.3f"  # 31-54
            + "%(occupancy)6.2f"  # 55-60
            + "%(tempFactor)6.2f      "  # 61-66, 67-72
            + "%(segID)-4s"  # 73-76
            + "%(element)2s"  # 77-78
            + "%(charge)-2s"  # 79-80
        ) % {
            "serial": idx + 1,
            "name": a.label or a.element,
            "altLoc": " ",
            "resName": "",
            "chainID": " ",
            "resSeq": 1,
            "iCode": " ",
            "x": rc[0],
            "y": rc[1],
            "z": rc[2],
            "occupancy": a.occupancy,
            "tempFactor": B,
            "segID": "",
            "element": a.element,
            "charge": "",
        }
        lines.append(atomline)
        if stru.lattice.isanisotropic(a.U):
            lat = stru.lattice
            normbase = pdbbase * [[lat.ar], [lat.br], [lat.cr]]
            Ucartn = numpy.dot(normbase.T, numpy.dot(a.U, normbase))
            mid = " %7i%7i%7i%7i%7i%7i  " % tuple(
                numpy.around(
                    1e4
                    * numpy.array(
                        [
                            Ucartn[0, 0],
                            Ucartn[1, 1],
                            Ucartn[2, 2],
                            Ucartn[0, 1],
                            Ucartn[0, 2],
                            Ucartn[1, 2],
                        ]
                    )
                )
            )
            line = "ANISOU" + atomline[6:27] + mid + atomline[72:80]
            lines.append(line)
        # default values of standard deviations
        d_sigxyz = numpy.zeros(3, dtype=float)
        d_sigo = 0.0
        d_sigU = numpy.zeros((3, 3), dtype=float)
        # SIGATM has Cartesian standard deviations, but sigxyz is fractional.
        # Variances of independent coordinates add up.
        sigxyz = numpy.sqrt(numpy.dot(numpy.square(ad.get("sigxyz", d_sigxyz)), pdbbase**2))
        sigo = [ad.get("sigo", d_sigo)]
        sigU = ad.get("sigU", d_sigU)
        sigB = [8 * pi**2 * numpy.average([sigU[i, i] for i in range(3)])]
        sigmas = numpy.concatenate((sigxyz, sigo, sigB))
        # no need to print sigmas if they all round to zero
        hassigmas = numpy.any(numpy.fabs(sigmas) >= numpy.array(3 * [5e-4] + 2 * [5e-3])) or numpy.any(
            numpy.fabs(sigU) > 5.0e-5
        )
        if hassigmas:
            mid = "   %8.3f%8.3f%8.3f%6.2f%6.2f      " % tuple(sigmas)
            line = "SIGATM" + atomline[6:27] + mid + atomline[72:80]
            lines.append(line)
            # do we need SIGUIJ record?
            if not numpy.all(sigU == sigU[0, 0] * numpy.identity(3)):
                mid = " %7i%7i%7i%7i%7i%7i  " % tuple(
                    numpy.around(
                        1e4
                        * numpy.array(
                            [
                                sigU[0, 0],
                                sigU[1, 1],
                                sigU[2, 2],
                                sigU[0, 1],
                                sigU[0, 2],
                                sigU[1, 2],
                            ]
                        )
                    )
                )
                line = "SIGUIJ" + atomline[6:27] + mid + atomline[72:80]
                lines.append(line)
        return lines

    @deprecated(toLines_deprecation_msg)
    def toLines(self, stru):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.structure.P_pdb.to_lines instead.
        """
        return self.to_lines(stru)

    def to_lines(self, stru):
        """Convert `Structure` stru to a list of lines in PDB format.

        Parameters
        ----------
        stru : Structure
            Structure to be converted.

        Returns
        -------
        list of str
            List of lines in PDB format.
        """
        lines = []
        lines.extend(self.title_lines(stru))
        lines.extend(self.cryst1_lines(stru))
        lines.extend(self.scale_lines(stru))
        for idx in range(len(stru)):
            lines.extend(self.atom_lines(stru, idx))
        line = (
            "TER   "  # 1-6
            + "%(serial)5i      "  # 7-11, 12-17
            + "%(resName)-3s "  # 18-20, 21
            + "%(chainID)c"  # 22
            + "%(resSeq)4i"  # 23-26
            + "%(iCode)c"  # 27
            + "%(blank)53s"  # 28-80
        ) % {
            "serial": len(stru) + 1,
            "resName": "",
            "chainID": " ",
            "resSeq": 1,
            "iCode": " ",
            "blank": " ",
        }
        lines.append(line)
        lines.append("%-80s" % "END")
        return lines


# End of class P_pdb

# Routines -------------------------------------------------------------------

parsers_base = "diffpy.structure"
getParser_deprecation_msg = build_deprecation_message(
    parsers_base,
    "getParser",
    "get_parser",
    removal_version,
)


@deprecated(getParser_deprecation_msg)
def getParser():
    """Return new `parser` object for PDB format.

    Returns
    -------
    P_pdb
        Instance of `P_pdb`.
    """
    return get_parser()


def get_parser():
    """Return new `parser` object for PDB format.

    Returns
    -------
    P_pdb
        Instance of `P_pdb`.
    """
    return P_pdb()


# Local Helpers --------------------------------------------------------------


def _get_pdb_base(lattice):
    """Return base vectors of `lattice` in the default PDB orientation.

    The PDB format has the *a* vector along *x* and *b* in the *xy*
    plane, while `Lattice` by default has *c* along *z*.  The two are
    different unless all cell angles are 90 degrees.

    Parameters
    ----------
    lattice : Lattice
        The lattice to be oriented.

    Returns
    -------
    numpy.ndarray
        The 3x3 matrix of row base vectors in Cartesian coordinates.
    """
    # the lower triangular matrix L that satisfies L @ L.T == metrics
    return numpy.linalg.cholesky(lattice.metrics)


def _get_fractional_sigmas(sigrc, lattice):
    """Convert standard deviations of Cartesian coordinates to
    fractional coordinates.

    This is the inverse of the conversion used on writing, which assumes
    that errors of the fractional coordinates are independent.

    Parameters
    ----------
    sigrc : list of float
        The standard deviations of the Cartesian coordinates.
    lattice : Lattice
        The lattice with the orientation of the Cartesian system.

    Returns
    -------
    numpy.ndarray
        The standard deviations of the fractional coordinates.
    """
    variances = numpy.square(sigrc)
    # in the PDB orientation the base is triangular and can be inverted
    if numpy.allclose(lattice.base, numpy.tril(lattice.base)):
        rv = numpy.linalg.solve((lattice.base**2).T, variances)
        # rounding in the file can make small variances negative
        return numpy.sqrt(numpy.clip(rv, 0, None))
    return numpy.sqrt(numpy.dot(variances, lattice.recbase**2))


def _has_default_pdb_orientation(lattice):
    """Return True if the default orientation of `Lattice` is the same
    as in the PDB format.

    Parameters
    ----------
    lattice : Lattice
        The lattice to be checked.

    Returns
    -------
    bool
        True for orthogonal cells, False otherwise.
    """
    return numpy.allclose(lattice.stdbase, _get_pdb_base(lattice))
