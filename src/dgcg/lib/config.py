#! /usr/bin/env python3


"""Read DGCG configuration files."""

import configparser
import math


def _read_range(value, option, *, allow_scalar=False):
    parts = value.split(",")
    if len(parts) == 1 and allow_scalar:
        parts *= 2
    if len(parts) != 2:
        raise ValueError(f"{option} requires two comma-separated values")
    lower, upper = map(float, parts)
    if not (math.isfinite(lower) and math.isfinite(upper) and lower <= upper):
        raise ValueError(f"{option} requires finite bounds in ascending order")
    return lower, upper


def read_config(confile):
    """Read INI settings and supply defaults for optional parameters.

    Parameters
    ----------
    confile : str or pathlib.Path
        Path to the DGCG INI file.

    Returns
    -------
    dict
        Parsed settings. NSer and BT are pairs of bounds. A legacy scalar
        NSer is represented by two equal bounds.
    """
    config = configparser.ConfigParser()
    with open(confile, encoding="utf-8") as config_file:
        config.read_file(config_file)

    # Merge equivalent section names, preferring the current INI spelling.
    for current, legacy in (
        ("general", "General"),
        ("GalfitSetup", "galfitsetup"),
        ("Misc", "Miscellaneous"),
    ):
        if not config.has_section(current):
            config.add_section(current)
        if config.has_section(legacy):
            for key, value in config.items(legacy, raw=True):
                if not config.has_option(current, key):
                    config.set(current, key, value)

    img = config.get("general", "Img")
    sexcat = config.get("general", "SexCat")
    if not img.strip() or not sexcat.strip():
        raise ValueError("Img and SexCat must contain paths")

    # Accept earlier locations when the option is absent from its current section.
    for section, option, legacy_section in (
        ("general", "MagZpt", "Selection"),
        ("general", "PlateScale", "Selection"),
        ("Selection", "KronScale", "GalfitSetup"),
        ("Selection", "Split", "Misc"),
    ):
        if not config.has_option(section, option) and config.has_option(legacy_section, option):
            if not config.has_section(section):
                config.add_section(section)
            config.set(section, option, config.get(legacy_section, option, raw=True))

    fitfunc = config.get("GalfitSetup", "FitFunc", fallback="sersic").upper()
    if fitfunc not in {"SERSIC", "BD", "MGE", "SS", "ALL"}:
        print(f"Invalid FitFunc: {fitfunc}. Defaulting to SERSIC.")
        fitfunc = "SERSIC"

    try:
        imax = config.getint("GalfitSetup", "imax", fallback=300)
        if imax < 100:
            raise ValueError("imax must be at least 100")
    except ValueError as error:
        print(f"Invalid imax: {error}. Defaulting to 300.")
        imax = 300

    try:
        galclas = config.getfloat("Selection", "GalClas", fallback=0.6)
        if not 0 <= galclas <= 1:
            raise ValueError("GalClas must be between 0 and 1")
    except ValueError as error:
        print(f"Invalid GalClas: {error}. Defaulting to 0.6.")
        galclas = 0.6

    split = config.getint("Selection", "Split", fallback=5)
    jobs = config.getint("Misc", "jobs", fallback=4)
    if split < 1 or jobs < 1:
        raise ValueError("Split and jobs must be positive integers")

    nser = _read_range(
        config.get("Selection", "NSer", fallback="1.5, 2.5"),
        "NSer",
        allow_scalar=True,
    )
    bt = _read_range(config.get("Selection", "BT", fallback="0.3, 0.7"), "BT")
    if not 0.5 <= nser[0] <= nser[1] < 10:
        raise ValueError("NSer bounds must be at least 0.5 and below 10")
    if not 0 <= bt[0] <= bt[1] <= 1:
        raise ValueError("BT bounds must be between 0 and 1")

    config_values = {
        "img": img,
        "sexcat": sexcat,
        "sigimg": config.get("general", "SigImg", fallback="none"),
        "maskimg": config.get("general", "MaskImg", fallback="mask.fits"),
        "psfdir": config.get("general", "PsfDir", fallback="psfs"),
        "magzpt": config.getfloat("general", "MagZpt", fallback=21.630),
        "plate": config.getfloat("general", "PlateScale", fallback=0.68),
        "fileout": config.get("general", "FileOut", fallback="a85bdfits"),
        "satreg": config.get("general", "SatReg", fallback="badregs.reg"),
        "fitfunc": fitfunc,
        "convbox": config.getint("GalfitSetup", "ConvBox", fallback=60),
        "fitbox": config.getint("GalfitSetup", "FitBox", fallback=6),
        "constraints": config.getboolean("GalfitSetup", "Constraints", fallback=True),
        "imax": imax,
        "skyfit": config.getboolean("GalfitSetup", "SkyFit", fallback=True),
        "skyfixed": config.getboolean("GalfitSetup", "SkyFixed", fallback=True),
        "galclas": galclas,
        "magdiff": config.getfloat("Selection", "MagDiff", fallback=1.5),
        "kronscale": config.getfloat("Selection", "KronScale", fallback=1.5),
        "offset": config.getint("Selection", "Offset", fallback=20),
        "magmax": config.getfloat("Selection", "MagMax", fallback=18),
        "magmin": config.getfloat("Selection", "MagMin", fallback=11),
        "flagsex": config.getint("Selection", "FlagSex", fallback=4),
        "nser": nser,
        "bt": bt,
        "barsreg": config.get("Selection", "BarsReg", fallback="bars.reg"),
        "morphclass": config.get("Selection", "MorphClass", fallback="morph.cat"),
        "split": split,
        "colpar": config.get("Selection", "ColPar", fallback="selcol.param"),
        "erase": config.getboolean("Misc", "Erase", fallback=True),
        "overwrite": config.getboolean("Misc", "Overwrite", fallback=True),
        "jobs": jobs,
        "nice": config.getboolean("Misc", "Nice", fallback=False),
        "maxfit": config.getint("Selection", "MaxFit", fallback=8),
        "satregionscale": config.getint("Selection", "SatRegionScale", fallback=2),
    }


    return config_values


