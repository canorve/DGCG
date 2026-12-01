import configparser

import pytest

from dgcg.lib.config import read_config


def test_a85_defaults(tmp_path):
    config_file = tmp_path / "minimal.ini"
    config_file.write_text("[general]\nImg = science.fits\nSexCat = sources.cat\n")

    assert read_config(config_file) == {
        "img": "science.fits",
        "sexcat": "sources.cat",
        "sigimg": "none",
        "maskimg": "mask.fits",
        "psfdir": "psfs",
        "magzpt": 21.630,
        "plate": 0.68,
        "fileout": "a85bdfits",
        "satreg": "badregs.reg",
        "fitfunc": "SERSIC",
        "convbox": 60,
        "fitbox": 6,
        "constraints": True,
        "imax": 300,
        "skyfit": True,
        "skyfixed": True,
        "galclas": 0.6,
        "magdiff": 1.5,
        "kronscale": 1.5,
        "offset": 20,
        "magmax": 18,
        "magmin": 11,
        "flagsex": 4,
        "nser": (1.5, 2.5),
        "bt": (0.3, 0.7),
        "barsreg": "bars.reg",
        "morphclass": "morph.cat",
        "split": 5,
        "colpar": "selcol.param",
        "erase": True,
        "overwrite": True,
        "jobs": 4,
        "nice": False,
        "maxfit": 8,
        "satregionscale": 2,
    }


@pytest.mark.parametrize("entry", ["Img = science.fits", "SexCat = sources.cat"])
def test_science_image_and_catalog_are_required(tmp_path, entry):
    config_file = tmp_path / "missing.ini"
    config_file.write_text(f"[general]\n{entry}\n")

    with pytest.raises(configparser.NoOptionError):
        read_config(config_file)


def test_explicit_settings_override_defaults(tmp_path):
    config_file = tmp_path / "custom.ini"
    config_file.write_text(
        "[General]\nImg = science.fits\nSexCat = sources.cat\n"
        "[GalfitSetup]\nFitFunc = SS\nKronScale = 2\n"
        "[Selection]\nKronScale = 3\nNSer = 2\nBT = 0.2, 0.6\n"
        "[Miscellaneous]\nOverwrite = False\nSplit = 2\n"
        "[Misc]\njobs = 8\n"
    )

    values = read_config(config_file)

    assert values["fitfunc"] == "SS"
    assert values["kronscale"] == 3
    assert values["nser"] == (2, 2)
    assert values["bt"] == (0.2, 0.6)
    assert values["split"] == 2
    assert values["overwrite"] is False
    assert values["jobs"] == 8
