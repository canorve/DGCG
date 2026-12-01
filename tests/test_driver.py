import pytest

from dgcg import driver


def test_load_run_parameters(tmp_path):
    config_file = tmp_path / "run settings.ini"
    config_file.write_text(
        "[General]\n"
        "Img = science.fits\n"
        "SexCat = sources.cat\n"
        "FileOut = results\n"
        "[GalfitSetup]\n"
        "FitFunc = BD\n"
        "[Miscellaneous]\n"
        "Overwrite = False\n",
        encoding="utf-8",
    )

    parameters = driver.load_run_parameters(config_file)

    assert parameters.Img == "science.fits"
    assert parameters.SexCat == "sources.cat"
    assert parameters.FileOut == "results"
    assert parameters.FitFunc == "BD"
    assert parameters.Overwrite is False
    assert parameters.Split == 5
    assert parameters.NSerRange == (1.5, 2.5)
    assert parameters.NSer == 1.5
    assert parameters.Ds9SatReg == "badregs.reg"
    assert parameters.Jobs == 4
    assert parameters.Crashes == driver.core.ParamFile().Crashes


def test_main_reports_missing_configuration(tmp_path, capsys):
    config_file = tmp_path / "missing.ini"

    with pytest.raises(SystemExit) as error:
        driver.mainDGCG([str(config_file)])

    assert error.value.code == 2
    assert "cannot load configuration" in capsys.readouterr().err
