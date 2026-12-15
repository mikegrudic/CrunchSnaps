from CrunchSnaps.misc_functions import is_cosmological


def test_flag_overrides_time_redshift_guess():
    # a non-cosmological run at t=1 has Time*(1+Redshift) == 1, like a cosmological one at z=0
    assert not is_cosmological({"Time": 1.0, "Redshift": 0.0, "ComovingIntegrationOn": 0})
    assert is_cosmological({"Time": 0.5, "Redshift": 1.0, "ComovingIntegrationOn": 1})


def test_guess_without_flag():
    assert is_cosmological({"Time": 0.25, "Redshift": 3.0})
    assert not is_cosmological({"Time": 2.0, "Redshift": 0.0})
    assert not is_cosmological({"Time": 0.3})
