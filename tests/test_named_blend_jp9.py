import pytest
from fuelblend.api.predict_route import NAMED_BLENDS, predict_named_blend


def test_jp9_weights_and_warning():
    w = sum(x for _, x in NAMED_BLENDS["JP-9"]["composition"])
    assert abs(w - 99.9) < 1e-9
    r = predict_named_blend("JP-9", T_K=298.15)
    assert any(s.startswith("rj5_proxy") for s in r["warnings"])
    assert r["named_blend"]["name"] == "JP-9"
    assert r["density_kg_m3"]["value"] > 800
    assert r["flash_point_C"]["value"] is not None


def test_unknown_named_blend():
    with pytest.raises(ValueError):
        predict_named_blend("JP-99")


def test_jp9_freezing_not_reported_from_proxy():
    fp = predict_named_blend("JP-9")["freezing_point_C"]
    assert fp["value"] is None and fp["status"] == "proxy_no_sle"
