import math

import pytest

from label_audit.mic import MIC, MICParseError, bounds, mic_from_parts, parse_mic, snap


@pytest.mark.parametrize(
    "text, value, sign",
    [
        ("16", 16.0, "="),
        (">16", 16.0, ">"),
        (">=16", 16.0, ">="),
        ("≥16", 16.0, ">="),
        ("<=0.25", 0.25, "<="),
        ("≤0.25", 0.25, "<="),
        ("<0.5", 0.5, "<"),
        ("=1", 1.0, "="),
        ("16/4", 16.0, "="),
        (">16/4", 16.0, ">"),
        ("<= 0.25", 0.25, "<="),
        (" >= 16 ", 16.0, ">="),
        ("16 / 4", 16.0, "="),
        ("16 mg/L", 16.0, "="),
        ("16mg/L", 16.0, "="),
        (">=16 MG/L", 16.0, ">="),
        ("16/4 mg/L", 16.0, "="),
        (".5", 0.5, "="),
        ("0.002", 0.002, "="),
    ],
)
def test_parse_mic_formats(text, value, sign):
    assert parse_mic(text) == MIC(value=value, sign=sign, raw=text)


@pytest.mark.parametrize(
    "text",
    [
        "",
        "   ",
        "abc",
        "R",
        ">>16",
        "=>16",
        "<>16",
        "16/",
        "/4",
        "16/4/2",
        "0",
        ">0",
        "-1",
        "nan",
        "inf",
        "1e3",
        "16 mg",
        "16 ug/mL",
        "16 S",
        "1,5",
        "16.",
    ],
)
def test_parse_mic_bad_input(text):
    with pytest.raises(MICParseError) as exc:
        parse_mic(text)
    assert repr(text) in str(exc.value)


def test_parse_mic_rejects_non_string():
    with pytest.raises(MICParseError, match="16"):
        parse_mic(16)


@pytest.mark.parametrize(
    "sign, value, expected_value, expected_sign",
    [
        (None, "16", 16.0, "="),
        ("", "16", 16.0, "="),
        ("=", 1, 1.0, "="),
        ("<", "0.5", 0.5, "<"),
        ("<=", 0.25, 0.25, "<="),
        ("≤", "0.25", 0.25, "<="),
        (">", "16", 16.0, ">"),
        (">=", 16.0, 16.0, ">="),
        ("≥", "16", 16.0, ">="),
        (" >= ", " 16 ", 16.0, ">="),
        ("==", "16", 16.0, "="),
        ("==", 2, 2.0, "="),
        ("=", "16/4", 16.0, "="),
        (">", "16/4", 16.0, ">"),
        ("<=", "0.5 / 4", 0.5, "<="),
    ],
)
def test_mic_from_parts(sign, value, expected_value, expected_sign):
    mic = mic_from_parts(sign, value)
    assert mic.value == expected_value
    assert mic.sign == expected_sign
    assert mic.raw == f"{sign or ''}{value}"


@pytest.mark.parametrize(
    "sign, value",
    [
        (">>", "16"),
        ("~", "16"),
        ("=", "abc"),
        ("=", ""),
        ("=", "0"),
        ("=", -1),
        ("=", 0),
        ("=", float("nan")),
        ("=", float("inf")),
        ("=", None),
        ("=", True),
        ("===", "16"),
        ("=", "16/"),
        ("=", "/4"),
        ("=", "16/4/2"),
        ("=", "0/4"),
    ],
)
def test_mic_from_parts_bad_input(sign, value):
    with pytest.raises(MICParseError) as exc:
        mic_from_parts(sign, value)
    assert repr(f"{sign or ''}{value}") in str(exc.value)


@pytest.mark.parametrize(
    "text, expected",
    [
        ("4", (4.0, 4.0)),
        ("<=4", (0.0, 4.0)),
        ("<4", (0.0, 2.0)),
        (">=4", (4.0, math.inf)),
        (">4", (8.0, math.inf)),
        ("<0.25", (0.0, 0.125)),
    ],
)
def test_bounds(text, expected):
    assert bounds(parse_mic(text)) == expected


@pytest.mark.parametrize(
    "value, expected",
    [
        (0.06, 0.0625),
        (0.0625, 0.0625),
        (0.12, 0.125),
        (0.03, 0.03125),
        (0.015, 0.015625),
        (0.016, 0.015625),
        (1.5, 2.0),
        (3, 4.0),
        (0.094, 0.125),
        (0.19, 0.25),
        (16, 16.0),
    ],
)
def test_snap(value, expected):
    assert snap(value) == expected
