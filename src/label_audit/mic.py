"""Parse minimum inhibitory concentration (MIC) values."""

import math
import re
from dataclasses import dataclass

SIGNS = ("=", "<", "<=", ">", ">=")

_SIGN_ALIASES = {
    "": "=",
    "=": "=",
    "==": "=",
    "<": "<",
    "<=": "<=",
    "≤": "<=",
    ">": ">",
    ">=": ">=",
    "≥": ">=",
}

_NUMBER = r"(?:\d+(?:\.\d+)?|\.\d+)"
_MIC_RE = re.compile(
    rf"^(?P<sign><=|>=|<|>|=|≤|≥)?\s*"
    rf"(?P<value>{_NUMBER})"
    rf"(?:\s*/\s*(?P<partner>{_NUMBER}))?"
    rf"(?:\s*mg/l)?$",
    re.IGNORECASE,
)
_VALUE_RE = re.compile(rf"^(?P<value>{_NUMBER})(?:\s*/\s*{_NUMBER})?$")


class MICParseError(ValueError):
    """Raised when an MIC cannot be parsed."""


@dataclass(frozen=True)
class MIC:
    value: float
    sign: str
    raw: str


def _positive(number: str, raw: str) -> float:
    value = float(number)
    if value <= 0:
        raise MICParseError(f"could not parse MIC {raw!r}: value must be positive")
    return value


def parse_mic(text: str) -> MIC:
    """Parse an MIC written as one string, such as ">=16", "<=0.25 mg/L" or "16/4".

    For a combination such as "16/4" the value is the first number.
    """
    if not isinstance(text, str):
        raise MICParseError(f"could not parse MIC {text!r}: expected a string")
    match = _MIC_RE.match(text.strip())
    if match is None:
        raise MICParseError(f"could not parse MIC {text!r}")
    sign = _SIGN_ALIASES[match.group("sign") or ""]
    return MIC(value=_positive(match.group("value"), text), sign=sign, raw=text)


def mic_from_parts(sign: str | None, value: str | float | int) -> MIC:
    """Build an MIC from a separate sign and value, as some datasets store them.

    The sign "==" is read as "=". A combination value such as "16/4" gives
    the first number, as in parse_mic().
    """
    raw = f"{sign or ''}{value}"
    sign_key = "" if sign is None else str(sign).strip()
    if sign_key not in _SIGN_ALIASES:
        raise MICParseError(f"could not parse MIC {raw!r}: unknown sign {sign!r}")
    if isinstance(value, bool):
        raise MICParseError(f"could not parse MIC {raw!r}: value is not a number")
    if isinstance(value, (int, float)):
        number = float(value)
        if not math.isfinite(number):
            raise MICParseError(f"could not parse MIC {raw!r}: value is not finite")
        if number <= 0:
            raise MICParseError(f"could not parse MIC {raw!r}: value must be positive")
    elif isinstance(value, str) and (match := _VALUE_RE.match(value.strip())):
        number = _positive(match.group("value"), raw)
    else:
        raise MICParseError(f"could not parse MIC {raw!r}: value is not a number")
    return MIC(value=number, sign=_SIGN_ALIASES[sign_key], raw=raw)


def snap(value: float) -> float:
    """Round a positive concentration to the nearest doubling-dilution step.

    Uses 2 ** round(log2(value)), so rounded table values such as 0.06, 0.12
    and 0.03 become 0.0625, 0.125 and 0.03125. Readings between steps go to
    the nearer step on a log scale. The usual gradient-strip intermediates
    (1.5, 3, 0.094, 0.19 and so on) sit above that midpoint, so they round up
    to the next step: 1.5 becomes 2 and 3 becomes 4.
    """
    return 2.0 ** round(math.log2(value))


def bounds(mic: MIC) -> tuple[float, float]:
    """Return the lowest and highest MIC consistent with a reading.

    Uses the doubling-dilution scale, so "<4" means at most 2 and ">4" means
    at least 8.
    """
    v = mic.value
    if mic.sign == "=":
        return (v, v)
    if mic.sign == "<=":
        return (0.0, v)
    if mic.sign == "<":
        return (0.0, v / 2)
    if mic.sign == ">=":
        return (v, math.inf)
    if mic.sign == ">":
        return (v * 2, math.inf)
    raise ValueError(f"unknown MIC sign {mic.sign!r}")
