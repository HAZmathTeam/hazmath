"""
\file examples/haznicsx/tests/haznicsx_input.py
Reads a HAZmath input file (e.g. input.dat) for the haznicsx tests.

haznicsx (the nanobind module) has no input_param struct; this reads the
"key = value" lines of the file into a dict, and the AMG_* entries into a
haznicsx.AMGParam, with the names that src/utilities/input.c accepts.
"""
import haznicsx
from haznicsx.pc import OPTION_CHOICES

# input-file keys that are not AMG_<field>; AMG_* keys without an AMGParam
# field (e.g. AMG_Schwarz_blocks) are skipped
_RENAMED = {"AMG_levels": "max_levels"}
_ON_OFF = {"on": 1, "off": 0}


def read_input(filename):
    """The ``key = value`` entries of a HAZmath input file, as strings.

    Text after ``%`` is a comment; a trailing ``;`` is dropped.
    """
    entries = {}
    with open(filename) as file:
        for line in file:
            line = line.split("%", 1)[0].strip()
            if "=" not in line:
                continue
            key, value = (s.strip() for s in line.split("=", 1))
            entries[key] = value.rstrip(";").strip()
    return entries


def _amg_value(field, text, current):
    word = text.lower()
    choices = OPTION_CHOICES.get(field.lower(), {})
    if word in choices:
        return choices[word]
    if word in _ON_OFF:
        return _ON_OFF[word]
    return float(text) if isinstance(current, float) else int(text)


def amg_param_from_input(entries, param=None):
    """AMG parameters from the ``AMG_*`` entries (and ``print_level``).

    Args:
        entries: The dict from :func:`read_input`.
        param: Parameters to start from; ``None`` means the HAZmath defaults.

    Returns:
        A new haznicsx.AMGParam.
    """
    result = haznicsx.AMGParam()
    if param is not None:
        for field in haznicsx.AMGParam.fields:
            setattr(result, field, getattr(param, field))
    fields = {f.lower(): f for f in haznicsx.AMGParam.fields}
    for key, text in entries.items():
        if key in _RENAMED:
            field = _RENAMED[key]
        elif key.startswith("AMG_"):
            field = fields.get(key[4:].lower())
        elif key == "print_level":
            field = "print_level"
        else:
            continue
        if field is None:
            continue
        setattr(result, field, _amg_value(field, text, getattr(result, field)))
    return result
