"""Band alignment of the materials, and where the confined states actually sit.

The two are different things: the alignment comes from the band edges alone,
the localisation from solving the particle.
"""


def local_alignment(model):
    """Type of the PbS / CsPbBr3 band offsets."""
    dec, dev = model.delta_ec, model.delta_ev
    if model.core_cb < model.shell_vb or model.shell_cb < model.core_vb:
        return "III"
    if dec < 0 < dev:
        return "I (PbS holds both)"
    if dev < 0 < dec:
        return "I (CsPbBr3 holds both)"
    if dec * dev > 0:
        return "II"
    return "borderline"


def carrier_region(probabilities, threshold=0.5):
    """'core', 'shell' or 'exterior' if it holds more than ``threshold``, else 'spread'."""
    for name, value in probabilities.items():
        if value > threshold:
            return name
    return "spread"


def state_label(t, electron, hole, threshold=0.5):
    """Effective localisation of the electron-hole pair."""
    if t <= 0:
        return "bare core"
    e = carrier_region(electron, threshold)
    h = carrier_region(hole, threshold)
    if "exterior" in (e, h):
        return "unbound"
    if "spread" in (e, h):
        return "spread"
    if e == h:
        return f"I-{e}"
    return f"II (e {e} / h {h})"
