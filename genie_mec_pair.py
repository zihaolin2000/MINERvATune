"""Find the outgoing GENIE v2 MEC pair in the master-tuple event record."""


def pre_fsi_mec_pair(pdgs, statuses, mothers, count):
    """Return (channel, daughter indices), or None for an unidentified pair."""
    if count < 0 or min(len(pdgs), len(statuses), len(mothers)) < count:
        raise ValueError("Invalid master-tuple GENIE event record length")
    pairs = {}
    for i in range(count):
        parent = mothers[i]
        if (statuses[i] == 14 and 0 <= parent < count and statuses[parent] == 3
                and pdgs[parent] in (2000000200, 2000000201, 2000000202)):
            pairs.setdefault(parent, []).append(i)
    if len(pairs) != 1:
        return None
    pair, = pairs.values()
    if len(pair) != 2:
        return None
    first, second = sorted(pair, key=lambda i: pdgs[i], reverse=True)
    channel = {(2212, 2212): "pp", (2212, 2112): "pn"}.get((pdgs[first], pdgs[second]))
    if channel is None:
        return None
    return channel, (first, second)
