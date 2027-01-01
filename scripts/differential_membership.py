"""Read-level comparison shared by the external grouping validation scripts."""

from collections import Counter, defaultdict


def require_equal(observed, expected, label):
    if observed != expected:
        raise AssertionError(f"{label}: observed {observed!r}, expected {expected!r}")


def read_key(query_name, flag):
    return query_name, flag & 0xC0


def family_membership(records, expected_keys, *, exclude=(), duplex=False):
    """Canonicalize labels after verifying the complete alignment inventory."""
    records = list(records)
    require_equal(Counter(key for key, _ in records), Counter(expected_keys), "read inventory")
    require_equal(
        Counter(key for key, label in records if label is None),
        Counter(exclude),
        "reads without a family",
    )
    groups = defaultdict(lambda: defaultdict(list))
    for key, label in records:
        if label is None:
            continue
        if duplex:
            root, separator, strand = label.rpartition("/")
            if not root or not separator or strand not in ("A", "B"):
                raise AssertionError(f"invalid duplex family ID {label!r} on {key!r}")
        else:
            root, strand = label, ""
        groups[root][strand].append(key)
    return sorted(
        tuple(sorted((strand, tuple(sorted(keys))) for strand, keys in strands.items()))
        for strands in groups.values()
    )


def compare_membership(observed, expected, label):
    require_equal(len(observed), len(expected), f"{label} molecule count")
    require_equal(observed, expected, f"{label} family membership")
