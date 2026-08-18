"""
Universal column schema shared by every read_{sv_caller} reader.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    pandas

Usage:
    from schema import ADJACENCY_COLUMNS, select_adjacency_columns

Notes/References:
    Three nouns only, used consistently everywhere: an ADJACENCY is a novel join
    between two loci, an EXTREMITY is one of its two ends, a PATH is an ordered
    walk over extremities that one or more reads traverse end to end. No other
    word is used for any of the three.

    The first two tables are an edge list and a node list. The adjacency table
    says how extremities are used; the extremity table says only where they are
    and what was observed there. An extremity may carry more than one adjacency --
    a subclonal branch, a breakpoint reused by a second structure, or the same
    locus called by two tools -- so the extremity table holds no adjacency id.
    Join adjacency EID-1 / EID-2 to extremity EID instead.

    The path table is the third, and is what a long read or a linked/assembled
    fragment adds over a caller's edge list: an adjacency says two loci are
    joined, a path says several joins occur on one molecule, which is the only
    direct evidence that they lie on the same allele. Paths are read observations,
    not reconstructions; a decomposition into cycles is a downstream inference.

    A reader emits one extremity per locus the caller reported, keyed by the
    caller's own record id. Collapsing co-located extremities from several
    callers or samples into one graph node is a later merge step, not a reader's
    job, so EID is unique within one reader's output but not across readers.

    Two evidence counts, both in units of distinct sequencing FRAGMENTS:

      #REF  fragments spanning the locus intact, contradicting any adjacency here
      #NOV  fragments supporting the adjacency

    They are disjoint, so (#NOV, #NOV + #REF) is the binomial an edge's copy
    number is estimated from, and VAF = #NOV / (#NOV + #REF) is its point
    estimate. VAF is carried on the extremity because #REF is local to a locus:
    the two extremities of one adjacency share #NOV but generally differ in #REF.
"""

from __future__ import annotations

# ---- adjacency table: the edge list ---- #

# The four values the (ORIENT-1, ORIENT-2) pair can take, ordered (-,-) to (+,+).
ORIENTATIONS = ("(-,-)", "(-,+)", "(+,-)", "(+,+)")

# Which two extremities the adjacency joins, and at which side of each. ORIENT-i
# is "-" when the adjacency attaches to the tail of a segment and "+" when it
# attaches to the head, so the pair (ORIENT-1, ORIENT-2) is the edge type. The
# locus of each extremity is repeated here so the edge list stands alone; EID-i
# is the authoritative link to the node.
ADJACENCY_JOIN = [
    "AID",
    "EID-1",
    "#CHR-1",
    "START-1",
    "END-1",
    "ORIENT-1",
    "EID-2",
    "#CHR-2",
    "START-2",
    "END-2",
    "ORIENT-2",
]

ADJACENCY_COUNTS = ["#NOV"]
ADJACENCY_COLUMNS = ADJACENCY_JOIN + ADJACENCY_COUNTS

# ---- extremity table: the node list ---- #
EXTREMITY_COUNTS = ["#REF", "#NOV"]
EXTREMITY_COLUMNS = ["EID", "#CHR", "START", "END", "POS0"] + EXTREMITY_COUNTS + ["VAF"]

# ---- path table: read-supported walks ---- #

# A PATH is an ordered list of (EID, ORIENT) steps: an extremity of the graph and
# which side of it the walk uses, the same alphabet ORIENT-i uses on an adjacency.
# Steps alternate, so a walk of k segments has 2k steps: steps (2i, 2i+1) are the
# two extremities of one traversed segment and steps (2i+1, 2i+2) are one
# adjacency of the edge list. ORIENT belongs to the step, not to the node, since a
# node can be entered from either side, so the same EID may appear twice in one
# path with different ORIENT -- that is a foldback, not an error.
#
# Serialised into the single PATH field as EID + STEP_SEP + ORIENT per step,
# steps joined by PATH_SEP. Neither separator can occur in an EID, which is built
# from contig names, digits, "+"/"-" and io_adjacency.EID_SEP ("|").
PATH_SEP = ","
STEP_SEP = "@"

# #NOV is fragments traversing the WHOLE path, the same unit as elsewhere, so it
# is at most the smallest #NOV of the adjacencies the path uses.
PATH_COUNTS = ["#NOV"]
PATH_COLUMNS = ["PID", "PATH", "NSTEP"] + PATH_COUNTS


def select_adjacency_columns(df):
    """Reduce an adjacency table to exactly ``ADJACENCY_COLUMNS``, in schema order.

    Args:
        df: Adjacency table carrying at least ``ADJACENCY_COLUMNS``.

    Returns:
        The same rows with only the universal columns, in schema order.

    Raises:
        KeyError: A universal column is missing.
    """
    missing = [c for c in ADJACENCY_COLUMNS if c not in df.columns]
    if missing:
        raise KeyError(f"adjacency table is missing universal columns {missing}")
    return df.reindex(columns=ADJACENCY_COLUMNS)


def select_extremity_columns(df):
    """Reduce an extremity table to exactly ``EXTREMITY_COLUMNS``, in schema order.

    Args:
        df: Extremity table carrying at least ``EXTREMITY_COLUMNS``.

    Returns:
        The same rows with only the universal columns, in schema order.

    Raises:
        KeyError: A universal column is missing.
    """
    missing = [c for c in EXTREMITY_COLUMNS if c not in df.columns]
    if missing:
        raise KeyError(f"extremity table is missing universal columns {missing}")
    return df.reindex(columns=EXTREMITY_COLUMNS)


def select_path_columns(df):
    """Reduce a path table to exactly ``PATH_COLUMNS``, in schema order.

    Args:
        df: Path table carrying at least ``PATH_COLUMNS``.

    Returns:
        The same rows with only the universal columns, in schema order.

    Raises:
        KeyError: A universal column is missing.
    """
    missing = [c for c in PATH_COLUMNS if c not in df.columns]
    if missing:
        raise KeyError(f"path table is missing universal columns {missing}")
    return df.reindex(columns=PATH_COLUMNS)


def format_path(steps):
    """Serialise a walk into the ``PATH`` field.

    Args:
        steps: Ordered ``(EID, ORIENT)`` tuples, ``ORIENT`` in ``"+-"``.

    Returns:
        The ``PATH`` string, e.g. ``"chr8:127+@-,chr8:129-@+"``.

    Raises:
        ValueError: A step has an orientation outside ``"+-"``, or an ``EID``
            containing a separator.
    """
    out = []
    for eid, orient in steps:
        if orient not in ("+", "-"):
            raise ValueError(f"orientation {orient!r} of {eid!r} is not + or -")
        if PATH_SEP in str(eid) or STEP_SEP in str(eid):
            raise ValueError(f"EID {eid!r} contains a path separator")
        out.append(f"{eid}{STEP_SEP}{orient}")
    return PATH_SEP.join(out)


def parse_path(path):
    """Invert ``format_path``.

    Args:
        path: A ``PATH`` field; empty means the empty walk.

    Returns:
        List of ``(EID, ORIENT)`` tuples.

    Raises:
        ValueError: A step is not ``EID`` + ``STEP_SEP`` + ``ORIENT``.
    """
    if not path:
        return []
    steps = []
    for step in path.split(PATH_SEP):
        eid, sep, orient = step.rpartition(STEP_SEP)
        if not sep or not eid or orient not in ("+", "-"):
            raise ValueError(f"unparseable path step {step!r}")
        steps.append((eid, orient))
    return steps
