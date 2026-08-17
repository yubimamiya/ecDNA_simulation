"""
Universal column schema shared by every read_{sv_caller} reader.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    pandas

Usage:
    from schema import ADJACENCY_COLUMNS, select_adjacency_columns

Notes/References:
    Two nouns only, used consistently everywhere: an ADJACENCY is a novel join
    between two loci, an EXTREMITY is one of its two ends. No other word is used
    for either concept.

    The two tables are an edge list and a node list. The adjacency table says how
    extremities are used; the extremity table says only where they are and what
    was observed there. An extremity may carry more than one adjacency -- a
    subclonal branch, a breakpoint reused by a second structure, or the same locus
    called by two tools -- so the extremity table holds no adjacency id. Join
    adjacency EID-1 / EID-2 to extremity EID instead.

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
