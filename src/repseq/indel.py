#!/usr/bin/env python3
"""Indel curation and sequence annotation.

Port of old/bcr_indel_curate.R functions:
  - check_seq_obj
  - parse_single_event
  - parse_seq_obj
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Optional, Sequence

LEGAL_ALPHABET = set("ATGCN.-")
EVENT_TYPES = {"insertion", "deletion", "substitution"}


@dataclass
class IndelEvent:
    event_type: str
    event_start: int
    event_end: int
    event_len: int
    event_seq: str

    def __post_init__(self):
        if self.event_type not in EVENT_TYPES:
            raise ValueError(f"Invalid event_type: {self.event_type}")
        if self.event_len != len(self.event_seq):
            raise ValueError(f"event_len ({self.event_len}) != len(event_seq) ({len(self.event_seq)})")


@dataclass
class SeqObj:
    sequence: str
    events: list[IndelEvent] = field(default_factory=list)


def check_event_start_end(event_type: str, event_start: int, event_end: int, seq_end: int) -> bool:
    """Check validity of event start/end positions (1-based, inclusive).

    Insertions and substitutions span positions that EXIST in ``sequence``, so
    ``1 <= event_start <= event_end <= seq_end``.

    A deletion's bases are absent from ``sequence`` by definition, so it is
    encoded by its two FLANKING positions and must satisfy
    ``event_end == event_start + 1``, with ``event_start == 0`` for a deletion
    before the first base and ``event_start == seq_end`` for one after the last.
    Accepting non-adjacent flanks (e.g. start=5, end=7 on a 12-nt sequence) let
    an object pass validation that :func:`parse_seq_obj` then could not parse:
    position 6 was emitted by neither the "before" nor the "after" segment and
    the coverage assertion failed. Deletions are what this module exists for, so
    that combination made it unusable.
    """
    if event_type == "deletion":
        return 0 <= event_start <= seq_end and event_end == event_start + 1

    if event_end < event_start:
        return False

    if event_type == "substitution":
        return 1 <= event_start and event_end <= seq_end

    elif event_type == "insertion":
        if not (1 <= event_start and event_end <= seq_end):
            return False
        at_left = event_start == 1
        at_right = event_end == seq_end
        not_edge = event_start > 1 and event_end < seq_end
        return sum([at_left, at_right, not_edge]) == 1

    return False


def calculate_event_len(event_type: str, event_start: int, event_end: int, seq_end: int) -> Optional[int]:
    """Length implied by the coordinates, or None when they cannot imply one.

    A deletion always returns None: its coordinates are the surviving flanks, so
    they carry no information about how many bases were removed -- that comes
    from ``event_len``/``event_seq``.
    """
    if event_type == "deletion":
        return None
    return event_end - event_start + 1


def check_seq_obj(seq_obj: SeqObj, legal_alphabet: set | None = None) -> bool:
    """Validate a SeqObj (sequence + events).

    Args:
        seq_obj: SeqObj to validate.
        legal_alphabet: Acceptable characters in sequence.

    Returns:
        True if valid.

    Raises:
        ValueError/AssertionError on validation failure.
    """
    if legal_alphabet is None:
        legal_alphabet = LEGAL_ALPHABET

    seq = seq_obj.sequence.upper()
    if not all(c in legal_alphabet for c in seq):
        raise ValueError(f"Illegal characters in sequence: {set(seq) - legal_alphabet}")

    seq_end = len(seq)

    for ev in seq_obj.events:
        if ev.event_type not in EVENT_TYPES:
            raise ValueError(f"Unknown event type: {ev.event_type}")

        if not check_event_start_end(ev.event_type, ev.event_start, ev.event_end, seq_end):
            raise ValueError(
                f"Invalid start/end for {ev.event_type}: "
                f"start={ev.event_start}, end={ev.event_end}, seq_end={seq_end}"
            )

        if ev.event_len <= 0:
            raise ValueError(f"event_len must be > 0, got {ev.event_len}")

        calc_len = calculate_event_len(ev.event_type, ev.event_start, ev.event_end, seq_end)
        if calc_len is not None and calc_len != ev.event_len:
            raise ValueError(f"Calculated len ({calc_len}) != event_len ({ev.event_len})")

        if not all(c.upper() in legal_alphabet for c in ev.event_seq):
            raise ValueError(f"Illegal characters in event_seq: {ev.event_seq}")

    return True


def parse_single_event(
    event_idx: int,
    seq_obj: SeqObj,
    verbose: bool = False,
) -> dict:
    """Parse a single event and synthesize an annotated subsequence.

    Annotation marks:
      - deletion: '_' for each deleted position
      - insertion: '+' before/after the inserted segment
      - substitution: '>' before and '<' after the substituted segment

    Returns:
        dict with seq_1_pos, seq_1_str, seq_2_pos, seq_2_str, seq_3_pos, seq_3_str.
    """
    events = seq_obj.events
    sequence = seq_obj.sequence
    n_events = len(events)
    seq_end = len(sequence)

    ev = events[event_idx]
    et = ev.event_type
    es = ev.event_start
    ee = ev.event_end
    el = ev.event_len

    # Part 1: before current event
    seq_1_pos = None
    seq_1_str = ""

    if event_idx == 0:
        # A deletion is flanked by (es, es+1); es == 0 means it precedes the
        # first base, so there is nothing before it.
        if (et in ("insertion", "substitution") and es == 1) or (et == "deletion" and es == 0):
            pass  # no sequence before event
        else:
            s1_start = 1
            s1_end = es - 1 if et in ("insertion", "substitution") else es
            seq_1_pos = list(range(s1_start, s1_end + 1))
            seq_1_str = sequence[s1_start - 1:s1_end]
    else:
        prev = events[event_idx - 1]
        if prev.event_type in ("insertion", "substitution"):
            s1_start = prev.event_end + 1
        else:  # deletion: its right flank is the first surviving base after it
            s1_start = prev.event_end

        s1_end = es - 1 if et in ("insertion", "substitution") else es

        seq_1_pos = list(range(s1_start, s1_end + 1))
        seq_1_str = sequence[s1_start - 1:s1_end]

    # Part 2: current event
    seq_2_pos = None
    seq_2_str = ""

    if et in ("insertion", "substitution"):
        seq_2_pos = list(range(es, ee + 1))
        stem = sequence[es - 1:ee]
        if et == "insertion":
            seq_2_str = f"+{stem}+"
        else:
            seq_2_str = f">{stem}<"
    elif et == "deletion":
        seq_2_str = "_" * el

    # Part 3: after last event
    seq_3_pos = None
    seq_3_str = ""

    if event_idx == n_events - 1:
        # For a deletion, ee is the first SURVIVING base after the gap, so it
        # still belongs to the trailing segment; only ee > seq_end (deletion past
        # the last base) means there is nothing after. Using `ee >= seq_end` for
        # both dropped the final base of any sequence ending in a deletion.
        s3_start = ee + 1 if et in ("insertion", "substitution") else ee
        if s3_start > seq_end:
            pass  # no sequence after event
        else:
            seq_3_pos = list(range(s3_start, seq_end + 1))
            seq_3_str = sequence[s3_start - 1:seq_end]

    if verbose:
        print(f"Event {event_idx}:")
        print(f"  seq_1: pos={seq_1_pos}, str='{seq_1_str}'")
        print(f"  seq_2: pos={seq_2_pos}, str='{seq_2_str}'")
        print(f"  seq_3: pos={seq_3_pos}, str='{seq_3_str}'")

    return {
        "seq_1_pos": seq_1_pos, "seq_1_str": seq_1_str,
        "seq_2_pos": seq_2_pos, "seq_2_str": seq_2_str,
        "seq_3_pos": seq_3_pos, "seq_3_str": seq_3_str,
    }


def parse_seq_obj(seq_obj: SeqObj, verbose: bool = False) -> dict:
    """Parse all events and synthesize a fully annotated sequence.

    Args:
        seq_obj: Validated SeqObj.
        verbose: Print details during parsing.

    Returns:
        dict with:
          - lst_parsed: list of per-event parse results.
          - str_annotated: Full annotated sequence string.
    """
    n_events = len(seq_obj.events)
    sequence = seq_obj.sequence
    seq_end = len(sequence)

    lst_parsed = []
    for i in range(n_events):
        lst_parsed.append(parse_single_event(i, seq_obj, verbose=verbose))

    # Integrity: all positions should cover the full sequence
    all_pos = []
    for p in lst_parsed:
        for key in ("seq_1_pos", "seq_2_pos", "seq_3_pos"):
            if p[key] is not None:
                all_pos.extend(p[key])

    all_pos_sorted = sorted(all_pos)
    assert len(all_pos_sorted) == seq_end, f"Position count {len(all_pos_sorted)} != seq_end {seq_end}"
    assert len(set(all_pos_sorted)) == seq_end, "Duplicate positions found"
    assert all_pos_sorted == list(range(1, seq_end + 1)), "Positions don't cover full sequence"

    # Concatenate annotated strings
    parts = []
    for p in lst_parsed:
        parts.extend([p["seq_1_str"], p["seq_2_str"], p["seq_3_str"]])
    str_annotated = "".join(parts)

    # Verify: removing annotation characters should restore original
    restored = re.sub(r"[_><+]", "", str_annotated)
    assert restored == sequence, f"Restored sequence doesn't match: {restored[:50]}..."

    return {"lst_parsed": lst_parsed, "str_annotated": str_annotated}
