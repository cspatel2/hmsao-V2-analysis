"""Command-line argument parsers."""

from __future__ import annotations

import argparse

from whenever import Instant


def parse_timestamp(text: str) -> Instant:
    """An RFC 3339 timestamp, as an `argparse` argument type."""
    try:
        return Instant.parse_iso(text)
    except ValueError as error:
        raise argparse.ArgumentTypeError(
            f"not an RFC 3339 timestamp: {text!r}"
        ) from error
