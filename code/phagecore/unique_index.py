"""
One record per key: the collision policy, in one place.

Added 2026-12-07. Three sites in this engine built a lookup with `d[key] = value`
inside a loop, so a second record for one key silently replaced the first and
the surviving answer depended on file order. The defect is not the overwrite --
it is that nothing says it happened, so an index that cannot represent its own
inconsistency goes on being used as an authority.

THE RULE. One record per key is an invariant. On a collision the FIRST value is
KEPT and the second is REPORTED: warn by default, raise with `strict=True`. The
second is never swallowed and never overwrites. The default is a warning for the
same reason the arm guard and the sec.3b declaration gate warn by default -- a
blocking default once refused correct runs on the legitimate J3 subset tree, and
a gate earns the right to block only once the legitimate exception has been
removed from its path.

WHAT IS NOT A COLLISION. Re-inserting an EQUAL value under an existing key is a
no-op, not a conflict. That is not aggregation and not a softening: the index
already says what the second write would say, so there is nothing to choose
between and nothing to report. Measured at the sites below, this distinction is
load-bearing in one direction only -- the InterPro md5 key has 0 collisions of
either kind at its real call scope, and the accession key has 430 of which 424
carry genuinely different records.

WHAT THIS DOES NOT DO. It does not merge, aggregate, rank or reconcile. If a
table legitimately needs more than one record per key, this helper is the wrong
tool and the structure needs review -- forcing it here would hide a real
one-to-many relation behind an arbitrary pick. `phagecore/interpro.py` documents
exactly such a site and does NOT use `put_unique` for it.
"""
from __future__ import annotations

import logging
from typing import Any, Callable, Optional

log = logging.getLogger(__name__)


class KeyCollision(ValueError):
    """Raised by put_unique(strict=True) when one key gets two different records."""


def put_unique(index: dict, key: Any, value: Any, *,
               site: str,
               keyname: str = "accession",
               strict: bool = False,
               logger: Optional[logging.Logger] = None,
               collisions: Optional[list] = None,
               equal: Optional[Callable[[Any, Any], bool]] = None) -> bool:
    """
    Store `value` under `key`, keeping the FIRST value on a collision.

    Returns True when the value was stored, False when an earlier, different
    value was already there and has been kept.

    Parameters
    ----------
    site : str
        What is being indexed -- a path, a table name, an arm. It goes into the
        message, because "duplicate accession" without a source is a report
        nobody can act on.
    keyname : str
        What the key IS ("accession", "sequence md5"). The message names the
        kind of key so a reader does not have to infer it from the value.
    strict : bool
        False (default) warns. True raises KeyCollision.
    collisions : list, optional
        Appended with (key, kept, dropped) for every real collision, so a
        caller can report a count once instead of one line per row.
    equal : callable, optional
        Equality test. Defaults to `==`. An equal re-insert is a no-op.

    Raises
    ------
    KeyCollision
        Only when strict=True and the key already holds a DIFFERENT value.
    """
    lg = logger or log
    if key in index:
        kept = index[key]
        same = equal(kept, value) if equal is not None else (kept == value)
        if same:
            return False                   # nothing to choose, nothing to say
        if collisions is not None:
            collisions.append((key, kept, value))
        msg = (f"{site}: {keyname} {key!r} appears more than once with "
               f"DIFFERENT records. One record per {keyname} is an invariant "
               f"here. The FIRST record is kept and the second is reported, "
               f"not merged and not substituted -- a last-wins index makes the "
               f"answer depend on file order and says nothing about it.")
        if strict:
            raise KeyCollision(msg)
        lg.warning("%s", msg)
        return False
    index[key] = value
    return True


def report_collisions(collisions: list, *, site: str, keyname: str = "accession",
                      logger: Optional[logging.Logger] = None) -> None:
    """One summary line for a whole file, after a loop of put_unique calls."""
    if not collisions:
        return
    lg = logger or log
    names = ", ".join(repr(k) for k, _, _ in collisions[:6])
    lg.warning(
        "%s: %d %s(s) appeared more than once with different records; the "
        "first was kept in each case: %s%s",
        site, len(collisions), keyname, names,
        " ..." if len(collisions) > 6 else "")
