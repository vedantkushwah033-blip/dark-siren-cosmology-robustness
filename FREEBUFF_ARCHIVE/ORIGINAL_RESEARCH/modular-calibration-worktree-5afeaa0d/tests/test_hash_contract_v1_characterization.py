"""D4: characterise the CURRENT ("v1") canonical-hash contract without changing it.

Every assertion below pins behaviour that already exists. Some of it is exactly what a language-independent
canonical form (for example RFC 8785 JSON Canonicalization) would forbid, and is recorded here as an *explicit,
tested limitation* so that a future v2 contract is a deliberate, versioned change rather than an accident.
Nothing here is a claim that v1 is wrong for its present purpose (Python writes and Python verifies).
"""
from __future__ import annotations

import hashlib
import json
import math
import unicodedata

import pytest

from dark_siren_robustness import cell_execution as ce
from dark_siren_robustness import cell_ledger_store as store

IMPLEMENTATIONS = [pytest.param(ce.canonical_sha256, id="cell_execution"),
                   pytest.param(store._canonical_hash, id="cell_ledger_store")]


def test_the_two_independent_v1_implementations_agree_on_representative_values():
    samples = [{"a": 1, "b": [1.5, None, True], "c": {"x": "y"}}, [], {}, "text", 0, 1e300, -2.5e-12,
               {"gamma": -1.0, "arm": "A_catalogue_only", "replicate": 3}]
    for value in samples:
        assert ce.canonical_sha256(value) == store._canonical_hash(value)


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_v1_is_the_sha256_of_compact_sorted_ascii_json(digest):
    value = {"b": 2, "a": [1, 2.5, "é"]}
    expected = hashlib.sha256(b'{"a":[1,2.5,"\\u00e9"],"b":2}').hexdigest()
    assert digest(value) == expected


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_key_order_does_not_matter(digest):
    assert digest({"a": 1, "b": 2}) == digest({"b": 2, "a": 1})


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
@pytest.mark.parametrize("bad", [math.nan, math.inf, -math.inf])
def test_non_finite_numbers_are_rejected_not_hashed(digest, bad):
    with pytest.raises(ValueError):
        digest({"x": bad})


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_unsupported_types_fail_closed(digest):
    import numpy as np
    for value in ({"x": np.float32(1.0)}, {"x": np.int64(1)}, {"x": {1, 2}}, {"x": b"bytes"}):
        with pytest.raises(TypeError):
            digest(value)


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_numpy_float64_is_silently_a_python_float(digest):
    import numpy as np
    assert digest({"x": np.float64(1.0)}) == digest({"x": 1.0})  # float subclass: accepted, same identity


# ------------------------- known v1 limitations (documented, tested, deliberately not "fixed") -------------------
@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_integer_and_float_spellings_of_the_same_number_hash_differently(digest):
    assert digest({"gamma": 1}) != digest({"gamma": 1.0})  # 1 vs 1.0: a spelling change silently changes identity


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_negative_zero_is_distinct_from_zero(digest):
    assert digest({"gamma": -0.0}) != digest({"gamma": 0.0})


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_integer_object_keys_collide_with_their_string_form(digest):
    assert digest({1: "a"}) == digest({"1": "a"})  # json coerces keys: two different mappings share one hash


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_tuples_and_lists_are_indistinguishable(digest):
    assert digest({"x": (1, 2)}) == digest({"x": [1, 2]})


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_unicode_is_not_normalised(digest):
    composed, decomposed = "é", "é"
    assert unicodedata.normalize("NFC", decomposed) == composed
    assert digest({"name": composed}) != digest({"name": decomposed})  # visually identical text, different identity


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_limitation_key_order_is_by_code_point_not_by_utf16_code_unit(digest):
    """RFC 8785 sorts member names by UTF-16 code units; Python sorts by code point. They differ for astral keys."""
    astral, bmp_high = "\U0001F600", "￿"  # code point order: bmp_high < astral; UTF-16 order: astral < bmp_high
    ours = json.dumps({astral: 1, bmp_high: 2}, sort_keys=True, ensure_ascii=False)
    assert ours.index(bmp_high) < ours.index(astral)
    assert sorted([astral, bmp_high], key=lambda s: s.encode("utf-16-be")) == [astral, bmp_high]  # JCS order differs
    assert digest({astral: 1, bmp_high: 2}) == hashlib.sha256(
        json.dumps({astral: 1, bmp_high: 2}, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


@pytest.mark.parametrize("digest", IMPLEMENTATIONS)
def test_float_spelling_is_pythons_shortest_round_trip_repr(digest):
    """A language-independent contract must fix the number grammar; v1 inherits CPython's repr."""
    value = 0.1 + 0.2
    assert digest({"x": value}) == hashlib.sha256(('{"x":%s}' % repr(value)).encode()).hexdigest()
    assert repr(value) == "0.30000000000000004" and repr(1e22) == "1e+22" and repr(1e-7) == "1e-07"


def test_file_hash_is_over_raw_bytes_so_line_endings_matter(tmp_path):
    lf, crlf = tmp_path / "lf.txt", tmp_path / "crlf.txt"
    lf.write_bytes(b"a\nb\n")
    crlf.write_bytes(b"a\r\nb\r\n")
    assert ce.sha256_file(lf) == hashlib.sha256(b"a\nb\n").hexdigest()
    assert ce.sha256_file(lf) != ce.sha256_file(crlf)  # Windows checkouts with autocrlf would change file identity
