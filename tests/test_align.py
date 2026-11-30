import pytest

from cogent3 import DNA
from cogent3.align.align import classic_align_pairwise, make_dna_scoring_dict


def test_align_empty_sequence():
    """Test that aligning an empty sequence with a non-empty sequence works."""
    S = make_dna_scoring_dict(10, -1, -8)
    empty_seq = DNA.make_seq(seq="")
    non_empty_seq = DNA.make_seq(seq="ATCG")

    # Should not raise an exception
    result = classic_align_pairwise(
        empty_seq,
        non_empty_seq,
        S,
        10,
        2,
        local=False,
        return_alignment=True,
    )

    # The alignment should contain the non-empty sequence
    assert result is not None
    # The score should be finite (not NaN or inf)
    assert isinstance(result, tuple)
    assert len(result) >= 2
    score = result[0]
    assert score == score  # not NaN
    assert score != float("inf")
    assert score != float("-inf")
