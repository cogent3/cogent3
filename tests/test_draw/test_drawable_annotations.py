"""Plotly annotation behavior of plain and composed figures."""

from cogent3.draw.drawable import AnnotatedDrawable, Drawable


def test_add_annotation_preserves_order_and_existing_sequence():
    first = Drawable(layout={"annotations": ({"text": "initial"},)})
    second = Drawable()
    first.add_annotation({"text": "next"})
    second.add_annotation({"text": "independent"})
    assert [item["text"] for item in first.figure.layout.annotations] == ["initial", "next"]
    assert [item["text"] for item in second.figure.layout.annotations] == ["independent"]


def test_annotated_drawable_keeps_core_and_own_annotations_across_builds():
    core = Drawable()
    core.add_trace({"x": [1], "y": [1]})
    core.add_annotation({"text": "core"})
    composed = AnnotatedDrawable(core)
    composed.add_annotation({"text": "composed"})
    for _ in range(2):
        assert [item["text"] for item in composed.figure.layout.annotations] == ["core", "composed"]
    assert [item["text"] for item in core.figure.layout.annotations] == ["core"]
