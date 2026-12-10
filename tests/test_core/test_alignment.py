import copy
import json
import os
import pathlib
import pickle
import re
import shutil
import types
from collections.abc import Mapping
from typing import Any
from warnings import catch_warnings, filterwarnings, simplefilter

import numpy
import pytest
from scinexus.deserialise import deserialise_object
from scinexus.misc import get_object_provenance

from cogent3 import (
    get_app,
    load_aligned_seqs,
    load_seq,
    load_unaligned_seqs,
    open_,
    set_storage_defaults,
)
from cogent3._version import __version__
from cogent3.core import alignment as c3_alignment
from cogent3.core import alphabet as c3_alphabet
from cogent3.core import moltype as c3_moltype
from cogent3.core import seq_storage as c3_seq_storage
from cogent3.core import sequence as c3_sequence
from cogent3.core import seqview as c3_seqview
from cogent3.core.annotation import Feature
from cogent3.core.annotation_db import GffAnnotationDb, load_annotations
from cogent3.core.info import Info
from cogent3.core.location import FeatureMap, LostSpan, Span
from cogent3.core.metadata import _NO_METADATA, MetaData
from cogent3.core.slice_record import SliceRecord
from cogent3.format.sequence import FastaWriter

try:
    import cogent3_h5seqs

    vers = tuple(int(v) for v in cogent3_h5seqs.__version__.split(".")[:3])
    if not (vers > (0, 6, 1)):
        raise ImportError  # noqa: TRY301

    has_hf_seqs = True
except ImportError:
    has_hf_seqs = False

try:
    import piqtree

    if piqtree.__version__ <= "0.5.0":
        msg = "piqtree version is too old"
        raise ImportError(msg)

    has_piqtree = True
except ImportError:
    has_piqtree = False


def close_dbs(*objs):
    for obj in objs:
        if not hasattr(obj, "has_annotation_db"):
            db = obj
        elif obj.has_annotation_db():
            db = obj.annotation_db
        else:
            continue

        db.close()


@pytest.fixture
def seq1():
    return "ACTG"


@pytest.fixture
def str_seqs_dict(moltype="dna"):
    if moltype == "dna":
        return {"seq1": "ACGT", "seq2": "GTTTGCA", "seq3": "ACGTACGT"}
    return None


@pytest.fixture
def arr_seqs_dict():
    return {
        "seq1": numpy.array([2, 1, 3, 0]),
        "seq2": numpy.array([3, 0, 0, 0, 3, 1, 2]),
        "seq3": numpy.array([2, 1, 3, 0, 2, 1, 3, 0]),
    }


@pytest.fixture
def dna_alphabet():
    moltype = c3_moltype.get_moltype("dna")
    return moltype.degen_gapped_alphabet


@pytest.fixture
def dna_moltype():
    return c3_moltype.get_moltype("dna")


@pytest.fixture
def dna_make_seq():
    return c3_moltype.get_moltype("dna").make_seq


@pytest.fixture
def rna_alphabet():
    moltype = c3_moltype.get_moltype("rna")
    return moltype.degen_gapped_alphabet


@pytest.fixture
def rna_moltype():
    return c3_moltype.get_moltype("rna")


@pytest.fixture
def dna_sd(str_seqs_dict: dict[str, str], dna_alphabet):
    return c3_seq_storage.SeqsData.from_seqs(data=str_seqs_dict, alphabet=dna_alphabet)


@pytest.fixture
def int_arr():
    return numpy.arange(17, dtype=numpy.uint8)


@pytest.fixture
def sdv_s2(dna_sd: c3_seq_storage.SeqsData) -> c3_seqview.SeqDataView:
    return dna_sd.get_view("seq2")


@pytest.fixture
def seqs():
    data = {"seq1": "AAAAAA", "seq2": "TTTT", "seq3": "ATTCCCC"}
    result = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    yield result
    close_dbs(result)


@pytest.fixture
def ragged_padded_dict():
    return {"a": "AAAAAA", "b": "AAA---", "c": "AAAA--"}


@pytest.fixture
def ragged_padded(ragged_padded_dict):
    return c3_alignment.make_unaligned_seqs(ragged_padded_dict, moltype="dna")


@pytest.fixture
def ragged():
    return c3_alignment.make_unaligned_seqs(
        {"a": "AAAAAA", "b": "AAA", "c": "AAAA"},
        moltype="dna",
    )


@pytest.fixture
def unordered():
    return c3_alignment.make_unaligned_seqs(
        {"a": "AAAAA", "c": "CCCCC"},
        moltype="dna",
    )


@pytest.fixture
def ordered1():
    return c3_alignment.make_unaligned_seqs(
        {"a": "AAAAA", "c": "CCCCC"},
        moltype="dna",
    )


@pytest.fixture
def ordered2():
    return c3_alignment.make_unaligned_seqs(
        {"c": "CCCCC", "a": "AAAAA"},
        moltype="dna",
    )


@pytest.fixture
def gb_db(DATA_DIR):
    db = load_annotations(path=DATA_DIR / "annotated_seq.gb")
    yield db
    db.close()


@pytest.fixture
def gff_db(DATA_DIR):
    db = load_annotations(path=DATA_DIR / "simple.gff")
    yield db
    db.close()


@pytest.fixture
def seqcoll_db(DATA_DIR):
    from cogent3.parse.fasta import iter_fasta_records

    # NOTE: using iter_fasta_records directly because the c elegans
    # file has a lower case sequence and the iter_fasta_records function
    # coerces by default

    fasta_path = DATA_DIR / "c_elegans_WS199_dna_shortened.fasta"
    data = dict(iter_fasta_records(fasta_path))
    seq_coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    seq_coll.annotation_db = load_annotations(
        path=DATA_DIR / "c_elegans_WS199_shortened_gff.gff3",
    )
    yield seq_coll
    close_dbs(seq_coll)


def make_typed(seq, data_type, moltype):
    if data_type is numpy.ndarray:
        seq = moltype.most_degen_alphabet().to_indices(seq)
    elif data_type is bytes:
        seq = seq.encode("utf-8")
    return seq


def test_seqs_data_construction(str_seqs_dict, dna_alphabet):
    """SeqsData can be constructed from a dict and alphabet, either directly or via from_seqs"""
    sd = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=dna_alphabet)
    assert isinstance(sd, c3_seq_storage.SeqsData)

    sd = c3_seq_storage.SeqsData.from_seqs(data=str_seqs_dict, alphabet=dna_alphabet)
    assert isinstance(sd, c3_seq_storage.SeqsData)


def test_seqs_data_construction_wrong_alphabet(str_seqs_dict, rna_alphabet):
    """SeqsData should raise ValueError if alphabet is incompatible with data"""
    with pytest.raises(c3_alphabet.AlphabetError):
        _ = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=rna_alphabet)


def test_seqs_data_default_attributes(dna_sd: c3_seq_storage.SeqsData):
    assert dna_sd.names == ("seq1", "seq2", "seq3")
    assert isinstance(dna_sd.alphabet, c3_alphabet.CharAlphabet)


@pytest.fixture(params=["SeqsData", "AlignedSeqsData"])
def builtin_storage_cls(request):
    return getattr(c3_seq_storage, request.param)


def make_builtin_storage(storage_cls, dna_alphabet):
    return storage_cls.from_seqs(
        data={"seq1": "ACGT", "seq2": "AC-T"},
        alphabet=dna_alphabet,
    )


def test_storage_metadata_is_shared_empty(builtin_storage_cls, dna_alphabet):
    store1 = make_builtin_storage(builtin_storage_cls, dna_alphabet)
    store2 = make_builtin_storage(builtin_storage_cls, dna_alphabet)
    assert store1.metadata == {}
    assert store1.metadata is store1.metadata
    assert store1.metadata is store2.metadata
    assert store1.metadata is _NO_METADATA


def test_storage_metadata_is_not_abstract():
    getter = c3_seq_storage.SeqsDataABC.metadata.fget
    assert not getattr(getter, "__isabstractmethod__", False)


def test_builtin_storage_path_is_none(builtin_storage_cls, dna_alphabet):
    store = make_builtin_storage(builtin_storage_cls, dna_alphabet)
    assert store.path is None


def test_storage_path_is_not_abstract():
    getter = c3_seq_storage.SeqsDataABC.path.fget
    assert not getattr(getter, "__isabstractmethod__", False)


def test_storage_metadata_is_read_only(builtin_storage_cls, dna_alphabet):
    store = make_builtin_storage(builtin_storage_cls, dna_alphabet)
    with pytest.raises(TypeError):
        store.metadata["status"] = "draft"


@pytest.mark.parametrize("seqid", ["seq1", "seq2"])
def test_seqs_data_view_repr_default(dna_sd: c3_seq_storage.SeqsData, seqid: str):
    seq = dna_sd.get_seq_str(seqid=seqid)
    got = dna_sd.get_view(seqid)
    expect = (
        f"SeqDataView(seqid='{seqid}', parent={seq}, slice_record={got.slice_record!r})"
    )
    assert repr(got) == expect


def test_seqs_data_view_repr_default_long(dna_alphabet):
    longseq = "CGATCGTAGTACGTGTCAAGTCTGAC"
    trunc = f"{longseq[:10]}...{longseq[-5:]}"

    d = {"long": longseq}
    sd = c3_seq_storage.SeqsData.from_seqs(data=d, alphabet=dna_alphabet)
    got = sd.get_view("long")
    expect = (
        f"SeqDataView(seqid='long', parent={trunc}, slice_record={got.slice_record!r})"
    )
    assert repr(got) == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2"])
@pytest.mark.parametrize("sliced", [False, True])
@pytest.mark.parametrize("step", [1, -1])
def test_seqs_data_view_copy(dna_alphabet, seqid, sliced, step):
    seq1 = "ATGTTCTC"
    seq2 = "ATGAACTCATT"
    start, stop = 2, 6
    data = {"seq1": seq1, "seq2": seq2}

    sd = c3_seq_storage.SeqsData(data=data, alphabet=dna_alphabet)
    sdv = sd.get_view(seqid)
    sliced_sdv = sdv[start:stop:step]
    copied_sdv = sliced_sdv.copy(sliced=sliced)

    assert copied_sdv.str_value == data[seqid][start:stop:step]


@pytest.mark.parametrize("seqid", ["seq1", "seq2"])
def test_seqs_data_get_seq_view(str_seqs_dict, dna_alphabet, seqid):
    sd = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=dna_alphabet)
    seq = str_seqs_dict[seqid]
    parent_len = len(seq)
    got = sd.get_view(seqid)
    assert isinstance(got, c3_seqview.SeqDataView)
    assert got.parent == sd
    assert got.seqid == seqid
    assert got.parent_len == parent_len


@pytest.mark.parametrize("seq", ["seq1", "seq2"])
@pytest.mark.parametrize("start", [None, 0, 1])
@pytest.mark.parametrize("stop", [None, 3, 4])
def test_seqs_data_get_seq_str(str_seqs_dict, dna_alphabet, seq, start, stop):
    # slicing should be tested in test_get_seq_array
    expect = str_seqs_dict[seq][start:stop]
    sd = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=dna_alphabet)
    got = sd.get_seq_str(seqid=seq, start=start, stop=stop)
    assert expect == got


def test_seqs_data_get_seq_str_empty(dna_sd: c3_seq_storage.SeqsData):
    with pytest.raises(TypeError):
        dna_sd.get_seq_str()


def test_seqs_data_names(str_seqs_dict, dna_alphabet):
    expect = str_seqs_dict.keys()
    sd = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=dna_alphabet)
    got = sd.names
    # returns iterator
    assert list(got) == list(expect)


@pytest.fixture(params=["str_seqs_dict", "arr_seqs_dict"])
def seqs_dicts(request):
    return request.getfixturevalue(request.param)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3"])
def test_seqs_data_seq_lengths(seqs_dicts, dna_alphabet, seqid):
    sd = c3_seq_storage.SeqsData(data=seqs_dicts, alphabet=dna_alphabet)
    expect = len(seqs_dicts[seqid])
    got = sd.get_seq_length(seqid)
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3"])
def test_seqs_data_get_seq_array(arr_seqs_dict, dna_alphabet, seqid):
    expect = arr_seqs_dict[seqid]
    sd = c3_seq_storage.SeqsData(data=arr_seqs_dict, alphabet=dna_alphabet)
    got = sd.get_seq_array(seqid=seqid)
    assert numpy.array_equal(got, expect)


def test_seqs_data_get_seq_bytes(dna_sd: c3_seq_storage.SeqsData):
    # getting seqid and slicing tested in test_get_seq_str
    got = dna_sd.get_seq_bytes(seqid="seq1")
    assert isinstance(got, bytes)


@pytest.mark.parametrize("seq", ["seq1", "seq2"])
def test_seqs_data_getitem_str(dna_sd, seq):
    got = dna_sd[seq]
    assert isinstance(got, c3_seqview.SeqDataView)
    assert got.parent == dna_sd
    assert got.seqid == seq


@pytest.mark.parametrize("idx", [0, 1])
def test_seqs_data_getitem_int(str_seqs_dict, dna_sd, idx):
    got = dna_sd[idx]
    assert isinstance(got, c3_seqview.SeqDataView)
    assert got.parent == dna_sd
    assert got.seqid == list(str_seqs_dict)[idx]


def test_seqs_data_getitem_raises(dna_sd):
    invalid_index = ["this", "shouldn't", "work"]
    with pytest.raises(NotImplementedError):
        _ = dna_sd[invalid_index]


def test_seqs_data_to_alphabet():
    ASCII = c3_moltype.ASCII.alphabet
    DNA = c3_moltype.DNA.degen_gapped_alphabet
    RNA = c3_moltype.RNA.degen_gapped_alphabet
    seqs = c3_seq_storage.SeqsData(
        data={"a": "AAA", "b": "TTT", "c": "CCC"},
        alphabet=ASCII,
    )
    dna_seqs = seqs.to_alphabet(DNA)

    assert dna_seqs.get_seq_str(seqid="b") == "TTT"
    assert dna_seqs.alphabet == DNA

    rna_seqs = dna_seqs.to_alphabet(RNA)
    assert rna_seqs.get_seq_str(seqid="b") == "UUU"
    assert rna_seqs.alphabet == RNA


def test_seqs_data_to_alphabet_invalid():
    ASCII = c3_moltype.ASCII.alphabet
    DNA = c3_moltype.DNA.degen_gapped_alphabet
    seqs = c3_seq_storage.SeqsData(
        data={"a": "AAA", "b": "TTT", "c": "LLL"},
        alphabet=ASCII,
    )
    with pytest.raises(c3_alphabet.AlphabetError):
        _ = seqs.to_alphabet(DNA)


@pytest.mark.parametrize(
    "index",
    [
        slice(1, 3, None),
        slice(None, 2, None),
        slice(3, None, None),
        slice(0, 10, None),
        slice(None, None, 2),
        slice(None),
    ],
)
def test_seq_data_view_slice_returns_self(seq1: str, index: slice, dna_alphabet):
    sdv = c3_seqview.SeqDataView(
        parent=seq1,
        seqid="seq1",
        alphabet=dna_alphabet,
        parent_len=len(seq1),
        slice_record=SliceRecord(parent_len=len(seq1)),
    )
    got = sdv[index]
    assert isinstance(got, c3_seqview.SeqDataView)


# SeqDataView tests for value properties
@pytest.mark.parametrize("start", [None, 0, 1, 4, -1, -4])
@pytest.mark.parametrize("stop", [None, 0, 1, 4, -1, -4])
@pytest.mark.parametrize("step", [None, 1, 2, 3, -1, -2, -3])
def test_seq_data_view_value(str_seqs_dict: dict, dna_alphabet, start, stop, step):
    seq = "seq2"
    expect = str_seqs_dict[seq][start:stop:step]
    sd = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=dna_alphabet)
    # Get SeqDataView on seq
    sdv = sd.get_view(seq)
    sdv2 = sdv[start:stop:step]
    got = sdv2.str_value
    assert got == expect


@pytest.mark.parametrize("rev", [False, True])
def test_seq_data_view_to_rich_dict(rev):
    data = {"seq1": "ACGG", "seq2": "CGCA", "seq3": "CCG-"}
    alpha = c3_moltype.DNA.degen_gapped_alphabet
    sd = c3_seq_storage.SeqsData(data=data, alphabet=alpha)
    sdv = sd.get_view("seq1")
    sdv = sdv[::-1] if rev else sdv
    got = sdv.to_rich_dict()
    expect = {
        "init_args": {
            "seqid": "seq1",
            "parent": sdv.str_value,
            "parent_len": len(sdv.str_value),
            "alphabet": alpha.to_rich_dict(),
            "slice_record": sdv.slice_record.to_rich_dict(),
        },
        "type": get_object_provenance(sdv),
        "version": __version__,
    }

    assert got == expect


@pytest.mark.parametrize("start", [None, 0, 1, 4, -1, -4])
@pytest.mark.parametrize("stop", [None, 0, 1, 4, -1, -4])
@pytest.mark.parametrize("step", [None, 1, 2, 3, -1, -2, -3])
def test_seqs_data_array_value(arr_seqs_dict: dict, dna_alphabet, start, stop, step):
    seq = "seq2"
    expect = arr_seqs_dict[seq][start:stop:step]
    sd = c3_seq_storage.SeqsData(data=arr_seqs_dict, alphabet=dna_alphabet)
    # Get SeqDataView on seq
    sdv = sd.get_view(seq)
    got = sdv.array_value[start:stop:step]
    assert numpy.array_equal(got, expect)


@pytest.mark.parametrize("start", [None, 0, 1, 4, -1, -4])
@pytest.mark.parametrize("stop", [None, 0, 1, 4, -1, -4])
@pytest.mark.parametrize("step", [None, 1, 2, 3, -1, -2, -3])
def test_seqs_data_bytes_value(str_seqs_dict: dict, dna_alphabet, start, stop, step):
    seq = "seq2"
    expect = str_seqs_dict[seq][start:stop:step]
    expect = expect.encode("utf8")
    sd = c3_seq_storage.SeqsData(data=str_seqs_dict, alphabet=dna_alphabet)
    # Get SeqDataView on seq
    sdv = sd.get_view(seq)
    got = sdv.bytes_value[start:stop:step]
    assert expect == got


# SeqDataView tests for special methods that access "value" properties
def test_array(sdv_s2: c3_seqview.SeqDataView):
    expect = sdv_s2.array_value
    got = numpy.array(sdv_s2)
    assert numpy.array_equal(expect, got)


def test_bytes(sdv_s2: c3_seqview.SeqDataView):
    expect = sdv_s2.bytes_value
    got = bytes(sdv_s2)
    assert expect == got


# tests of SequenceCollection and Alignment constructor utility function


@pytest.mark.parametrize(
    ("mk_cls", "cls"),
    [
        (c3_alignment.make_unaligned_seqs, c3_alignment.SequenceCollection),
        (c3_alignment.make_aligned_seqs, c3_alignment.Alignment),
    ],
)
@pytest.mark.parametrize("moltype", ["dna", "rna", "protein", "protein_with_stop"])
def test_make_seqs(moltype, mk_cls, cls):
    """SequenceCollection and Alignment constructor functions should handle
    dict/list/set as input"""
    # dict of strings
    data = {"a": "AGGCCC", "b": "AGAAAA"}
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)

    # dict of arrays
    data = {"a": numpy.array([0, 2, 1, 3, 2, 3]), "b": numpy.array([0, 2, 1, 3, 2, 1])}
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)

    # list of str
    data = ["AGGCCC", "AGAAAA"]
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)
    assert got.num_seqs == 2

    # set of str
    data = {"AGGCCC", "AGAAAA"}
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)
    assert got.num_seqs == 2

    # list of array
    data = [numpy.array([0, 2, 1, 3, 2, 3]), numpy.array([0, 2, 1, 3, 2, 1])]
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)

    # list(name: seq) pairs
    data = [["seq1", "AGGCCC"], ["seq2", "AGAAAA"]]
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)

    # tuples
    data = [("seq1", "AGGCCC"), ("seq2", "AGAAAA")]
    got = mk_cls(data, moltype=moltype)
    assert isinstance(got, cls)


def _add_x(name):
    return f"{name}_x"


@pytest.mark.parametrize(
    ("mk_cls", "cls"),
    [
        (c3_alignment.make_unaligned_seqs, c3_seq_storage.SeqsData),
        (c3_alignment.make_aligned_seqs, c3_seq_storage.AlignedSeqsData),
    ],
)
def test_make_seqs_label_to_name(mk_cls, cls, dna_alphabet):
    """SequenceCollection and Alignment constructor functions should convert names
    using label_to_name function if provided"""
    # for data as a dict
    data = {"a": "AGGCCC", "b": "AGAAAA"}
    got = mk_cls(data, moltype="dna", label_to_name=_add_x)
    assert list(got.names) == ["a_x", "b_x"]

    # for data as a SeqsData object
    data = cls.from_seqs(data=data, alphabet=dna_alphabet)
    got = mk_cls(data, moltype="dna", label_to_name=_add_x)
    assert list(got.names) == ["a_x", "b_x"]


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "data",
    [
        [["a", "AGGCCC"], ["b", "AGAAAA"]],
        [
            c3_moltype.DNA.make_seq(seq="AGGCCC", name="a"),
            c3_moltype.DNA.make_seq(seq="AGAAAA", name="b"),
        ],
    ],
)
def test_make_seqs_label_to_name_applied_once(mk_cls, data):
    """label_to_name is applied once to pairs and Sequence inputs"""
    got = mk_cls(data, moltype="dna", label_to_name=_add_x)
    assert list(got.names) == ["a_x", "b_x"]


def _rc_annotated_input(naming):
    a = c3_moltype.DNA.make_seq(seq="ACGTTGCA", name="a")
    b = c3_moltype.DNA.make_seq(seq="ACGGACGG", name="b")
    a.add_feature(biotype="exon", name="e1", spans=[(1, 4)])
    if naming == "dict_key":
        return {"z": a.rc(), "y": b}, {}
    label_to_name = _add_x if naming == "label_to_name" else None
    return [a.rc(), b], {"label_to_name": label_to_name}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize("naming", ["unchanged", "label_to_name", "dict_key"])
@pytest.mark.parametrize("flip_collection", [False, True])
def test_make_seqs_renamed_rc_seq_keeps_strand(mk_cls, naming, flip_collection):
    """a reverse complemented Sequence keeps its strand when renamed"""
    data, kwargs = _rc_annotated_input(naming)
    coll = mk_cls(data, moltype="dna", **kwargs)
    if flip_collection:
        coll = coll.rc()
    seq = coll.get_seq(coll.names[0])
    assert seq.parent_coordinates()[-1] == (1 if flip_collection else -1)
    assert [str(f.get_slice()) for f in seq.get_features(name="e1")] == ["CGT"]


@pytest.mark.parametrize("loader", [load_unaligned_seqs, load_aligned_seqs])
def test_load_seqs_label_to_name_applied_once(DATA_DIR, loader):
    got = loader(DATA_DIR / "brca1.fasta", moltype="dna", label_to_name=_add_x)
    assert got.names[:2] == ("FlyingFox_x", "DogFaced_x")


def test_load_seq_label_to_name_applied_once(DATA_DIR):
    got = load_seq(DATA_DIR / "brca1.fasta", moltype="dna", label_to_name=_add_x)
    assert got.name == "FlyingFox_x"


def test_load_seq_genbank_label_to_name_keeps_annotations(DATA_DIR):
    got = load_seq(DATA_DIR / "annotated_seq.gb", moltype="dna", label_to_name=_add_x)
    assert got.name == "AE017341_x"
    assert len(list(got.get_features(biotype="CDS"))) == 2


def test_load_unaligned_glob_genbank_label_to_name_keeps_annotations(
    DATA_DIR, tmp_path
):
    shutil.copy(DATA_DIR / "annotated_seq.gb", tmp_path / "annotated_seq.gb")
    got = load_unaligned_seqs(tmp_path / "*.gb", moltype="dna", label_to_name=_add_x)
    assert got.names == ("AE017341_x",)
    assert len(list(got.get_features(biotype="CDS"))) == 2


def _first_char(name):
    return name[:1]


def _raise_value_error(name):
    msg = "error from label_to_name"
    raise ValueError(msg)


_SEQ_AB = c3_moltype.DNA.make_seq(seq="AAAA", name="ab")
_SEQ_AC = c3_moltype.DNA.make_seq(seq="CCCC", name="ac")
_SEQ_A1 = c3_moltype.DNA.make_seq(seq="AAAA", name="a")
_SEQ_A2 = c3_moltype.DNA.make_seq(seq="CCCC", name="a")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("data", "label_to_name", "match"),
    [
        ({"ab": "AAAA", "ac": "CCCC"}, _first_char, "'a' from labels 'ab', 'ac'"),
        ([["ab", "AAAA"], ["ac", "CCCC"]], _first_char, "'a' from labels 'ab', 'ac'"),
        ([_SEQ_AB, _SEQ_AC], _first_char, "'a' from labels 'ab', 'ac'"),
        ([["a", "AAAA"], ["a", "CCCC"]], None, "'a' from labels 'a', 'a'"),
        ([_SEQ_A1, _SEQ_A2], None, "'a' from labels 'a', 'a'"),
        ({_SEQ_A1, _SEQ_A2}, None, "'a' from labels 'a', 'a'"),
        (
            ["AAAA", c3_moltype.DNA.make_seq(seq="CCCC", name="seq_0")],
            None,
            "'seq_0' from label 'seq_0' and an automatically assigned name",
        ),
    ],
)
def test_make_seqs_duplicate_names_raise(mk_cls, data, label_to_name, match):
    """sequences that end up with the same name raise rather than being dropped"""
    with pytest.raises(ValueError, match=re.escape(match)):
        mk_cls(data, moltype="dna", label_to_name=label_to_name)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_pairs_label_to_name_error_not_hidden(mk_cls):
    """an error raised by label_to_name reaches the caller"""
    with pytest.raises(ValueError, match="error from label_to_name"):
        mk_cls(
            [["a", "AAAA"], ["b", "CCCC"]],
            moltype="dna",
            label_to_name=_raise_value_error,
        )


_ADD_SEQS_ALN = c3_alignment.make_aligned_seqs(
    {"x": "AC-T", "y": "GGCC"}, moltype="dna"
)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("new_seqs", "bad_type"),
    [
        (["ACGT"], "list"),
        (_ADD_SEQS_ALN, "Alignment"),
        ({"z": c3_moltype.DNA.make_seq(seq="ACGT", name="z")}, "DnaSequence"),
        ({"z": _ADD_SEQS_ALN.seqs["x"]}, "Aligned"),
        ({"z": 1234}, "int"),
    ],
)
def test_add_seqs_invalid_type_raises(mk_cls, new_seqs, bad_type):
    coll = mk_cls({"a": "AAAA", "b": "CCCC"}, moltype="dna")
    with pytest.raises(TypeError, match=bad_type):
        coll.add_seqs(new_seqs)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(("name", "bad_type"), [(1, "int"), (b"z", "bytes")])
def test_add_seqs_name_not_str_raises(mk_cls, name, bad_type):
    coll = mk_cls({"a": "AAAA", "b": "CCCC"}, moltype="dna")
    with pytest.raises(TypeError, match=f"name.+{bad_type}"):
        coll.add_seqs({name: "GGGG"})


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_add_seqs_array_wrong_dtype_raises(mk_cls):
    coll = mk_cls({"a": "AAAA", "b": "CCCC"}, moltype="dna")
    new_seq = numpy.array([0, 1, 2, 3], dtype=numpy.int64)
    with pytest.raises(TypeError, match=r"int64.+uint8"):
        coll.add_seqs({"z": new_seq})


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "new_seq",
    [
        numpy.array(1, dtype=numpy.uint8),
        numpy.zeros((2, 4), dtype=numpy.uint8),
    ],
)
def test_add_seqs_array_not_1d_raises(mk_cls, new_seq):
    coll = mk_cls({"a": "AAAA", "b": "CCCC"}, moltype="dna")
    with pytest.raises(ValueError, match="1-dimensional"):
        coll.add_seqs({"z": new_seq})


_ADD_SEQS_DNA_ALN = c3_alignment.make_aligned_seqs(
    {"a": "AAACTT", "b": "CCCGTT"}, moltype="dna"
)


@pytest.mark.parametrize(
    "aln",
    [
        _ADD_SEQS_DNA_ALN[1:4],
        _ADD_SEQS_DNA_ALN[::2],
        _ADD_SEQS_DNA_ALN[1:4].rc(),
        _ADD_SEQS_DNA_ALN.rc()[1:4],
    ],
)
def test_add_seqs_sliced_alignment_raises(aln):
    with pytest.raises(ValueError, match="sliced alignment"):
        aln.add_seqs({"z": "GGGTTA"})


@pytest.mark.parametrize(
    "aln",
    [
        _ADD_SEQS_DNA_ALN,
        _ADD_SEQS_DNA_ALN[:],
        _ADD_SEQS_DNA_ALN.rc(),
        _ADD_SEQS_DNA_ALN[::-1],
    ],
)
def test_add_seqs_full_width_alignment(aln):
    got = aln.add_seqs({"z": "GGGTTA"})
    assert got.names == ("a", "b", "z")


def test_add_seqs_deepcopied_slice():
    sub = _ADD_SEQS_DNA_ALN[1:4].deepcopy()
    got = sub.add_seqs({"z": "GGG"})
    assert got.to_dict() == {"a": "AAC", "b": "CCG", "z": "GGG"}


def test_add_seqs_rna_to_dna():
    coll = c3_alignment.make_unaligned_seqs({"a": "AAAA"}, moltype="dna")
    got = coll.add_seqs({"z": "acgu"})
    assert got.to_dict() == {"a": "AAAA", "z": "ACGT"}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "new_seq",
    ["acgt", b"ACGT", numpy.array([2, 1, 3, 0], dtype=numpy.uint8)],
)
def test_add_seqs_accepted_types(mk_cls, new_seq):
    coll = mk_cls({"a": "AAAA"}, moltype="dna")
    got = coll.add_seqs(types.MappingProxyType({"z": new_seq}))
    assert got.to_dict() == {"a": "AAAA", "z": "ACGT"}


def _a_to_z(name):
    return name.replace("a", "z")


_SEQ_A = c3_moltype.DNA.make_seq(seq="ACGT", name="a")
_SEQ_B = c3_moltype.DNA.make_seq(seq="GGCC", name="b")
_ALN_AB = c3_alignment.make_aligned_seqs({"a": "AC-T", "b": "GGCC"}, moltype="dna")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("data", "label_to_name", "expect"),
    [
        ({"z": _SEQ_A, "b": _SEQ_B}, None, {"z": "ACGT", "b": "GGCC"}),
        ([_SEQ_A, _SEQ_B], _a_to_z, {"z": "ACGT", "b": "GGCC"}),
        (
            {"z": _ALN_AB.seqs["a"], "b": _ALN_AB.seqs["b"]},
            None,
            {"z": "AC-T", "b": "GGCC"},
        ),
    ],
)
def test_make_seqs_renaming_one_keeps_others(mk_cls, data, label_to_name, expect):
    """sequences that keep their names stay when another is renamed"""
    got = mk_cls(data, moltype="dna", label_to_name=label_to_name)
    assert got.names == ("z", "b")
    assert got.to_dict() == expect


def test_add_seqs_renaming_one_keeps_others():
    coll = c3_alignment.make_unaligned_seqs({"b": "GGCC"}, moltype="dna")
    got = coll.add_seqs({"z": "ACGT", "c": "CCCC"})
    assert got.names == ("b", "z", "c")
    assert got.to_dict() == {"b": "GGCC", "z": "ACGT", "c": "CCCC"}


def test_add_seqs_to_renamed_keeps_all():
    coll = c3_alignment.make_unaligned_seqs({"z": _SEQ_A}, moltype="dna")
    got = coll.add_seqs({"b": "GGCC", "c": "CCCC"})
    assert got.names == ("z", "b", "c")
    assert got.to_dict() == {"z": "ACGT", "b": "GGCC", "c": "CCCC"}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("renamer", "new_seqs"),
    [
        (None, {"a": "GGGG"}),
        (str.upper, {"A": "GGGG"}),
    ],
)
def test_add_seqs_existing_name_raises(mk_cls, renamer, new_seqs):
    """a new sequence under a name already in the collection raises"""
    coll = mk_cls({"a": "AAAA", "b": "CCCC"}, moltype="dna")
    if renamer:
        coll = coll.renamed_seqs(renamer)
    with pytest.raises(ValueError, match="already exist"):
        coll.add_seqs(new_seqs)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_add_seqs_existing_name_replaced_when_not_unique(mk_cls):
    coll = mk_cls({"a": "AAAA", "b": "CCCC"}, moltype="dna")
    got = coll.add_seqs({"a": "GGGG"}, force_unique_keys=False)
    assert got.to_dict() == {"a": "GGGG", "b": "CCCC"}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_rename_onto_existing_name_raises(mk_cls):
    with pytest.raises(ValueError, match="Not all derived names"):
        mk_cls({"z": _SEQ_A, "a": "CCCC"}, moltype="dna")


@pytest.mark.parametrize("loader", [load_unaligned_seqs, load_aligned_seqs])
def test_load_seqs_repeated_label_raises(tmp_path, loader):
    path = tmp_path / "dup.fasta"
    path.write_text(">a\nAAAA\n>a\nCCCC\n>b\nGGGG\n")
    with pytest.raises(ValueError, match=re.escape("'a' from labels 'a', 'a'")):
        loader(path, moltype="dna")


@pytest.mark.parametrize("loader", [load_unaligned_seqs, load_aligned_seqs])
def test_load_seqs_label_to_name_clash_names_labels(tmp_path, loader):
    path = tmp_path / "x.fasta"
    path.write_text(">ab\nAAAA\n>ac\nCCCC\n")
    with pytest.raises(ValueError, match=re.escape("'a' from labels 'ab', 'ac'")):
        loader(path, moltype="dna", label_to_name=_first_char)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_raises(mk_cls):
    """cannot construct SequenceCollection or Alignment from a string"""
    data = "AGTCCTGA"
    with pytest.raises(NotImplementedError):
        mk_cls(data, moltype="dna")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_no_seqs(mk_cls):
    """cannot construct SequenceCollection or Alignment from an empty dict"""
    data = {}
    with pytest.raises(ValueError):
        mk_cls(data, moltype="dna")


@pytest.mark.parametrize(
    ("mk_cls", "seqs_data_cls"),
    [
        (c3_alignment.make_unaligned_seqs, c3_seq_storage.SeqsData),
        (c3_alignment.make_aligned_seqs, c3_seq_storage.AlignedSeqsData),
    ],
)
def test_make_seqs_incompatible_moltype(mk_cls, seqs_data_cls, dna_alphabet):
    """SequenceCollection and Alignment constructor functions should raise an error
    if the provided moltype is incompatible with the alphabet of the seqs data"""

    data = {"a": "AGGCCC", "b": "AGAAAA"}
    seqs_data = seqs_data_cls.from_seqs(data=data, alphabet=dna_alphabet)

    with pytest.raises(ValueError):
        _ = mk_cls(seqs_data, moltype="rna")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_from_list_generates_correct_names(mk_cls):
    """SequenceCollection/Alignment init from list of sequences should use indices as keys"""
    seqs = ["TTTTT", "CCCCC", "GGGGG"]
    a = mk_cls(seqs, moltype="dna")
    assert str(a.seqs["seq_0"]) == "TTTTT"
    assert str(a.seqs["seq_1"]) == "CCCCC"
    assert str(a.seqs["seq_2"]) == "GGGGG"
    assert a.names == ("seq_0", "seq_1", "seq_2")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_from_pairs(mk_cls):
    """SequenceCollection/Alignment init from list of (key,val) pairs should work correctly"""
    seqs = [["a", "AAA"], ["t", "TTT"], ["c", "CCC"]]
    a = mk_cls(seqs, moltype="dna")
    assert str(a.seqs["a"]) == "AAA"
    assert str(a.seqs["t"]) == "TTT"
    assert str(a.seqs["c"]) == "CCC"
    assert a.names == ("a", "t", "c")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_from_sequences(mk_cls):
    """SequenceCollection and Alignment constructor functions can be provided with
    a list of Sequence objects"""
    # if no names, they should be generated via the standard naming convention,
    # seq_0, seq_1, etc.
    seq1 = c3_moltype.DNA.make_seq(seq="AC")
    seq2 = c3_moltype.DNA.make_seq(seq="AC")
    coll = mk_cls([seq1, seq2], moltype="dna")
    assert isinstance(coll, c3_alignment.CollectionBase)
    assert coll.names == ("seq_0", "seq_1")

    # if the sequences have names, they should be used
    seq1 = c3_moltype.DNA.make_seq(seq="AC", name="seq1")
    seq2 = c3_moltype.DNA.make_seq(seq="AC", name="seq2")
    coll = mk_cls([seq1, seq2], moltype="dna")
    assert isinstance(coll, c3_alignment.CollectionBase)
    assert coll.names == ("seq1", "seq2")

    # if the data dict has different names to the seq names,
    # the names from data should be used
    coll = mk_cls({"s1": seq1, "s2": seq2}, moltype="dna")
    assert isinstance(coll, c3_alignment.CollectionBase)
    assert coll.names == ("s1", "s2")
    assert coll.get_seq("s1") == seq1


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("seq_name", "parent_name"),
    [("seq_1", "parent_1"), ("seq_2", "parent_2")],
)
def test_make_seqs_renamed_seqs(mk_cls, seq_name, parent_name, dna_alphabet):
    # the parent_name should persist from sequence object to SequenceCollection
    seq_view_1 = c3_sequence.SeqView(
        parent="AAAA",
        parent_len=4,
        seqid="parent_1",
        alphabet=dna_alphabet,
    )
    seq_view_2 = c3_sequence.SeqView(
        parent="TTTT",
        parent_len=4,
        seqid="parent_2",
        alphabet=dna_alphabet,
    )

    seq_1 = c3_moltype.DNA.make_seq(seq=seq_view_1, name="seq_1")
    seq_2 = c3_moltype.DNA.make_seq(seq=seq_view_2, name="seq_2")

    seqs = mk_cls([seq_1, seq_2], moltype="dna")
    assert set(seqs.names) == {"seq_1", "seq_2"}
    assert seqs.get_seq(seq_name)._seq.seqid == parent_name


@pytest.mark.parametrize(
    ("mk_cls", "data_cls"),
    [
        (c3_alignment.make_unaligned_seqs, c3_seq_storage.SeqsData),
        (c3_alignment.make_aligned_seqs, c3_seq_storage.AlignedSeqsData),
    ],
)
@pytest.mark.parametrize("name", ["a", "b"])
def test_parent_coordinates_with_offset(mk_cls, data_cls, name, dna_alphabet):
    """SequenceCollection and Alignment constructor functions should handle
    offset argument"""
    data = {"a": "AGGCCC", "b": "AGAAAA"}
    offset = {"a": 1, "b": 2}
    seqs = mk_cls(data, moltype="dna", offset=offset)
    got = seqs.seqs[name]
    expect = (name, offset[name], len(data[name]) + offset[name], 1)
    assert got.parent_coordinates(apply_offset=True, seq_coords=True) == expect

    # if data is a SeqsData object, this should fail
    data = data_cls.from_seqs(data=data, alphabet=c3_moltype.DNA.degen_gapped_alphabet)
    with pytest.raises(ValueError):
        _ = mk_cls(data, moltype="dna", offset=offset)

    # if provided with sequence objects with offsets, they should be propogated
    seq_view_1 = c3_sequence.SeqView(
        parent="AAAA",
        parent_len=4,
        alphabet=dna_alphabet,
        offset=1,
    )
    seq_view_2 = c3_sequence.SeqView(
        parent="TTTT",
        parent_len=4,
        alphabet=dna_alphabet,
        offset=2,
    )
    seq_1 = c3_moltype.DNA.make_seq(seq=seq_view_1, name="seq_1")
    seq_2 = c3_moltype.DNA.make_seq(seq=seq_view_2, name="seq_2")

    seqs = mk_cls([seq_1, seq_2], moltype="dna")

    offsets = {"seq_1": 1, "seq_2": 2}
    name = "seq_1"
    assert seqs.storage.offset == offsets
    got = seqs.seqs[name]
    expect = (name, offsets[name], len(seq_1) + offsets[name], 1)
    assert got.parent_coordinates(apply_offset=True, seq_coords=True) == expect

    name = "seq_2"
    got = seqs.seqs[name]
    expect = (name, offsets[name], len(seq_2) + offsets[name], 1)
    assert got.parent_coordinates(apply_offset=True, seq_coords=True) == expect


@pytest.mark.parametrize(
    "mk_cls",
    [
        c3_alignment.make_unaligned_seqs,
        c3_alignment.make_aligned_seqs,
    ],
)
@pytest.mark.parametrize("name", ["a", "b"])
def test_made_seq_offset(mk_cls, name):
    data = {"a": "AGGCCC", "b": "AGAAAA"}
    offset = {"a": 1, "b": 2}
    coll = mk_cls(data, moltype="dna", offset=offset)
    sv = coll.storage.get_view(name)
    # this is the slice offset
    assert sv.offset == 0
    s = coll.seqs[name]
    _, start, stop, _ = s.parent_coordinates(seq_coords=True, apply_offset=True)
    # this is the annotation and slice offset
    assert start == offset[name]
    assert stop == len(s) + offset[name]


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_seqs_invalid_chars(mk_cls):
    data = {"seq1": "AGT1CCT", "seq2": "AGT$CCC"}
    with pytest.raises(c3_alphabet.AlphabetError):
        mk_cls(data, moltype="dna")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_names_is_tuple(mk_cls):
    """expected to be a list"""
    seqs = mk_cls({"a": b"AAAAA", "b": b"TTTTT"}, moltype="dna")
    assert isinstance(seqs.names, tuple)
    assert seqs.names == ("a", "b")


def test_sequence_collection_init_ordered(ordered1, ordered2):
    """SequenceCollection should iterate over seqs correctly even if ordered"""
    first = ordered1
    sec = ordered2

    assert first.names == ("a", "c")
    assert sec.names == ("c", "a")


@pytest.mark.parametrize("load_cls", [load_aligned_seqs, load_unaligned_seqs])
def test_sequence_collection_source(load_cls):
    """.source exists if load seqs given a filename"""
    path = pathlib.Path("data/brca1.fasta")
    seqs = load_cls(path, moltype="dna")
    assert seqs.source == str(path)


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_init_ambig(collection_maker):
    """SequenceCollection and Alignment should tolerate ambiguous chars"""
    _ = collection_maker({"s0": "AAA", "s1": "CCC"}, moltype="dna")
    _ = collection_maker({"s0": "ANS", "s1": "CWC"}, moltype="dna")
    _ = collection_maker({"s0": "A-A", "s1": "CC-"}, moltype="dna")
    _ = collection_maker({"s0": "A?A", "s1": "CC-"}, moltype="dna")


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_iter_seqs_ragged_padded(
    ragged_padded_dict,
    collection_maker,
):
    """SequenceCollection.iter_seqs() method should support reordering of seqs"""
    coll = collection_maker(ragged_padded_dict, moltype="dna")
    seqs = list(coll.iter_seqs())
    assert list(map(str, seqs)) == ["AAAAAA", "AAA---", "AAAA--"]
    seqs = list(coll.iter_seqs(seq_order=["b", "a", "a"]))
    assert list(map(str, seqs)) == ["AAA---", "AAAAAA", "AAAAAA"]
    assert str(seqs[1]) == str(seqs[2])
    assert str(seqs[0]) == str(coll.seqs["b"])


def test_sequence_collection_iter_seqs_ragged(ragged):
    """SequenceCollection iter_seqs() method should support reordering of seqs"""
    seqs = list(ragged.iter_seqs())
    assert seqs == ["AAAAAA", "AAA", "AAAA"]
    seqs = list(ragged.iter_seqs(seq_order=["b", "a", "a"]))
    assert seqs == ["AAA", "AAAAAA", "AAAAAA"]
    assert seqs[1] == seqs[2]
    assert seqs[0] == ragged.seqs["b"]


def test_sequence_collection_iter_seqs_renamed(ragged_padded_dict):
    """SequenceCollection iter_seqs() method should support renaming of seqs"""
    coll = c3_alignment.make_unaligned_seqs(ragged_padded_dict, moltype="dna")
    renamed = coll.renamed_seqs(renamer=lambda x: f"seq_{x}")
    seqs = list(renamed.iter_seqs())
    assert seqs == ["AAAAAA", "AAA---", "AAAA--"]


@pytest.mark.parametrize(
    ("data", "expect"),
    [
        (
            {
                "ENSMUSG00000056468": "GCCAGGGGGAAAAGGGAGAA",
                "ENSMUSG00000039616": "GCCCTTCAAATTT",
            },
            "2x dna seqcollection: (ENSMUSG00000056468[GCCAGGGGGAAAAGGGAGAA], ENSMUSG00000039616[GCCCTTCAAATTT])",
        ),
        (
            {
                "ENSMUSG00000039616": "GCCCTTCAAATTT",
                "ENSMUSG00000056468": "GCCAGGGGGAAAAGGGAGAA",
            },
            "2x dna seqcollection: (ENSMUSG00000039616[GCCCTTCAAATTT], ENSMUSG00000056468[GCCAGGGGGAAAAGGGAGAA])",
        ),
        ({"a": "TCGAT"}, "1x dna seqcollection: (a[TCGAT])"),
        ({"a": "TCGAT" * 2}, "1x dna seqcollection: (a[TCGATTCGAT])"),
        ({"a": "", "b": ""}, "2x dna seqcollection: (a[], b[])"),
        (
            {"a": "AA", "b": "CC", "c": "GG", "d": "TT"},
            "4x dna seqcollection: (a[AA], b[CC], c[GG], ...)",
        ),
    ],
)
def test_sequence_collection_repr(data, expect):
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    assert repr(seqs) == expect


def test_sequence_collection_repr_truncates_at_num_pos():
    seqs = c3_alignment.make_unaligned_seqs(
        {"a": "ACGT" * 30, "b": "TTTT" * 30},
        moltype="dna",
    )
    assert (
        repr(seqs) == f"2x dna seqcollection: (a[{'ACGT' * 15}...], b[{'T' * 60}...])"
    )


def test_sequence_collection_repr_uses_policy():
    seqs = c3_alignment.make_unaligned_seqs(
        {"a": "ACGTACGT", "b": "TTTTTTTT"},
        moltype="dna",
    )
    seqs.set_repr_policy(num_pos=4)
    assert repr(seqs) == "2x dna seqcollection: (a[ACGT...], b[TTTT...])"


def test_sequence_collection_repr_uses_environ(monkeypatch):
    monkeypatch.setenv("COGENT3_ALIGNMENT_REPR_POLICY", "num_pos=4")
    seqs = c3_alignment.make_unaligned_seqs(
        {"a": "ACGTACGT", "b": "TTTTTTTT"},
        moltype="dna",
    )
    assert repr(seqs) == "2x dna seqcollection: (a[ACGT...], b[TTTT...])"


def test_sequence_collection_set_wrap_affects_repr_html():
    """the wrap argument affects the number of columns"""
    # indirectly tested via counting number of occurrences of 'class="label"'
    seqs = c3_alignment.make_unaligned_seqs(
        {"a": "AAAAA", "b": "AAA--"},
        moltype="dna",
    )
    orig = seqs._repr_html_()
    seqs.set_repr_policy(wrap=3)  # break alignment into 2
    got = seqs._repr_html_()
    token = 'class="label"'
    assert got.count(token) == 2 * orig.count(token)

    # using environment variable
    env_name = "COGENT3_ALIGNMENT_REPR_POLICY"
    os.environ[env_name] = "wrap=2"
    seqs = c3_alignment.make_unaligned_seqs(
        {"a": "AAAAA", "b": "AAA--"},
        moltype="dna",
    )
    got = seqs._repr_html_()
    os.environ.pop(env_name, None)
    assert got.count(token) == 3 * orig.count(token)


def test_sequence_collection_repr_html_applies_policy(seqs):
    # tests repr policy has been successfully applied
    seqs.set_repr_policy(num_seqs=2)
    got = seqs._repr_html_()
    assert got.count("</tr>") == 3
    seqs.set_repr_policy(num_seqs=3)
    got = seqs._repr_html_()
    assert got.count("</tr>") == 4
    seqs.set_repr_policy(num_seqs=seqs.num_seqs)
    got = seqs._repr_html_()
    assert got.count("</tr>") == seqs.num_seqs + 1


def test_sequence_collection_repr_html_correct_num_seqs(seqs):
    # tests _repr_html_ displays correct number of sequences
    got = seqs._repr_html_()
    seq_lens = numpy.array([len(seqs.seqs[name]) for name in seqs.names])
    assert (
        f"{seqs.num_seqs} x {{min={seq_lens.min()}, median={numpy.median(seq_lens)}, max={seq_lens.max()}}}"
        in got.splitlines()[-2]
    )


def test_sequence_collection_set_repr_policy_no_input(seqs):
    """repr_policy should remain unchanged"""
    seqs.set_repr_policy(num_seqs=None, num_pos=None)
    assert seqs._repr_policy == {
        "num_seqs": 10,
        "num_pos": 60,
        "ref_name": "longest",
        "wrap": 60,
    }


@pytest.mark.parametrize(
    ("kwargs", "err"),
    [
        ({"num_seqs": "foo"}, TypeError),
        ({"num_pos": 4.2}, TypeError),
        ({"ref_name": "blah"}, ValueError),
        ({"wrap": 3.1}, TypeError),
        ({"num_seqs": 0}, ValueError),
        ({"num_pos": 0}, ValueError),
        ({"wrap": -1}, ValueError),
        ({"num_seqs": 5, "num_pos": 0}, ValueError),
        ({"num_pos": 5, "wrap": 0}, ValueError),
        ({"num_seqs": 5, "ref_name": "blah"}, ValueError),
        ({"num_seqs": 5, "num_pos": 40, "wrap": "foo"}, TypeError),
    ],
)
def test_sequence_collection_set_repr_policy_invalid_input(seqs, kwargs, err):
    """repr_policy should remain unchanged"""
    with pytest.raises(err):
        seqs.set_repr_policy(**kwargs)
    assert seqs._repr_policy == {
        "num_seqs": 10,
        "num_pos": 60,
        "ref_name": "longest",
        "wrap": 60,
    }


def test_sequence_collection_set_repr_policy_valid_input(seqs):
    """repr_policy should be set to new values"""
    seqs.set_repr_policy(num_seqs=5, num_pos=40, ref_name="seq1", wrap=10)
    assert seqs._repr_policy == {
        "num_seqs": 5,
        "num_pos": 40,
        "ref_name": "seq1",
        "wrap": 10,
    }


def test_sequence_collection_repr_policy_reaches_member_seq(seqs):
    seqs.set_repr_policy(num_pos=5, wrap=7)
    got = seqs.seqs[seqs.names[0]]
    assert got._repr_policy == {"num_pos": 5, "wrap": 7}


def test_sequence_collection_repr_policy_reaches_iterated_seqs(seqs):
    seqs.set_repr_policy(num_pos=5, wrap=7)
    got = {seq._repr_policy["num_pos"] for seq in seqs.seqs}
    assert got == {5}


def test_sequence_collection_repr_policy_default_reaches_member_seq(seqs):
    got = seqs.seqs[seqs.names[0]]
    assert got._repr_policy == {"num_pos": 60, "wrap": 60}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "sample",
    [["a"], ["b"], ["c"], ["a", "b"], ["a", "c"], ["b", "c"]],
)
def test_sequence_collection_take_seqs(ragged_padded_dict, mk_cls, sample):
    """take_seqs should return new SequenceCollection/Alignment with selected seqs."""
    orig = mk_cls(ragged_padded_dict, moltype="dna")
    subset = orig.take_seqs(sample)
    assert subset.names == tuple(sample)
    assert subset.num_seqs == len(sample)
    # should be able to negate
    neg_subset = orig.take_seqs(sample, negate=True)
    assert neg_subset.names == tuple(name for name in orig.names if name not in sample)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_rc(mk_cls):
    data = {"a": "ACGT", "b": "CGTA", "c": "TTTT"}
    orig = mk_cls(data, moltype="dna")
    rc_seqs = orig.rc().take_seqs(["a", "b"])
    got = rc_seqs.to_dict()
    expect = {"a": "ACGT", "b": "TACG"}
    assert got == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_str(ragged_padded_dict, mk_cls):
    """string arg to SequenceCollection take_seqs should work."""
    orig = mk_cls(ragged_padded_dict, moltype="dna")
    subset = orig.take_seqs("a")
    assert subset.names == ("a",)
    assert subset.num_seqs == 1

    # should be able to negate
    neg_subset = orig.take_seqs("a", negate=True)
    assert neg_subset.names == ("b", "c")
    assert neg_subset.num_seqs == 2


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_metadata(ragged_padded_dict, mk_cls):
    """take_seqs should preserve metadata"""
    orig = mk_cls(
        ragged_padded_dict,
        moltype="dna",
        metadata={"key": "value"},
    )
    subset = orig.take_seqs(list("ab"))
    assert set(subset.metadata) == set(orig.metadata)


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_moltype(ragged_padded_dict, collection_maker):
    """take_seqs should preserve the MolType"""
    orig = collection_maker(ragged_padded_dict, moltype="dna")
    subset = orig.take_seqs(list("ab"))
    assert set(subset.moltype) == set(orig.moltype)


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_empty_names(
    ragged_padded_dict,
    collection_maker,
):
    """take_seqs should raise ValueError if no seqs are selected."""
    orig = c3_alignment.make_unaligned_seqs(ragged_padded_dict, moltype="dna")
    with pytest.raises(ValueError):
        _ = orig.take_seqs([])


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_wrong_name(
    ragged_padded_dict,
    collection_maker,
):
    """take_seqs should raise ValueError if no seqs are selected."""
    orig = c3_alignment.make_unaligned_seqs(ragged_padded_dict, moltype="dna")
    with pytest.raises(ValueError):
        _ = orig.take_seqs(["a", "mouse"])


@pytest.mark.parametrize(
    "renamers",
    [(), (str.upper,), (str.upper, _add_x)],
    ids=["none", "upper", "upper_then_x"],
)
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_take_seqs_copy_annotations(gff_db, mk_cls, renamers):
    data = {"test_seq": "ACGT--", "test_seq2": "CGTTTA"}
    seq_coll = mk_cls(data, moltype="dna", annotation_db=gff_db)
    seq_coll.annotation_db = gff_db
    seq_coll = _apply_renamers(seq_coll, renamers)
    seq1_name, seq2_name = seq_coll.names
    # if copy annotations is true, only the annotations for the selected seqs should be copied
    just_seq2 = seq_coll.take_seqs(names=seq2_name, copy_annotations=True)
    assert len(just_seq2.annotation_db) == 1

    # if copy annotations is false, the annotation db should be the same as original
    just_seq1 = seq_coll.take_seqs(names=seq1_name, copy_annotations=False)
    assert just_seq1.annotation_db == gff_db
    close_dbs(just_seq1, just_seq2, seq_coll)


def test_sequence_collection_num_seqs():
    """SequenceCollection.num_seqs should count seqs."""
    data = {"seq1": "ACGU", "seq2": "CGUA", "seq3": "CCGU"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="rna")
    assert seqs.num_seqs == 3


@pytest.mark.parametrize("index", [(0, "seq1"), (1, "seq2"), (2, "seq3")])
def test_sequence_collection_getitem(seqs, index):
    got1 = seqs.seqs[index[0]]
    got2 = seqs.seqs[index[1]]

    assert isinstance(got1, c3_sequence.Sequence)
    assert isinstance(got2, c3_sequence.Sequence)
    assert got1 == got2


# Functions for testing SequenceCollection methods that accept a function as an argument
def is_long(x):
    return len(x) > 10


def is_med(x):
    return len(str(x).replace("-", "")) > 3


def is_any(x):
    return len(x) > 0


def test_sequence_collection_get_seq_names_if(ragged_padded):
    """SequenceCollection.get_seq_names_if should return names of seqs where f(row) is True"""

    assert ragged_padded.get_seq_names_if(is_long) == []
    assert ragged_padded.get_seq_names_if(is_med) == ["a", "c"]
    assert ragged_padded.get_seq_names_if(is_med, negate=True) == ["b"]
    assert ragged_padded.get_seq_names_if(is_any) == ["a", "b", "c"]
    assert ragged_padded.get_seq_names_if(is_any, negate=True) == []


def test_sequence_collection_take_seqs_if(ragged_padded):
    """SequenceCollection take_seqs_if should return seqs where f(seq) is True"""

    with pytest.raises(ValueError):
        ragged_padded.take_seqs_if(is_long)
    with pytest.raises(ValueError):
        ragged_padded.take_seqs_if(is_any, negate=True)
    got = ragged_padded.take_seqs_if(is_any)
    assert got.names == ragged_padded.names
    assert got.num_seqs == ragged_padded.num_seqs
    assert isinstance(
        ragged_padded.take_seqs_if(is_med),
        c3_alignment.SequenceCollection,
    )

    got = ragged_padded.take_seqs_if(is_med, negate=True)
    assert got.names == ("b",)
    assert got.num_seqs == 1


def test_sequence_collection_to_dict():
    """SequenceCollection.to_dict should return dict of strings (not obj)"""
    data = {"seq1": "GATTTT", "seq2": "GATC??"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    assert seqs.to_dict() == data
    for i in list(seqs.to_dict().values()):
        assert isinstance(i, str)


def test_sequence_collection_get_seq():
    """SequenceCollection.get_seq should return specified seq"""
    data = {"seq1": "GATTTT", "seq2": "GATC??"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    assert seqs.get_seq("seq1") == "GATTTT"
    with pytest.raises(KeyError):
        seqs.get_seq("seqx")


def _apply_renamers(coll, renamers):
    for renamer in renamers:
        coll = coll.renamed_seqs(renamer)
    return coll


@pytest.mark.parametrize("by_index", [False, True])
@pytest.mark.parametrize(
    ("renamers", "name"),
    [((), "a"), ((str.upper,), "A"), ((str.upper, _add_x), "A_x")],
    ids=["none", "upper", "upper_then_x"],
)
@pytest.mark.parametrize(
    ("mk_cls", "data"),
    [
        (
            c3_alignment.make_unaligned_seqs,
            {"a": "AAACCCGGGAAT", "b": "AAACCCGGGAAT"},
        ),
        (
            c3_alignment.make_aligned_seqs,
            {"a": "AA-ACCCGGGAAT", "b": "AAACCCGGGAAT-"},
        ),
    ],
)
def test_get_seq_copy_annotations(mk_cls, data, renamers, name, by_index):
    db = GffAnnotationDb()
    db.add_feature(seqid="a", biotype="gene", name="ga", spans=[(102, 106)])
    db.add_feature(seqid="b", biotype="gene", name="gb", spans=[(0, 3)])
    coll = mk_cls(data, moltype="dna", offset={"a": 100}, annotation_db=db)
    coll = _apply_renamers(coll, renamers)
    got = coll.get_seq(0 if by_index else name, copy_annotations=True)
    assert got.annotation_offset == 100
    assert got.annotation_db is not coll.annotation_db
    assert len(got.annotation_db) == 1
    assert [str(f.get_slice()) for f in got.get_features(name="ga")] == ["ACCC"]
    got.add_feature(biotype="gene", name="new", spans=[(0, 2)])
    assert len(coll.annotation_db) == 2
    member = coll.get_seq(name)
    assert [str(f.get_slice()) for f in member.get_features(name="ga")] == ["ACCC"]
    close_dbs(got, coll)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_get_seq_copy_annotations_not_first_seqid(mk_cls):
    db = GffAnnotationDb()
    db.add_feature(seqid="a", biotype="gene", name="ga", spans=[(0, 3)])
    db.add_feature(seqid="b", biotype="exon", name="eb", spans=[(2, 6)])
    coll = mk_cls(
        {"a": "AAACCCGGGAAT", "b": "TTTGGGCCCAAT"}, moltype="dna", annotation_db=db
    )
    expect = [(f.biotype, f.name) for f in coll.get_seq("b").get_features()]
    got = coll.get_seq("b", copy_annotations=True)
    assert (
        [(f.biotype, f.name) for f in got.get_features()] == expect == [("exon", "eb")]
    )
    close_dbs(got, coll)


def _db_state(db):
    records = sorted(
        (r["seqid"], r["biotype"], r["name"]) for r in db.get_records_matching()
    )
    names = {
        table: [tuple(r) for r in db.db.execute(f"SELECT id, name FROM {table}")]
        for table in ("seqids", "biotypes", "sources")
    }
    return records, names


@pytest.fixture
def external_db():
    # zzz is another species, added first so seqid and biotype ids differ
    db = GffAnnotationDb()
    db.add_feature(seqid="zzz", biotype="CDS", name="g_zzz", spans=[(0, 3)])
    db.add_feature(seqid="a", biotype="gene", name="g_a", spans=[(0, 3)])
    db.add_feature(seqid="b", biotype="exon", name="g_b", spans=[(2, 6)])
    yield db
    db.close()


@pytest.mark.parametrize("start_db", [False, True], ids=["no_db", "empty_db"])
@pytest.mark.parametrize(
    "renamers",
    [(), (str.upper,), (str.upper, _add_x)],
    ids=["none", "upper", "upper_then_x"],
)
@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_copy_annotations_renamed(external_db, mk_cls, renamers, start_db):
    kwargs = {"annotation_db": GffAnnotationDb()} if start_db else {}
    coll = mk_cls({"a": "AAACCCGGGT", "b": "TTTGGGCCCA"}, moltype="dna", **kwargs)
    coll = _apply_renamers(coll, renamers)
    before = _db_state(external_db)
    coll.copy_annotations(external_db)
    name_a, name_b = coll.names
    got = {n: [f.name for f in coll.get_seq(n).get_features()] for n in coll.names}
    assert got == {name_a: ["g_a"], name_b: ["g_b"]}
    assert {r["seqid"] for r in coll.annotation_db.get_records_matching()} == {
        "a",
        "b",
    }
    assert _db_state(external_db) == before
    close_dbs(coll)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_copy_annotations_renamed_ignores_new_names(mk_cls):
    # the db's A and B are other sequences, not the renamed a and b
    db = GffAnnotationDb()
    db.add_feature(seqid="A", biotype="gene", name="other_A", spans=[(0, 3)])
    db.add_feature(seqid="B", biotype="gene", name="other_B", spans=[(0, 3)])
    coll = mk_cls({"a": "AAACCCGGGT", "b": "TTTGGGCCCA"}, moltype="dna")
    coll = coll.renamed_seqs(str.upper)
    coll.copy_annotations(db)
    assert not coll.has_annotation_db()
    db.close()


def _member_view(coll, view):
    if view == "coll_rc":
        return coll.rc().get_seq("a")
    seq = coll.get_seq("a")
    if view == "seq_rc":
        return seq.rc()
    if view == "slice_then_reverse":
        return seq[1:][::-1]
    return seq[view]


@pytest.mark.parametrize(
    ("mk_cls", "data"),
    [
        (
            c3_alignment.make_unaligned_seqs,
            {"a": "AAACCCGGGAAT", "b": "AAACCCGGGAAT"},
        ),
        (
            c3_alignment.make_aligned_seqs,
            {"a": "AA-ACCCGGGAAT", "b": "AAACCCGGGAAT-"},
        ),
    ],
)
@pytest.mark.parametrize("offset", [0, 100])
@pytest.mark.parametrize(
    ("view", "expect"),
    [
        ("coll_rc", "ACCC"),
        ("seq_rc", "ACCC"),
        (slice(None, None, 2), "AC"),
        (slice(None, 0, -1), "ACCC"),
        (slice(None, None, -2), "CC"),
        ("slice_then_reverse", "ACCC"),
    ],
)
def test_member_view_features_with_offset(mk_cls, data, offset, view, expect):
    db = GffAnnotationDb()
    db.add_feature(
        seqid="a", biotype="gene", name="ga", spans=[(offset + 2, offset + 6)]
    )
    coll = mk_cls(data, moltype="dna", offset={"a": offset}, annotation_db=db)
    member = _member_view(coll, view)
    assert [str(f.get_slice()) for f in member.get_features(name="ga")] == [expect]
    close_dbs(coll)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_partial_feature_before_offset_on_reversed_member(mk_cls):
    data = {"a": "AAACCCGGGAAT", "b": "AAACCCGGGAAT"}
    db = GffAnnotationDb()
    db.add_feature(seqid="a", biotype="gene", name="ga", spans=[(95, 104)])
    coll = mk_cls(data, moltype="dna", offset={"a": 100}, annotation_db=db)
    fwd = coll.get_seq("a").get_features(name="ga", allow_partial=True)
    rev = coll.rc().get_seq("a").get_features(name="ga", allow_partial=True)
    assert [str(f.get_slice()) for f in fwd] == ["AAAC"]
    assert [str(f.get_slice()) for f in rev] == ["AAAC"]
    close_dbs(coll)


@pytest.fixture
def gap_ambig_seqs():
    return {"s1": "ATGRY?", "s2": "T-AG??"}


@pytest.mark.parametrize("rced", [False, True])
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_degap(mk_cls, gap_ambig_seqs, rced):
    """SequenceCollection.degap should strip gaps from each seq"""

    expect = {"s1": "RYCAT", "s2": "CTA"} if rced else {"s1": "ATGRY", "s2": "TAG"}
    seqs = mk_cls(gap_ambig_seqs, moltype="dna")
    seqs = seqs.rc() if rced else seqs
    # Test normal case
    degapped = seqs.degap()
    got = degapped.to_dict()
    assert got == expect

    # Test empty sequences case
    empty_seqs = mk_cls({"empty1": "", "empty2": ""}, moltype="dna")
    empty_seqs = empty_seqs.degap()
    got_empty = empty_seqs.to_dict()
    expect_empty = {"empty1": "", "empty2": ""}
    assert got_empty == expect_empty


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_degap_metadata(mk_cls, gap_ambig_seqs):
    """.degap should preserve metadata"""
    aln = mk_cls(gap_ambig_seqs, moltype="dna")
    aln.metadata.path = "blah"
    got = aln.degap()
    assert got.metadata.path == "blah"


def test_alignment_degap_sliced(gap_ambig_seqs):
    """degap should apply slice_record to alignment"""
    aln = c3_alignment.make_aligned_seqs(gap_ambig_seqs, moltype="dna")
    sliced = aln[:3]
    got = sliced.degap()
    expect = {"s1": "ATG", "s2": "TA"}
    assert got.to_dict() == expect

    # ATGRY?
    # T-AG??
    #  * * *
    sliced = aln[1::2]
    got = sliced.degap()
    expect = {"s1": "TR", "s2": "G"}
    assert got.to_dict() == expect

    sliced = aln[::-1]
    got = sliced.degap()
    expect = {"s1": "YRGTA", "s2": "GAT"}


def test_get_degapped_relative_to():
    """should remove all columns with a gap in sequence with given name"""
    aln = c3_alignment.make_aligned_seqs(
        [
            ["name1", "-AC-DEFGHI---"],
            ["name2", "XXXXXXXXXXXXX"],
            ["name3", "YYYY-YYYYYYYY"],
            ["name4", "-KL---MNPR---"],
        ],
        moltype="protein",
    )
    expect = dict(
        [
            ["name1", "ACDEFGHI"],
            ["name2", "XXXXXXXX"],
            ["name3", "YY-YYYYY"],
            ["name4", "KL--MNPR"],
        ],
    )
    result = aln.get_degapped_relative_to("name1")
    assert result.to_dict() == expect

    with pytest.raises(ValueError):
        aln.get_degapped_relative_to("nameX")


def test_get_degapped_relative_to_no_or_all_gaps():
    """should handle case where no gaps are present in reference
    or when the reference is all gaps"""
    aln = c3_alignment.make_aligned_seqs(
        [
            ["name1", "-AC-DEFGHI---"],
            ["name2", "XXXXXXXXXXXXX"],
            ["name3", "YYYY-YYYYYYYY"],
            ["name4", "-------------"],
        ],
        moltype="protein",
    )
    expect = dict(
        [
            ["name1", "-AC-DEFGHI---"],
            ["name2", "XXXXXXXXXXXXX"],
            ["name3", "YYYY-YYYYYYYY"],
            ["name4", "-------------"],
        ],
    )
    got = aln.get_degapped_relative_to("name2").to_dict()
    assert got == expect

    got = aln.get_degapped_relative_to("name4").to_dict()
    assert got == {"name1": "", "name2": "", "name3": "", "name4": ""}


@pytest.mark.parametrize("rc", [False, True])
def test_get_degapped_relative_to_sliced(rc):
    aln = c3_alignment.make_aligned_seqs(
        [
            ["name1", "-AC-TTT"],
            ["name2", "AAAAAA-"],
            ["name3", "YYYY-YY"],
            ["name4", "-AC---G"],
        ],
        moltype="dna",
    )
    sliced = aln[:5].rc() if rc else aln[:5]
    expect = dict(
        [
            ["name1", "ACT"],
            ["name2", "AAA"],
            ["name3", "YY-"],
            ["name4", "AC-"],
        ],
    )
    expect = (
        {name: aln.moltype.complement(seq[::-1]) for name, seq in expect.items()}
        if rc
        else expect
    )
    result = sliced.get_degapped_relative_to("name1")
    assert result.to_dict() == expect


def test_get_degapped_relative_to_metadata():
    """should remove all columns with a gap in sequence with given name
    while preserving metadata"""
    aln = c3_alignment.make_aligned_seqs(
        [
            ["name1", "-AC-DEFGHI---"],
            ["name2", "XXXXXX--XXXXX"],
            ["name3", "YYYY-YYYYYYYY"],
            ["name4", "-KL---MNPR---"],
        ],
        moltype="protein",
        metadata={"key": "foo"},
    )
    c3_alignment.make_aligned_seqs(
        [
            ["name1", "ACDEFGHI"],
            ["name2", "XXXX--XX"],
            ["name3", "YY-YYYYY"],
            ["name4", "KL--MNPR"],
        ],
        moltype="protein",
        metadata={"key": "bar"},
    )
    gdrt = aln.get_degapped_relative_to("name1")
    assert gdrt.metadata["key"] == "foo"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_fasta(mk_cls):
    """SequenceCollection and Alignment should return correct FASTA string"""
    data = {"seq_0": "AAA", "seq_1": "CCC"}
    seqs = mk_cls(data, moltype="dna")
    assert seqs.to_fasta() == ">seq_0\nAAA\n>seq_1\nCCC\n"
    assert seqs.to_fasta(block_size=2) == ">seq_0\nAA\nA\n>seq_1\nCC\nC\n"

    data = {"seq_0": "GCATGCAT", "seq_1": "TCAGACGT"}
    seqs = mk_cls(data, moltype="dna")
    assert seqs.to_fasta() == ">seq_0\nGCATGCAT\n>seq_1\nTCAGACGT\n"
    assert seqs.to_fasta(block_size=4) == ">seq_0\nGCAT\nGCAT\n>seq_1\nTCAG\nACGT\n"
    assert seqs.to_fasta(block_size=3) == ">seq_0\nGCA\nTGC\nAT\n>seq_1\nTCA\nGAC\nGT\n"


def test_sequence_collection_is_ragged(ragged, ragged_padded):
    """SequenceCollection is_ragged should return true if ragged alignment"""
    assert ragged.is_ragged()
    assert not ragged_padded.is_ragged()


def test_sequence_collection_ragged(ragged):
    assert [ragged.seqs[name] for name in ragged.names] == [
        "AAAAAA",
        "AAA",
        "AAAA",
    ]


def test_to_phylip():
    """SequenceCollection should return PHYLIP string format correctly"""
    data = {
        "seq_0": "ACDEFGHIKLMNPQRSTUVWY-",
        "seq_1": "ACDEFGHIKLMNPQRSUUVWF-",
        "seq_2": "ACDEFGHIKLMNPERSKUVWC-",
        "seq_3": "ACNEFGHIKLMNPQRS-UVWP-",
    }
    align_norm = c3_alignment.make_aligned_seqs(data, moltype="protein")

    assert (
        align_norm.to_phylip()
        == """4  22\nseq_0     ACDEFGHIKLMNPQRSTUVWY-\nseq_1     ACDEFGHIKLMNPQRSUUVWF-\nseq_2     ACDEFGHIKLMNPERSKUVWC-\nseq_3     ACNEFGHIKLMNPQRS-UVWP-\n"""
    )


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("gc", "seqs"),
    [
        (1, ("TCCTGA", "GATTT?")),
        (1, ("ACGTAA---", "ACGAC----", "ACGCAATGA")),
        (2, ("GATTTT", "TCCAGG")),
    ],
)
def test_sequence_collection_has_terminal_stop_true(gc, seqs, mk_cls):
    data = {f"s{i}": s for i, s in enumerate(seqs)}
    seq_coll = mk_cls(data, moltype="dna")
    assert seq_coll.has_terminal_stop(gc=gc)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("gc", "seqs"),
    [(1, ("TCCTCA", "GATTTT")), (2, ("GATTTT", "TCCCGG")), (1, ("CCTCA", "ATTTT"))],
)
def test_sequence_collection_has_terminal_stop_false(gc, seqs, mk_cls):
    data = {f"s{i}": s for i, s in enumerate(seqs)}
    seq_coll = mk_cls(data, moltype="dna")
    assert not seq_coll.has_terminal_stop(gc=gc)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_has_terminal_stop_strict(mk_cls):
    data = {f"s{i}": s for i, s in enumerate(("CCTCA", "ATTTT"))}
    seq_coll = mk_cls(data, moltype="dna")
    with pytest.raises(c3_alphabet.AlphabetError):
        seq_coll.has_terminal_stop(gc=1, strict=True)


@pytest.mark.parametrize(
    ("mk_cls", "expect"),
    [
        (c3_alignment.make_unaligned_seqs, {"seq1": "DS", "seq2": "DSS"}),
        (c3_alignment.make_aligned_seqs, {"seq1": "DS-", "seq2": "DSS"}),
    ],
)
def test_get_translation_trim_stop(mk_cls, expect):
    data = {"seq1": "GATTCCTAG", "seq2": "GATTCCTCC"}
    seqs = mk_cls(data, moltype="dna")
    got = seqs.get_translation(trim_stop=True)
    assert got.to_dict() == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize("seq", ["ATG---NTT", "ATGCAY"])
def test_get_translation_ambigs(mk_cls, seq):
    data = {"s1": seq}
    expect = "M-X" if "-" in seq else "MX"
    seqs = mk_cls(data, moltype="dna")
    got = seqs.get_translation(incomplete_ok=True)
    assert str(got.seqs["s1"]) == expect
    with pytest.raises(c3_alphabet.AlphabetError):
        # ambiguity codes raise an exception unless explicitly allowed
        _ = seqs.get_translation(incomplete_ok=False)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_translation_raises(mk_cls):
    """should raise error if self.moltype is not a nucleic acid"""
    data = {"seq1": "PAR", "seq2": "PQR"}
    seqs = mk_cls(data, moltype="protein")
    with pytest.raises(c3_moltype.MolTypeError):
        _ = seqs.get_translation(trim_stop=True)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "seqs",
    [
        {"seq1": "GATTTT", "seq2": "GATC??"},
        {"seq1": "GAT---", "seq2": "GATCTT"},
        {"seq1": "GAT-T-", "seq2": "GATCTT"},
        {"seq1": "GATTTT", "seq2": "?GATCT"},
    ],
)
def test_get_translation(seqs, mk_cls):
    """SequenceCollection.get_translation translates each seq"""
    seqs = mk_cls(seqs, moltype="dna")
    got = seqs.get_translation(incomplete_ok=True)
    assert got.num_seqs == 2
    assert got.moltype == c3_moltype.PROTEIN


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_translation_renamed(seqs, mk_cls):
    seqs = mk_cls({"s1": "GATTTT", "s2": "GATCTT"}, moltype="dna")
    renamed = seqs.renamed_seqs(lambda x: f"{x}_renamed")
    got = renamed.get_translation(incomplete_ok=True)
    assert got.names == ("s1_renamed", "s2_renamed")


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_translation_with_stop(mk_cls):
    data = {"seq1": "?GATAG", "seq2": "GATTAG"}
    seqs = mk_cls(data, moltype="dna")
    got = seqs.get_translation(incomplete_ok=True, include_stop=True, trim_stop=False)
    assert got.to_dict() == {"seq1": "X*", "seq2": "D*"}
    assert got.moltype == c3_moltype.PROTEIN_WITH_STOP


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_translation_non_div_3(mk_cls):
    data = {"seq1": "?GATCTA", "seq2": "GATTAGG"}
    seqs = mk_cls(data, moltype="dna")
    got = seqs.get_translation(incomplete_ok=True, include_stop=True)
    assert got.to_dict() == {"seq1": "XS", "seq2": "D*"}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "data",
    [{"seq1": "GATTTT", "seq2": "GATC??"}, {"seq1": "GAT---", "seq2": "?GATCT"}],
)
def test_get_translation_error(data, mk_cls):
    seqs = mk_cls(data, moltype="dna")
    with pytest.raises(TypeError):
        seqs.get_translation()


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "data",
    [
        {"seq1": "GATTTT", "seq2": "GATCTT"},
        {"seq1": "GAT---", "seq2": "GGATCT"},
        {"seq1": "GATTTT", "seq2": "?GATCT"},
        {"seq1": "GATTTT", "seq2": "GATC??"},
        {"seq1": "GAT-T-", "seq2": "GATCTT"},
    ],
)
def test_get_translation_metadata(data, mk_cls):
    """SequenceCollection.get_translation preserves metadata"""
    seqs = mk_cls(data, moltype="dna", metadata={"key": "value"})
    got = seqs.get_translation(incomplete_ok=True)
    assert got.metadata["key"] == "value"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_translation_incomplete(mk_cls):
    """get translation works on incomplete codons"""
    data = {"seq1": "GATN--", "seq2": "?GATCT"}
    seqs = mk_cls(data, moltype="dna")
    got = seqs.get_translation(incomplete_ok=True)
    assert got.to_dict() == {"seq1": "DX", "seq2": "XS"}
    with pytest.raises(c3_alphabet.AlphabetError):
        _ = seqs.get_translation(incomplete_ok=False)


@pytest.mark.parametrize(
    ("gc", "seqs"),
    [
        (1, ("--AT-CTGA", "GATAAATT?")),
        (1, ("ACGTGA---", "ACGAC----", "ACGCAATGA")),
        (1, ("CCTCA-", "ATTTTA")),
        (2, ("GATTTT", "TCCAGG")),
    ],
)
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_trim_stop_codons(gc, seqs, mk_cls):
    data = {f"s{i}": s for i, s in enumerate(seqs)}

    expect = {}
    for k, v in data.items():
        if "-" in v or mk_cls == c3_alignment.make_aligned_seqs:
            v = re.sub("(TGA|AGG)(?=[-]*$)", "---", v)
        else:
            v = re.sub("(TGA|AGG)", "", v)
        expect[k] = v
    seqs = mk_cls(data, moltype="dna")
    got = seqs.trim_stop_codons(gc=gc).to_dict()

    assert got == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    ("gc", "seqs"),
    [(1, ("T-CTGC", "GATAA?")), (2, ("GATTTT", "TCCCGG")), (1, ("CCTGC", "GATAA"))],
)
def test_trim_stop_codons_no_stop(gc, seqs, mk_cls):
    data = {f"s{i}": s for i, s in enumerate(seqs)}
    seqs = mk_cls(data, moltype="dna")
    got = seqs.trim_stop_codons(gc=gc)
    assert got is not seqs
    assert got == seqs


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(
    "data",
    [{"s1": "CCTCA", "s2": "ATTTT"}, {"s1": "CCTCA-", "s2": "ATTTTA"}],
)
def test_trim_stop_codons_strict(data, mk_cls):
    seqs = mk_cls(data, moltype="dna")
    with pytest.raises(c3_alphabet.AlphabetError):
        seqs.trim_stop_codons(gc=1, strict=True)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_trim_stop_codons_metadata(mk_cls):
    """trim_stop_codons should preserve metadata"""
    data = {"seq1": "ACGTAA", "seq2": "ACGACG", "seq3": "ACGCGT"}
    seqs = mk_cls(
        data,
        moltype="dna",
        metadata={"key": "value"},
    )
    seqs = seqs.trim_stop_codons()
    assert seqs.metadata["key"] == "value"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_trim_stop_codons_annotation_db(gff_db, mk_cls):
    """trim_stop_codons should preserve annotation_db"""
    data = {"seq_1": "ACGTAA", "seq_2": "ACGACG", "seq_3": "ACGCGT"}
    seqs = mk_cls(data, moltype="dna")
    seqs.annotation_db = gff_db
    trimmed = seqs.trim_stop_codons()
    assert trimmed.annotation_db == seqs.annotation_db


@pytest.fixture
def dna_seqs_with_dupes():
    data = {
        "a": "ACGG",
        "b": "ACGG",  # strict identical
        "c": "ACGN",  # non-strict matches above
        "d": "ACGT",
        "e": "ACGT",
        "k": "ACGT",  # strict identical
        "f": "RAAA",
        "g": "YAAA",  # non-strict identical
    }

    return c3_alignment.make_unaligned_seqs(data, moltype="dna")


def test_sequence_collection_get_identical_sets_dna(dna_seqs_with_dupes):
    """correctly identify sets of identical sequences"""
    got = dna_seqs_with_dupes.get_identical_sets(
        mask_degen=False,
    )  # a strict comparison
    # convert to frozenset, so we can do a comparison robust to set order
    got = frozenset(frozenset(s) for s in got)
    expect = [{"a", "b"}, {"d", "e", "k"}]
    expect = frozenset(frozenset(s) for s in expect)
    assert got == expect


def test_sequence_collection_get_identical_sets_dna_mask_degen(dna_seqs_with_dupes):
    got = dna_seqs_with_dupes.get_identical_sets(mask_degen=True)
    got = frozenset(frozenset(s) for s in got)
    expect = [{"a", "b", "c"}, {"d", "e", "k"}, {"f", "g"}]
    expect = frozenset(frozenset(s) for s in expect)
    assert got == expect


@pytest.fixture
def protein_seqs_with_dupes():
    data = {
        "a": "ACGT",
        "b": "ACGT",  # strict identical
        "c": "ACGX",  # non-strict matches above
        "d": "TTTT",
        "e": "TTTT",
        "k": "TTTT",  # strict identical
        "f": "BAAA",
        "g": "ZAAA",  # non-strict identical
    }

    return c3_alignment.make_unaligned_seqs(data, moltype="protein")


def test_sequence_collection_get_identical_sets_protein(protein_seqs_with_dupes):
    got = protein_seqs_with_dupes.get_identical_sets(
        mask_degen=False,
    )  # a strict comparison
    # convert to frozenset, so we can do a comparison robust to set order
    got = frozenset(frozenset(s) for s in got)
    expect = [{"a", "b"}, {"d", "e", "k"}]
    expect = frozenset(frozenset(s) for s in expect)
    assert got == expect


def test_sequence_collection_get_identical_sets_protein_mask_degen(
    protein_seqs_with_dupes,
):
    got = protein_seqs_with_dupes.get_identical_sets(mask_degen=True)
    got = frozenset(frozenset(s) for s in got)
    expect = [{"a", "b", "c"}, {"d", "e", "k"}, {"f", "g"}]
    expect = frozenset(frozenset(s) for s in expect)
    assert got == expect


def test_sequence_collection_get_identical_sets_text():
    data = {
        "a": "ACGT",
        "b": "ACGT",  # strict identical
        "c": "ACGX",  # non-strict matches above
        "d": "TTTT",
        "e": "TTTT",
        "k": "TTTT",  # strict identical
        "f": "BAAA",
        "g": "ZAAA",  # non-strict identical
    }
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="text")
    got = seqs.get_identical_sets(mask_degen=False)
    # convert to frozenset, so we can do a comparison robust to set order
    got = frozenset(frozenset(s) for s in got)
    expect = [{"a", "b"}, {"d", "e", "k"}]
    expect = frozenset(frozenset(s) for s in expect)
    assert got == expect

    with catch_warnings():
        filterwarnings("ignore", category=UserWarning)
        got = seqs.get_identical_sets(mask_degen=True)

    got = frozenset(frozenset(s) for s in got)
    assert got == expect


def test_sequence_collection_get_identical_sets_ragged_raises(ragged):
    with pytest.raises(ValueError):
        _ = ragged.get_identical_sets()


def rev(seq):
    return seq[::-1]


@pytest.mark.parametrize("transform", [rev, lambda x: x, None])
def test_sequence_collection_get_similar(transform):
    data = {
        "a": "AAAAAAAAAA",  # target
        "b": "AAAAAAAAAA",  # identical
        "c": "AAAAAAAAAT",  # 90% identical
        "d": "AAAAAAAATT",  # 80% identical
        "e": "AATTTTTTTT",  # 20% identical
        "f": "TTTTTTTTTT",  # 0% identical
    }
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    target = seqs.get_seq("a")
    got = seqs.get_similar(target, min_similarity=0.8, transform=transform)
    assert got.names == ("a", "b", "c", "d")
    got = seqs.get_similar(target, min_similarity=0.81, transform=transform)
    assert got.names == ("a", "b", "c")
    got = seqs.get_similar(
        target,
        min_similarity=0.75,
        max_similarity=0.9,
        transform=transform,
    )
    assert got.names == ("c", "d")
    got = seqs.get_similar(
        target,
        min_similarity=0.75,
        max_similarity=0.89,
        transform=transform,
    )
    assert got.names == ("d",)


def test_sequence_collection_get_motif_probs():
    data = {"a": "AC-", "b": "AC", "c": "AC"}
    aln = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    got = aln.get_motif_probs()
    expect = {"A": 0.5, "C": 0.5, "G": 0.0, "T": 0.0}
    assert got == expect

    # exclude unobserved
    data = {"a": "AC-", "b": "AC", "c": "AC"}
    aln = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    got = aln.get_motif_probs(exclude_unobserved=True)
    expect = {"A": 0.5, "C": 0.5}
    assert got == expect

    # allow gap
    data = {"a": "----", "b": "ACGT", "c": "ACGT"}
    aln = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    got = aln.get_motif_probs(allow_gap=True)
    expect = {"A": 2 / 12, "C": 2 / 12, "G": 2 / 12, "T": 2 / 12, "-": 4 / 12}
    assert got == expect

    # add pseudocounts
    data = {"a": "AC-", "b": "AC", "c": "AC"}
    aln = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    got = aln.get_motif_probs(pseudocount=1)
    expect = {"A": 4 / 10, "C": 4 / 10, "G": 1 / 10, "T": 1 / 10}
    assert got == expect

    # pseudocount and allow gap
    data = {"a": "AC-", "b": "AC", "c": "AC"}
    aln = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    got = aln.get_motif_probs(pseudocount=1, allow_gap=True)
    expect = {"A": 4 / 12, "C": 4 / 12, "G": 1 / 12, "T": 1 / 12, "-": 2 / 12}
    assert got == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_motif_probs_alpha(mk_cls):
    data = {
        "s1": "GT GT AG AA GT TC CA AA TG AA".replace(" ", ""),
        "s2": "GT GT AG AA GT TC CA AA TG AA".replace(" ", ""),
        "s3": "GT GT AG AA GT TC CA AA TG AA".replace(" ", ""),
    }
    seqs = mk_cls(data, moltype="dna")
    dinucs = seqs.moltype.alphabet.get_kmer_alphabet(2)
    mprobs = seqs.get_motif_probs(alphabet=seqs.moltype.alphabet.get_kmer_alphabet(2))
    expect = {
        "GT": 9 / 30,
        "AG": 3 / 30,
        "AA": 9 / 30,
        "TC": 3 / 30,
        "CA": 3 / 30,
        "TG": 3 / 30,
    }
    expect |= {d: 0.0 for d in dinucs if d not in expect}
    assert mprobs == expect


def test_sequence_collection_get_motif_probs_protein():
    data = {"a": "MVSB", "b": "MVS", "c": "MVP"}
    aln = c3_alignment.make_unaligned_seqs(data, moltype="protein")
    got = aln.get_motif_probs()
    alphabet = aln.moltype.alphabet
    expect = dict.fromkeys(alphabet, 0)
    expect["M"] = 1 / 3
    expect["V"] = 1 / 3
    expect["S"] = 2 / 9
    expect["P"] = 1 / 9
    assert got == expect

    got = aln.get_motif_probs(exclude_unobserved=True)
    expect = {"M": 1 / 3, "V": 1 / 3, "S": 2 / 9, "P": 1 / 9}
    assert got == expect

    got = aln.get_motif_probs(include_ambiguity=True, exclude_unobserved=True)
    expect = {"M": 3 / 10, "V": 3 / 10, "S": 2 / 10, "P": 1 / 10, "B": 1 / 10}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs],
)
def test_sequence_collection_counts_per_seq(mk_cls):
    """SequenceCollection.counts_per_seq handles motif length, allow_gaps etc.."""
    data = {"a": "AAAA??????", "b": "CCCGGG--NN", "c": "CCGGTTCCAA"}
    coll = mk_cls(data, moltype="dna")
    mtype = coll.moltype
    got = coll.counts_per_seq()
    assert got["a", "A"] == 4
    assert len(got.motifs) == len(mtype.alphabet)
    got = coll.counts_per_seq(include_ambiguity=True, allow_gap=True)
    # N, -, ? are the additional states
    assert len(got.motifs) == 7
    expect = {"-": 2, "?": 0, "A": 0, "C": 3, "G": 3, "N": 2, "T": 0}
    b = got["b"].to_dict()
    assert b == expect

    got = coll.counts_per_seq(motif_length=2)
    assert len(got.motifs), len(mtype.alphabet) ** 2
    assert got["a", "AA"] == 2
    assert got["b", "GG"] == 1
    got = coll.counts_per_seq(exclude_unobserved=True)
    expect = {"C": 4, "G": 2, "T": 2, "A": 2}
    c = got["c"].to_dict()
    assert c == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs],
)
def test_sequence_collection_counts_per_seq_exclude_uobserved(mk_cls):
    """SequenceCollection.counts_per_seq handles motif length, allow_gaps etc.."""
    data = {"a": "AAAA??????", "b": "CCCGGG--NN"}
    coll = mk_cls(data, moltype="dna")
    got = coll.counts_per_seq(exclude_unobserved=True)
    assert len(got.motifs) == 3
    got = coll.counts_per_seq(exclude_unobserved=False)
    assert len(got.motifs) == 4


def test_counts_per_seq_text_moltype():
    """produce correct counts per seq with text moltypes"""
    data = {"a": "AAAA??????", "b": "CCCGGG--NN", "c": "CCGGTTCCAA"}
    coll = c3_alignment.make_aligned_seqs(data, moltype="text")
    got = coll.counts_per_seq(include_ambiguity=True, allow_gap=True)
    assert got.col_sum()["-"] == 2
    assert got.col_sum()["?"] == 6
    assert got.col_sum()["T"] == 2


def test_counts_per_seq_bytes_moltype():
    """produce correct counts per seq with text moltypes"""
    data = {"a": "AAAA??????", "b": "CCCGGG--NN", "c": "CCGGTTCCAA"}
    coll = c3_alignment.make_aligned_seqs(data, moltype="bytes")
    got = coll.counts_per_seq(include_ambiguity=True, allow_gap=True)
    assert got.col_sum()[b"-"] == 2
    assert got.col_sum()[b"?"] == 6
    assert got.col_sum()[b"T"] == 2


def test_counts_per_pos_text_moltype():
    """produce correct counts per pos with default moltypes"""
    data = {"a": "AAAA??????", "b": "CCCGGG--NN", "c": "CCGGTTCCAA"}
    coll = c3_alignment.make_aligned_seqs(data, moltype="text")
    got = coll.counts_per_pos()
    # should not include gap character
    assert "-" not in got.motifs
    # allowing gaps
    got = coll.counts_per_pos(allow_gap=True)
    # should include gap character
    assert got[5, "-"] == 0
    assert got[6, "-"] == 1

    # now with motif-length 2
    got = coll.counts_per_pos(motif_length=2)
    found_motifs = set()
    lengths = set()
    for m in got.motifs:
        lengths.add(len(m))
        found_motifs.update(m)
    assert "-" not in found_motifs
    assert lengths == {2}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs],
)
def test_sequence_collection_probs_per_seq(mk_cls):
    data = {"seq1": "AA??", "seq2": "CG-N", "seq3": "CGAA"}
    coll = mk_cls(data, moltype="dna")
    got = coll.probs_per_seq()
    assert got["seq1", "A"] == 1.0
    assert got["seq2", "C"] == 0.5
    assert got["seq2", "G"] == 0.5
    assert got["seq3", "C"] == 0.25
    assert got["seq3", "G"] == 0.25
    assert got["seq3", "A"] == 0.5

    got = coll.probs_per_seq(allow_gap=True)
    assert got["seq2", "-"] == 1 / 3

    got = coll.probs_per_seq(include_ambiguity=True, allow_gap=True)
    assert got["seq2", "N"] == 0.25


def test_sequence_collection_counts():
    """SequenceCollection.counts handles motif length, allow_gaps etc.."""
    data = {"a": "AAAA??????", "b": "CCCGGG--NN"}
    coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    got = coll.counts()
    expect = {"A": 4, "C": 3, "G": 3}
    assert all(got[k] == v for k, v in expect.items())

    got = coll.counts(motif_length=2)
    expect = {"AA": 2, "CC": 1, "CG": 1, "GG": 1}
    assert all(got[k] == v for k, v in expect.items())

    got = coll.counts(motif_length=2, allow_gap=True)
    expect["--"] = 1
    assert all(got[k] == v for k, v in expect.items())

    got = coll.counts(motif_length=2, include_ambiguity=True, allow_gap=True)
    expect = {"AA": 2, "CC": 1, "CG": 1, "GG": 1, "NN": 1}
    expect.update({"??": 3, "--": 1})
    assert all(got[k] == v for k, v in expect.items())


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_count_ambiguous_per_seq(mk_cls):
    data = {
        "a": "AGGGT",
        "b": "AGGN?",
        "c": "?????",
        "d": "-----",
    }
    coll = mk_cls(data, moltype="dna")
    got = coll.count_ambiguous_per_seq()
    expect = {"a": 0, "b": 2, "c": 5, "d": 0}
    assert got == expect


def test_sequence_collection_make_feature(seqs):
    data = {"seqid": "seq1", "biotype": "xyz", "name": "abc", "spans": [(1, 2)]}
    feat = seqs.make_feature(feature=data)
    assert isinstance(feat, Feature)
    assert seqs.annotation_db.num_matches() == 0


def test_sequence_collection_get_features(seqs):
    # no annotation db should return empty list
    got = seqs.get_features(seqid="seq1")
    assert not list(got)

    seqs.add_feature(seqid="seq1", biotype="xyz", name="abc", spans=[(1, 3)])
    seqs.add_feature(seqid="seq2", biotype="xyz", name="abc", spans=[(1, 3)])
    seqs.add_feature(seqid="seq3", biotype="xyz", name="abcde", spans=[(3, 5)])
    got = seqs.get_features(seqid="seq1")
    assert len(list(got)) == 1

    got = seqs.get_features(biotype="xyz")
    assert len(list(got)) == 3

    got = seqs.get_features(name="abc")
    assert len(list(got)) == 2

    got = seqs.get_features(biotype="xyz", name="abc")
    assert len(list(got)) == 2

    got = seqs.get_features(biotype="xyz", start=0, stop=5, allow_partial=True)
    assert len(list(got)) == 3

    got = seqs.get_features(start=2, stop=6, allow_partial=False)
    assert len(list(got)) == 1

    got = seqs.get_features(biotype="xyz", start=2, stop=4, allow_partial=True)
    assert len(list(got)) == 3

    with pytest.raises(ValueError):
        _ = list(
            seqs.get_features(
                seqid="bad_seq",
                biotype="xyz",
                start=2,
                stop=4,
                allow_partial=True,
            ),
        )


def test_sequence_collection_get_seq_annotated():
    """SequenceCollection.get_seq should return specified seq"""

    data = {"seq1": "GATTTT", "seq2": "GATC??"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    seqs.add_feature(seqid="seq1", biotype="xyz", name="abc", spans=[(1, 2)])
    seqs.add_feature(seqid="seq2", biotype="xy", name="ab", spans=[(1, 2)])

    with_annos = seqs.get_seq("seq1")
    # the annotation db is identical to the one on the collection
    assert with_annos.annotation_db is seqs.annotation_db
    close_dbs(seqs, with_annos)


def _make_seq(name):
    raw_seq = "AACCCAAAATTTTTTGGGGGGGGGGCCCC"
    cds = (15, 25)
    utr = (12, 15)
    seq = c3_moltype.DNA.make_seq(seq=raw_seq, name=name)
    seq.add_feature(biotype="CDS", name="CDS", spans=[cds])
    seq.add_feature(biotype="5'UTR", name="5' UTR", spans=[utr])
    return seq


@pytest.mark.parametrize("rc", [True, False])
def test_sequence_collection_init_seqs_rc(rc):
    """the rc status of the input seqs is propagated and annotations maintained
    when all seqs have the same rc status"""
    data = {"seq1": _make_seq("seq1"), "seq2": _make_seq("seq2")}
    data = {k: v.rc() for k, v in data.items()} if rc else data
    seq_coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    assert len(seq_coll.annotation_db) > 0
    got = seq_coll.to_dict()
    expect = {k: str(v) for k, v in data.items()}
    assert got == expect
    close_dbs(seq_coll)


def test_sequence_collection_init_seqs_mixed_rc():
    """annotations on input seqs with mixed rc means dropping annotations, the
    rc of the collection is set to False"""
    data = {"seq1": _make_seq("seq1"), "seq2": _make_seq("seq2").rc()}
    with catch_warnings():
        filterwarnings("ignore", category=UserWarning)
        seq_coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    coll_db = seq_coll.annotation_db
    assert len(coll_db)
    close_dbs(seq_coll, coll_db)


def test_sequence_collection_copy_annotations_incompat_type_fails(seqcoll_db, seqs):
    with pytest.raises(TypeError):
        seqcoll_db.copy_annotations(seqs)


@pytest.mark.parametrize(
    ("mk_cls", "seq_cls"),
    [
        (c3_alignment.make_unaligned_seqs, c3_sequence.Sequence),
        (c3_alignment.make_aligned_seqs, c3_alignment.Aligned),
    ],
)
@pytest.mark.parametrize("moltype", ["dna", "rna", "protein"])
def test_sequence_collection_to_moltype(moltype, mk_cls, seq_cls):
    data = {"s1": "ACGAA-", "s2": "ACCCAA"}
    seqs = mk_cls(data, moltype="text")
    mt_seqs = seqs.to_moltype(moltype=moltype)
    got = mt_seqs.seqs["s1"]
    assert got.moltype.label == moltype
    assert isinstance(got, seq_cls)

    # should also work with moltype objects
    mt = c3_moltype.get_moltype(moltype)
    mt_seqs = seqs.to_moltype(moltype=mt)
    got = mt_seqs.seqs["s1"]
    assert got.moltype.label == moltype
    assert isinstance(got, seq_cls)


@pytest.mark.parametrize("rc", [True, False])
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_moltype_rc(rc, mk_cls):
    data = {"s1": "TCAG", "s2": "TCA-"}
    seqs = mk_cls(data, moltype="dna")
    seqs = seqs.rc() if rc else seqs
    got = seqs.to_moltype("rna").to_dict()
    expect = {"s1": "CUGA", "s2": "-UGA"} if rc else {"s1": "UCAG", "s2": "UCA-"}
    assert got == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize("moltype", ["dna", "protein"])
def test_sequence_collection_to_moltype_same_moltype(moltype, mk_cls):
    data = {"s1": "ACGTT", "s2": "ACCTT"}
    seqs = mk_cls(data, moltype=moltype)
    got = seqs.to_moltype(moltype=moltype)
    assert got is not seqs
    assert got == seqs


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_moltype_with_gaps(mk_cls):
    """correctly convert to specified moltype"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="text")
    dna_seqs = seqs.to_moltype("dna")
    assert dna_seqs.moltype.label == "dna"
    assert dna_seqs.to_dict() == data

    # we can convert from text to dna to rna
    rna_seqs = dna_seqs.to_moltype("rna")
    assert rna_seqs.moltype.label == "rna"
    assert rna_seqs.to_dict() != dna_seqs.to_dict()

    # and reverse this back to text
    text_seqs = rna_seqs.to_moltype("text")
    assert text_seqs.to_dict() == rna_seqs.to_dict()
    # but this does not equal the original text seqs
    # because of changing T to U
    assert text_seqs.to_dict() != seqs.to_dict()


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_moltype_metadata(mk_cls):
    """correctly convert to specified moltype"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="text", metadata={"key": "value"})
    dna = seqs.to_moltype("dna")
    assert dna.metadata["key"] == "value"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_moltype_annotation_db(mk_cls):
    """correctly convert to specified moltype"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="text")
    db = GffAnnotationDb()
    db.add_feature(seqid="seq1", biotype="exon", name="annotation1", spans=[(3, 8)])
    db.add_feature(seqid="seq2", biotype="exon", name="annotation2", spans=[(1, 2)])
    db.add_feature(seqid="seq3", biotype="exon", name="annotation3", spans=[(3, 6)])
    seqs.annotation_db = db
    dna = seqs.to_moltype("dna")
    assert len(dna.annotation_db) == 3
    close_dbs(seqs, dna, db)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_dna(mk_cls):
    """correctly convert to dna"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="text")

    # convert from text to dna
    dna_seqs = seqs.to_dna()
    assert dna_seqs.moltype.label == "dna"
    assert dna_seqs.to_dict() == data

    # convert from rna to dna
    data = {"seq1": "ACGUACGUA", "seq2": "ACCGAA---", "seq3": "ACGUACGUU"}
    seqs = mk_cls(data, moltype="RNA")
    dna_seqs = seqs.to_dna()
    assert dna_seqs.moltype.label == "dna"
    assert dna_seqs.to_dict() == {
        name: seq.replace("U", "T") for name, seq in data.items()
    }


def test_to_dna():
    """alignment cast to DNA works"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="text")
    dna = aln.to_dna()
    assert set(dna.names) == set(aln.names)
    assert dna.moltype.label == "dna"
    # should fail if invalid character set
    paln = dna.get_translation()
    with pytest.raises(c3_alphabet.AlphabetError):
        _ = paln.to_dna()


def test_to_dna_metadata():
    """alignment cast to DNA preserves metadata"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    aln = c3_alignment.make_aligned_seqs(
        data, metadata={"key": "value"}, moltype="text"
    )
    dna = aln.to_dna()
    assert dna.metadata["key"] == "value"


def test_to_rna():
    """alignment cast to RNA works"""
    data = {"seq1": "ACGUACGUA", "seq2": "ACCGAA---", "seq3": "ACGUACGUU"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="text")
    rna = aln.to_rna()
    assert set(rna.names) == set(aln.names)
    assert rna.moltype.label == "rna"


def test_to_rna_metadata():
    """alignment cast to RNA preserves metadata"""
    data = {"seq1": "ACGUACGUA", "seq2": "ACCGAA---", "seq3": "ACGUACGUU"}
    aln = c3_alignment.make_aligned_seqs(
        data, metadata={"key": "value"}, moltype="text"
    )
    rna = aln.to_rna()
    assert rna.metadata["key"] == "value"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_to_rna(mk_cls):
    data = {"seq1": "ACGUACGUA", "seq2": "ACCGAA---", "seq3": "ACGUACGUU"}
    seqs = mk_cls(data, moltype="text")

    # convert from text to rna
    rna_seqs = seqs.to_rna()
    assert rna_seqs.moltype.label == "rna"
    assert rna_seqs.to_dict() == data

    # convert from dna to rna
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    rna_seqs = seqs.to_rna()
    assert rna_seqs.moltype.label == "rna"
    assert rna_seqs.to_dict() == {
        name: seq.replace("T", "U") for name, seq in data.items()
    }


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_add_seqs(mk_cls):
    data = {"name1": "AAA", "name2": "A--", "name3": "AAA", "name4": "AAA"}
    data2 = {"name5": "TTT", "name6": "---"}
    aln = mk_cls(data, moltype="dna", metadata={"key": "foo"})
    out_aln = aln.add_seqs(data2)
    assert len(out_aln.names) == 6


def _rc_unaligned():
    coll = c3_alignment.make_unaligned_seqs({"a": "AAAC", "b": "CCCG"}, moltype="dna")
    return coll.rc()


def _rc_aligned():
    aln = c3_alignment.make_aligned_seqs({"a": "AAAC", "b": "CC-G"}, moltype="dna")
    return aln.rc()


def _rc_rna_unaligned():
    coll = c3_alignment.make_unaligned_seqs({"a": "AAAC", "b": "CCCG"}, moltype="rna")
    return coll.rc()


def _reversed_protein_unaligned():
    return c3_alignment.make_unaligned_seqs(
        {"a": "MKLV", "b": "MKW"}, moltype="protein", is_reversed=True
    )


def _reversed_protein_aligned():
    aln = c3_alignment.make_aligned_seqs({"a": "MKLV", "b": "MK-W"}, moltype="protein")
    return aln[::-1]


@pytest.mark.parametrize(
    ("mk_coll", "expect_existing", "new_seq", "stored_as_given"),
    [
        (_rc_unaligned, {"a": "GTTT", "b": "CGGG"}, "GGGT", "ACCC"),
        (_rc_aligned, {"a": "GTTT", "b": "C-GG"}, "GG-T", "A-CC"),
        (_rc_rna_unaligned, {"a": "GUUU", "b": "CGGG"}, "GGGU", "ACCC"),
        (_reversed_protein_unaligned, {"a": "VLKM", "b": "WKM"}, "ACDE", "EDCA"),
        (_reversed_protein_aligned, {"a": "VLKM", "b": "W-KM"}, "AC-E", "E-CA"),
    ],
)
@pytest.mark.parametrize("as_displayed", [True, False])
def test_add_seqs_reversed_collection(
    mk_coll, expect_existing, new_seq, stored_as_given, as_displayed
):
    coll = mk_coll()
    assert coll.to_dict() == expect_existing
    got = coll.add_seqs({"z": new_seq}, as_displayed=as_displayed)
    expect_z = new_seq if as_displayed else stored_as_given
    assert got.to_dict() == {**expect_existing, "z": expect_z}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_add_seqs_as_displayed_ignored_when_not_reversed(mk_cls):
    coll = mk_cls({"a": "AAAC"}, moltype="dna")
    expect = {"a": "AAAC", "z": "GGGT"}
    assert coll.add_seqs({"z": "GGGT"}, as_displayed=False).to_dict() == expect
    assert coll.add_seqs({"z": "GGGT"}, as_displayed=True).to_dict() == expect


@pytest.mark.parametrize(
    "new_seq",
    ["gggu", b"GGGT", numpy.array([3, 3, 3, 0], dtype=numpy.uint8)],
)
@pytest.mark.parametrize("mk_coll", [_rc_unaligned, _rc_aligned])
def test_add_seqs_reversed_collection_input_types(mk_coll, new_seq):
    coll = mk_coll()
    got = coll.add_seqs({"z": new_seq})
    assert got.to_dict() == {**coll.to_dict(), "z": "GGGT"}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_add_seqs_reversed_collection_keeps_strand(mk_cls):
    seq = c3_moltype.DNA.make_seq(seq="AAACCCGGGT", name="a")
    seq.add_feature(biotype="gene", name="g1", spans=[(0, 4)])
    coll = mk_cls({"a": seq, "b": "TTTTTTTTTT"}, moltype="dna").rc()
    got = coll.add_seqs({"z": "GGGGGGGGGG"})
    before, after = coll.get_seq("a"), got.get_seq("a")
    assert after.parent_coordinates() == before.parent_coordinates()
    assert before.parent_coordinates()[-1] == -1
    expect = [str(f.get_slice()) for f in before.get_features(name="g1")]
    assert [str(f.get_slice()) for f in after.get_features(name="g1")] == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_add_seqs_duplicate_raises(mk_cls):
    """add_seqs should raise an error if duplicate names"""
    data = {"name1": "AAA", "name2": "AAA", "name3": "AAA", "name4": "AAA"}
    data2 = {"name5": "BBB", "name1": "CCC"}
    aln = mk_cls(data, moltype="text", metadata={"key": "foo"})
    with pytest.raises(ValueError):
        _ = aln.add_seqs(data2)

    # but it should work if we allow duplicates
    out_aln = aln.add_seqs(data2, force_unique_keys=False)
    assert len(out_aln.names) == 5


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_add_seqs_metadata(mk_cls):
    """add_seqs should preserve metadata"""
    data = {"name1": "AAA", "name2": "AAA", "name3": "AAA", "name4": "AAA"}
    data2 = {"name5": "BBB", "name6": "CCC"}
    aln = mk_cls(data, moltype="text", metadata={"key": "foo"})
    aln2 = mk_cls(data2, moltype="text", metadata={"key": "bar"})
    out_aln = aln.add_seqs(aln2.to_dict())
    assert out_aln.metadata["key"] == "foo"


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_write(collection_maker, tmp_path):
    """SequenceCollection.write should write in correct format"""
    data = {"a": "AAAA", "b": "TTTT", "c": "CCCC"}
    seqs = collection_maker(data, moltype="dna")
    fn = tmp_path / "seqs.fasta"
    seqs.write(fn)
    with open(fn, newline=None) as infile:
        result = infile.read()
    assert result == ">a\nAAAA\n>b\nTTTT\n>c\nCCCC\n"


@pytest.mark.parametrize("transform", [str, pathlib.Path])
@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_write_home_dir(collection_maker, HOME_TMP_DIR, transform):
    # write to a "~/" home directory style path
    data = {"a": "AAAA", "b": "TTTT", "c": "CCCC"}
    seqs = collection_maker(data, moltype="dna")
    seqs.write(transform(f"~/{HOME_TMP_DIR.name}/seqs.fasta"))
    written = HOME_TMP_DIR / "seqs.fasta"
    result = written.read_text()
    assert result == ">a\nAAAA\n>b\nTTTT\n>c\nCCCC\n"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_write_gapped(mk_cls, tmp_path):
    data = {"a": "AAA--", "b": "TTTTT", "c": "CCCCC"}
    seqs = mk_cls(data, moltype="dna")
    fn = tmp_path / "seqs.fasta"
    seqs.write(fn)
    with open(fn, newline=None) as infile:
        result = infile.read()
    assert result == ">a\nAAA--\n>b\nTTTTT\n>c\nCCCCC\n"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_get_ambiguous_positions(mk_cls):
    aln = mk_cls({"s1": "ATGRY?", "s2": "T-AG??"}, moltype="dna")
    assert aln.get_ambiguous_positions() == {
        "s2": {4: "?", 5: "?"},
        "s1": {3: "R", 4: "Y", 5: "?"},
    }


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_consistent_gap_degen_handling(mk_cls):
    """gap degen character should be treated consistently"""
    # the degen character '?' can be a gap, so when we strip gaps it should
    # be gone too
    raw_seq = "---??-??TC-GGCG-GCA-G-GC-?-C-TAN-GCGC-CCTC-AGGA?-???-??--"
    raw_ungapped = re.sub("[-?]", "", raw_seq)
    re.sub("[N?]+", "", raw_seq)
    dna = c3_moltype.DNA.make_seq(seq=raw_seq)

    aln = mk_cls({"a": dna, "b": dna}, moltype="dna")
    expect = raw_ungapped
    degapped = aln.degap()
    a = degapped.seqs["a"]
    a2str = str(a)
    assert a2str == expect


def test_sequence_collection_pad_seqs(ragged):
    # pad to max length
    padded1 = ragged.pad_seqs()
    seqs1 = list(padded1.iter_seqs(seq_order=["a", "b", "c"]))
    assert list(map(str, seqs1)) == ["AAAAAA", "AAA---", "AAAA--"]

    # pad to alternate length
    padded2 = ragged.pad_seqs(pad_length=10)
    seqs2 = list(padded2.iter_seqs(seq_order=["a", "b", "c"]))
    assert list(map(str, seqs2)) == ["AAAAAA----", "AAA-------", "AAAA------"]

    # will pad to max sequence length if pad_length less than max length
    padded3 = ragged.pad_seqs(pad_length=5)
    seqs3 = list(padded3.iter_seqs(seq_order=["a", "b", "c"]))
    assert list(map(str, seqs3)) == ["AAAAAA", "AAA---", "AAAA--"]


def test_sequence_collection_pad_seqs_reversed():
    mk_seq = c3_moltype.DNA.make_seq
    data = {
        "a": mk_seq(seq="T", name="A"),
        "b": mk_seq(seq="TCG", name="B"),
        "c": mk_seq(seq="TTGG", name="C"),
    }
    ragged = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    rc = ragged.rc()
    padded = rc.pad_seqs()
    b = padded.seqs["b"]
    got = str(b)
    assert got == "CGA-"
    got = padded.to_dict()
    expect = {"a": "A---", "b": "CGA-", "c": "CCAA"}
    assert got == expect


@pytest.fixture
def ambigs_coll():
    data = {"a": "AAAA??????", "b": "CCCGGG--NN"}
    return c3_alignment.make_unaligned_seqs(data, moltype="dna")


def test_sequence_collection_get_lengths(ambigs_coll):
    got = ambigs_coll.get_lengths()
    expect = {"a": 4, "b": 6}
    assert got.to_dict() == expect


def test_sequence_collection_get_lengths_include_ambiguity(ambigs_coll):
    got = ambigs_coll.get_lengths(include_ambiguity=True)
    # '?' now included in ambiguity
    expect = {"a": 10, "b": 8}
    assert got.to_dict() == expect


def test_sequence_collection_get_lengths_allow_gap(ambigs_coll):
    got = ambigs_coll.get_lengths(include_ambiguity=True, allow_gap=True)
    expect = {"a": 10, "b": 10}
    assert got.to_dict() == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_strand_symmetry(mk_cls):
    """exercising strand symmetry test"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    result = seqs.strand_symmetry()
    assert numpy.allclose(result["seq1"].observed.array, [[3, 2], [2, 2]])
    assert numpy.allclose(result["seq2"].observed.array, [[3, 0], [2, 1]])


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_renamed_seqs(mk_cls):
    """successfully rename sequences"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    new = seqs.renamed_seqs(lambda x: x.upper())
    expect = {n.upper() for n in data}
    assert set(new.names) == expect
    # the names should not change in the seqsdata
    assert set(new._seqs_data.names) == set(data)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_renamed_seqs_name_map(mk_cls):
    """successfully rename sequences"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    new = seqs.renamed_seqs(lambda x: x.upper())
    expect = {k.upper(): k for k in data}
    assert dict(new.name_map) == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_immutable_name_map(mk_cls):
    """name map attribute is immutable"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    with pytest.raises(TypeError):
        seqs.name_map = {k.upper(): k for k in data}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_multiple_renamed_seqs_name_map(mk_cls):
    """parent seq names should remain the same after renames"""
    data = {"Seq1": "ACGTACGTA", "Seq2": "ACCGAA---", "Seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    # original name map is the same as the original names
    expect = {k: k for k in data}
    assert seqs.name_map == expect

    # subsequently only the keys change in name_map
    new = seqs.renamed_seqs(lambda x: x.upper())
    expect = {k.upper(): k for k in data}
    assert new.name_map == expect
    # and again only the keys change in name_map
    new = new.renamed_seqs(lambda x: x.lower())
    expect = {k.lower(): k for k in data}
    assert new.name_map == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_subsequent_rename(mk_cls):
    """sequences can be renamed multiple times"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    new = seqs.renamed_seqs(lambda x: x.upper())
    new_again = new.renamed_seqs(lambda x: f"{x[0]}{x[-1]}")
    expect = {"S1", "S2", "S3"}
    assert set(new_again.names) == expect
    # the names should not change in the seqsdata
    assert set(new._seqs_data.names) == set(data)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_rename_non_unique_fails(mk_cls):
    """renaming to non-unique names should raise an error"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    seqs = mk_cls(data, moltype="dna")
    with pytest.raises(ValueError):
        _ = seqs.renamed_seqs(lambda x: x[:1])


def test_alignment_rename_sliced():
    """a sliced alignment that is renmed will retain slice information"""
    data = {"seq1": "ACGTACGTA", "seq2": "ACCGAA---", "seq3": "ACGTACGTT"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    sliced = aln[:3]
    renamed = sliced.renamed_seqs(lambda x: x.upper())
    expect = {n.upper(): seq[:3] for n, seq in data.items()}
    assert renamed.to_dict() == expect


def test_sequence_collection_apply_pssm():
    """should successfully produce pssm scores"""
    from cogent3.parse import jaspar

    _, pwm = jaspar.read("data/sample.jaspar")
    data = {
        "ENSMUSG00000056468": "GCCAGGGGGGAAAGGGAGAA",
        "ENSMUSG00000039616": "GCCCTTCAAATTTGGTTTCT",
        "ENSMUSG00000024091": "TTTCCAGGGCAGACAAGACG",
        "ENSMUSG00000024056": "ACAATAATGCCGAGAGCCAG",
        "ENSMUSG00000054321": "TATGAAAATTTTTGCCAGGC",
        "ENSMUSG00000052469": "CCTGTTTGCCTTTAAATATT",
        "ENSMUSG00000024261": "CAGACAAGAAACCAGCAACA",
        "ENSMUSG00000052031": "AGCGAGTATNCACGCACAGA",
        "ENSMUSG00000067872": "ACACAGCTCTGACAACTCAT",
        "ENSMUSG00000023892": "GTAACATCAGTACAGCACAG",
    }
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    max_seq_len = max(seqs.get_lengths())

    scores = seqs.apply_pssm(path="data/sample.jaspar", show_progress=False)
    assert scores.shape == (len(data), max_seq_len - pwm.shape[0] + 1)
    scores = seqs.apply_pssm(pssm=pwm.to_pssm(), show_progress=False)
    assert scores.shape == (len(data), max_seq_len - pwm.shape[0] + 1)

    # using the names argument works to return scores in the correct order
    seqs = c3_alignment.make_unaligned_seqs(
        {"ENSMUSG00000056468": "GCCAGGGGGGAAAGGGAGAA"},
        moltype="dna",
    )
    expect = []
    expect.extend(seqs.apply_pssm(pssm=pwm.to_pssm(), show_progress=False))
    seqs = c3_alignment.make_unaligned_seqs(
        {"ENSMUSG00000039616": "GCCCTTCAAATTTGGTTTCT"},
        moltype="dna",
    )
    expect.extend(seqs.apply_pssm(pssm=pwm.to_pssm(), show_progress=False))
    expect = numpy.array(expect)
    seqs = c3_alignment.make_unaligned_seqs(
        {
            "ENSMUSG00000056468": "GCCAGGGGGGAAAGGGAGAA",
            "ENSMUSG00000039616": "GCCCTTCAAATTTGGTTTCT",
        },
        moltype="dna",
    )
    got = seqs.apply_pssm(
        pssm=pwm.to_pssm(),
        show_progress=False,
        names="ENSMUSG00000056468",
    )
    assert numpy.allclose(got, expect[:1])
    got = seqs.apply_pssm(
        pssm=pwm.to_pssm(),
        show_progress=False,
        names=["ENSMUSG00000039616"],
    )
    assert numpy.allclose(got, expect[1:])
    got = seqs.apply_pssm(
        pssm=pwm.to_pssm(),
        show_progress=False,
        names=["ENSMUSG00000056468", "ENSMUSG00000039616"],
    )
    assert numpy.allclose(got, expect)
    got = seqs.apply_pssm(
        pssm=pwm.to_pssm(),
        show_progress=False,
        names=["ENSMUSG00000039616", "ENSMUSG00000056468"],
    )
    assert numpy.allclose(got, expect[::-1])


def test_sequence_collection_apply_pssm2():
    """apply_pssm fail if ragged sequences"""
    data = {
        "ENSMUSG00000056468": "GCCAGGGGGGAAAGGGAGAA",
        "ENSMUSG00000039616": "GCCCTTCAAATTT",
    }
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    with pytest.raises(AssertionError):
        _ = seqs.apply_pssm(path="data/sample.jaspar", show_progress=False)


def test_sequence_collection_get_seq_entropy():
    """get_seq_entropy should get entropy of each seq"""
    a = c3_alignment.make_unaligned_seqs({"a": "ACCC", "b": "AGTA"}, moltype="dna")
    entropy = a.entropy_per_seq()
    e = 0.81127812445913283  # sum(p log_2 p) for p = 0.25, 0.75
    assert numpy.allclose(entropy, numpy.array([e, 1.5]))


def test_sequence_collection_write_to_json(tmp_path):
    # test writing to json file
    data = {"a": "AAAA", "b": "TTTT", "c": "CCCC"}
    seq_coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    path = str(tmp_path / "sample.json")
    seq_coll.write(path)
    with open_(path) as fn:
        got = json.loads(fn.read())
        assert got == seq_coll.to_rich_dict()


def test_sequence_collection_to_rich_dict():
    """to_rich_dict produces correct dict"""
    data = {"seq1": "ACGG", "seq2": "CGCA", "seq3": "CCG-"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")

    got = seqs.to_rich_dict()
    expect = {
        "seqs": data,
        "type": get_object_provenance(seqs),
        "version": __version__,
        "init_args": {
            "moltype": seqs.moltype.label,
            "name_map": seqs.name_map,
            "metadata": {},
        },
    }
    assert got == expect


def test_sequence_collection_to_rich_dict_reversed_seqs():
    data = {"seq1": "ACGG", "seq2": "CGCA", "seq3": "CCG-"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    reversed_seqs = seqs.rc()

    got = reversed_seqs.to_rich_dict()
    expect = {
        "seqs": reversed_seqs.to_dict(),
        "init_args": {
            "moltype": seqs.moltype.label,
            "name_map": seqs.name_map,
            "metadata": {},
        },
        "type": get_object_provenance(seqs),
        "version": __version__,
    }
    assert got == expect


def test_sequence_collection_to_json():
    """roundtrip of to_json produces correct dict"""
    seq_coll = c3_alignment.make_unaligned_seqs(
        {"seq1": "ACGG", "seq2": "CGCA", "seq3": "CCG-"},
        moltype="dna",
    )
    txt = seq_coll.to_json()
    got = json.loads(txt)
    expect = seq_coll.to_rich_dict()
    assert got == expect


@pytest.mark.parametrize("rc", [False, True])
def test_sequence_collection_round_trip(rc):
    seq_coll = c3_alignment.make_unaligned_seqs(
        {"seq1": "ACGG", "seq2": "CGCA", "seq3": "CCG-"},
        moltype="dna",
    )
    seq_coll = seq_coll.rc() if rc else seq_coll

    rd = seq_coll.to_rich_dict()
    got = deserialise_object(rd)
    assert isinstance(got, c3_alignment.SequenceCollection)
    assert got.to_rich_dict() == seq_coll.to_rich_dict()


def test_sequence_collection_distance_matrix_singleton_collection(dna_moltype):
    """SequenceCollection.distance_matrix() should raise error if collection
    only contains a single sequence"""
    collection = c3_alignment.make_unaligned_seqs(
        {"s1": "ACGTACGTAGTCGCG"},
        moltype=dna_moltype,
    )
    with pytest.raises(ValueError):
        _ = collection.distance_matrix()


@pytest.mark.parametrize("moltype", ["dna", "rna"])
def test_sequence_collection_distance_matrix_same_seq(moltype):
    """Identical seqs should return distance measure of 0.0"""
    data = {"s1": "ACGACGAGCGCG", "s2": "GGACGACGCG", "s3": "GGACGACGCG"}
    collection = c3_alignment.make_unaligned_seqs(data, moltype=moltype)
    with catch_warnings():
        filterwarnings("ignore", category=DeprecationWarning)
        dists = collection.distance_matrix(calc="pdist")

    # all comparison of a sequence to itself should be zero
    for seq in collection.names:
        assert dists[(seq, seq)] == 0.0

    # s2 and s3 are identical, so should be zero
    assert dists[("s2", "s3")] == 0.0
    assert dists[("s3", "s2")] == 0.0

    # s1 is different from s2 and s3
    assert dists[("s1", "s2")] > 0.0
    assert dists[("s1", "s3")] > 0.0


@pytest.mark.parametrize("moltype", ["protein", "text", "bytes"])
def test_sequence_collection_distance_matrix_raises_wrong_moltype(moltype):
    data = {"s1": "ACGTA", "s2": "ACGTA"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype=moltype)
    with pytest.raises(NotImplementedError):
        seqs.distance_matrix()


@pytest.mark.parametrize("moltype", ["dna", "rna"])
def test_sequence_collection_distance_matrix_passes_correct_moltype(moltype):
    data = {"s1": "ACGA", "s2": "ACGA"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype=moltype)
    got = seqs.distance_matrix()
    assert got[("s1", "s2")] == 0.0


@pytest.mark.parametrize("moltype", ["dna", "protein"])
def test_sequence_collection_distance_matrix_rejects_keywords(moltype):
    # keywords are checked before the moltype
    data = {"s1": "ACGA", "s2": "ACGA"}
    seqs = c3_alignment.make_unaligned_seqs(data, moltype=moltype)
    with pytest.raises(TypeError, match=r"drop_invalid, parallel$"):
        seqs.distance_matrix(calc="jc69", parallel=True, drop_invalid=True)


@pytest.mark.parametrize(
    "collection_maker",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_sequence_collection_reverse_complement(collection_maker):
    data = {"s1": "AACC", "s2": "GGTT"}
    seqs = collection_maker(data, moltype="dna")
    got = seqs.reverse_complement()
    expect = {"s1": "GGTT", "s2": "AACC"}
    assert got.to_dict() == expect
    assert str(got.get_seq(seqname="s1")) == "GGTT"

    got = got.reverse_complement()
    assert got.to_dict() == data


# Alignment tests


@pytest.fixture
def aligned_dict():
    return {"seq1": "ACG--T", "seq2": "-CGAAT", "seq3": "------", "seq4": "--GA--"}


@pytest.fixture
def gapped_seqs_dict():
    return {
        "seq1": "AA--CC",
        "seq2": "--AA--",
        "seq3": "-A-A-A",
        "seq4": "AAA---",
        "seq5": "---AAA",
        "seq6": "------",
        "seq7": "AAAAAA",
    }


@pytest.fixture
def aligned_array_dict():
    return {
        "seq1": numpy.array([1, 2, 3, 4, 4], dtype=numpy.uint8),
        "seq2": numpy.array([4, 2, 4, 3, 4], dtype=numpy.uint8),
        "seq3": numpy.array([4, 4, 4, 4, 4], dtype=numpy.uint8),
        "seq4": numpy.array([4, 4, 1, 4, 4], dtype=numpy.uint8),
    }


@pytest.fixture
def aligned_seqs_data(aligned_dict, dna_alphabet):
    return c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )


@pytest.fixture
def gap_seqs():
    return [
        ("A---CTG-C", [[1, 3], [4, 4]]),
        ("-GTAC----", [[0, 1], [4, 5]]),
        ("---A--T--", [[0, 3], [1, 5], [2, 7]]),
    ]


@pytest.mark.parametrize("i", range(3))
def test_decompose_gapped_seq_sequences(gap_seqs, i, dna_alphabet):
    seq, gap_coords = gap_seqs[i]
    dna = c3_moltype.get_moltype("dna")
    got_ungapped, got_map = c3_seq_storage.decompose_gapped_seq(
        dna.make_seq(seq=seq),
        alphabet=dna_alphabet,
    )
    expect = dna_alphabet.to_indices(seq.replace("-", ""))
    assert numpy.array_equal(got_ungapped, expect)
    assert numpy.array_equal(got_map, gap_coords)


@pytest.mark.parametrize("i", range(3))
def test_decompose_gapped_seq_str(gap_seqs, i, dna_alphabet):
    seq, gap_coords = gap_seqs[i]
    got_ungapped, got_map = c3_seq_storage.decompose_gapped_seq(
        seq,
        alphabet=dna_alphabet,
    )
    expect = dna_alphabet.to_indices(seq.replace("-", ""))
    assert numpy.array_equal(got_ungapped, expect)
    assert numpy.array_equal(got_map, gap_coords)


def test_decompose_gapped_seq_str_all_gaps(dna_alphabet):
    parent_seq = "-----"
    expect_gaplen = numpy.array([len(parent_seq)])
    got_ungap, got_map = c3_seq_storage.decompose_gapped_seq(
        parent_seq,
        alphabet=dna_alphabet,
    )
    expect = numpy.array([])
    assert numpy.array_equal(got_ungap, expect)
    assert got_map[:, 1] == expect_gaplen


def test_decompose_gapped_seq_str_no_gaps(dna_alphabet):
    parent_seq = "ACTGC"
    got_ungap, got_map = c3_seq_storage.decompose_gapped_seq(
        parent_seq,
        alphabet=dna_alphabet,
    )
    expect = dna_alphabet.to_indices(parent_seq)
    assert numpy.array_equal(got_ungap, expect)
    assert got_map.size == 0


def test_decompose_gapped_seq_arr_all_gaps(dna_alphabet):
    parent_seq = dna_alphabet.to_indices("-----")
    got_ungap, got_map = c3_seq_storage.decompose_gapped_seq(
        parent_seq,
        alphabet=dna_alphabet,
    )
    assert got_ungap.size == 0
    assert numpy.array_equal(got_map, numpy.array([[0, 5]]))


def test_decompose_gapped_seq_arr_no_gaps(dna_alphabet):
    parent_seq = dna_alphabet.to_indices("ACTGC")
    got_ungap, got_empty_arr = c3_seq_storage.decompose_gapped_seq(
        parent_seq,
        alphabet=dna_alphabet,
    )
    assert numpy.array_equal(got_ungap, parent_seq)
    assert got_empty_arr.size == 0


@pytest.mark.parametrize("i", range(3))
def test_decompose_gapped_seq_arr(gap_seqs, i, dna_alphabet):
    seq, gap_coords = gap_seqs[i]
    seq = dna_alphabet.to_indices(seq)
    got_ungapped, got_map = c3_seq_storage.decompose_gapped_seq(
        seq,
        alphabet=dna_alphabet,
    )
    expect = seq[seq != 4]  # gap_char = 4
    assert numpy.array_equal(got_ungapped, expect)
    assert numpy.array_equal(got_map, gap_coords)


@pytest.mark.parametrize("i", range(3))
def test_decompose_gapped_seq_arr_dispatch_equal(gap_seqs, i, dna_alphabet):
    """decompose_gapped_seq should return the same gap coords when input is a string/array/bytes"""
    seq_str, _ = gap_seqs[i]
    seq_array = dna_alphabet.to_indices(seq_str)
    seq_bytes = dna_alphabet.array_to_bytes(seq_array)
    seq_from_str, gaps_from_str = c3_seq_storage.decompose_gapped_seq(
        seq_str,
        alphabet=dna_alphabet,
    )
    seq_from_array, gaps_from_arr = c3_seq_storage.decompose_gapped_seq(
        seq_array,
        alphabet=dna_alphabet,
    )
    seq_from_bytes, gaps_from_bytes = c3_seq_storage.decompose_gapped_seq(
        seq_bytes,
        alphabet=dna_alphabet,
    )
    assert numpy.array_equal(gaps_from_str, gaps_from_arr)
    assert numpy.array_equal(gaps_from_arr, gaps_from_bytes)
    assert numpy.array_equal(seq_from_str, seq_from_array)
    assert numpy.array_equal(seq_from_array, seq_from_bytes)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_str(aligned_dict, seqid, dna_moltype):
    """str() of an Aligned instance should return gapped sequence cast to a string"""
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype=dna_moltype)
    aligned = aln.seqs[seqid]
    got = str(aligned)
    expect = aligned_dict[seqid]
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_array(aligned_dict, seqid, dna_moltype):
    """array() of an Aligned instance should return gapped sequence as an array"""
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype=dna_moltype)
    aligned = aln.seqs[seqid]
    got = numpy.array(aligned)
    expect = dna_moltype.degen_gapped_alphabet.to_indices(aligned_dict[seqid])
    assert numpy.array_equal(got, expect)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_bytes(aligned_dict, seqid, dna_moltype):
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype=dna_moltype)
    aligned = aln.seqs[seqid]
    got = bytes(aligned)
    expect = dna_moltype.degen_gapped_alphabet.array_to_bytes(
        dna_moltype.degen_gapped_alphabet.to_indices(aligned_dict[seqid]),
    )
    assert got == expect


@pytest.mark.parametrize("start", range(6))
@pytest.mark.parametrize("stop", range(6))
@pytest.mark.parametrize("step", range(1, 4))
@pytest.mark.parametrize(
    "seqid",
    ["seq1", "seq2", "seq3", "seq4", "seq5", "seq6", "seq7"],
)
def test_aligned_getitem_slice(gapped_seqs_dict, seqid, start, stop, step):
    aln = c3_alignment.make_aligned_seqs(gapped_seqs_dict, moltype="dna")
    al = aln.seqs[seqid]
    got = al[start:stop:step]
    expect = gapped_seqs_dict[seqid][start:stop:step]
    assert str(got) == expect

    got1 = got.gapped_seq
    assert got1 == expect

    # Aligned.seq should return the sequence without gaps
    got2 = got.seq
    expect = expect.replace("-", "")
    assert got2 == expect


@pytest.mark.parametrize(
    "seqid",
    ["seq1", "seq2", "seq3", "seq4", "seq5", "seq6", "seq7"],
)
@pytest.mark.parametrize("i", range(6))
def test_aligned_getitem_int(gapped_seqs_dict, seqid, i):
    aln = c3_alignment.make_aligned_seqs(gapped_seqs_dict, moltype="dna")
    al = aln.seqs[seqid]
    assert isinstance(al, c3_alignment.Aligned)
    got = al[i]
    expect = gapped_seqs_dict[seqid][i]
    assert str(got) == expect


@pytest.mark.parametrize(
    ("raw_seq", "coords"),
    [("ACGGTAAAG", ((2, 4), (5, 8))), ("CCC---CCC", ((0, 3), (6, 9)))],
)
def test_aligned_getitem_featuremap(raw_seq, coords):
    dna = c3_moltype.get_moltype("dna")
    im, seq = dna.make_seq(seq=raw_seq).parse_out_gaps()
    assert not seq.has_annotation_db()
    gaps = numpy.array([im.gap_pos, im.cum_gap_lengths]).T
    asd = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
        seqs={"seq1": numpy.array(seq)},
        gaps={"seq1": gaps},
        alphabet=dna.most_degen_alphabet(),
    )
    aln = c3_alignment.make_aligned_seqs(asd, moltype=dna)
    ia = aln.seqs["seq1"]
    length = len(raw_seq)
    fmap = FeatureMap(spans=[Span(s, e) for s, e in coords], parent_length=length)
    expect = "".join(raw_seq[s:e] for s, e in fmap.get_coordinates())
    got = ia[fmap]
    assert str(got) == expect
    assert not aln.has_annotation_db()


@pytest.fixture
def aligned():
    data = {
        "seq1": "AAAGG--GGG-AACCCT",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    return aln.seqs["seq1"]


def test_aligned_getitem_featuremap_allgap(aligned):
    fmap = FeatureMap(spans=[LostSpan(4)], parent_length=0)
    sliced = aligned[fmap]
    assert not sliced


def test_aligned_getitem_featuremap_multi_spans(aligned):
    #                      1111111
    #            01234567890123456
    #             ***   **    ***
    # raw_seq = "AAAGG--GGG-AACCCT"  # noqa: ERA001, RUF100
    #            01234  567 890123
    #                         1111

    fmap = FeatureMap.from_locations(
        locations=[(1, 4), (7, 9), (13, 16)],
        parent_length=17,
    )
    sliced = aligned[fmap]
    assert str(sliced) == "AAGGGCCC"


def test_aligned_getitem_raises(gapped_seqs_dict):
    aln = c3_alignment.make_aligned_seqs(gapped_seqs_dict, moltype="dna")
    al = aln.seqs["seq1"]
    with pytest.raises(NotImplementedError):
        _ = al[(9.0, 20.0)]


@pytest.mark.parametrize(
    "seqid",
    ["seq1", "seq2", "seq3", "seq4", "seq5", "seq6", "seq7"],
)
def test_aligned_iter(seqid, gapped_seqs_dict):
    aln = c3_alignment.make_aligned_seqs(gapped_seqs_dict, moltype="dna")
    aligned = aln.seqs[seqid]
    for i, got in enumerate(aligned):
        expect = gapped_seqs_dict[seqid][i]  # directly index the sequence
        assert got == expect


@pytest.mark.parametrize("seqid", ["seq0", "seq1", "seq2"])
def test_aligned_seqs_data_init(seqid, gap_seqs, dna_alphabet):
    """test initialisation of AlignedSeqsData object with dictionary of ungapped
    sequences and dictionary of gap coordinates and cumulated gap lengths"""
    seqs = {f"seq{i}": seq.replace("-", "") for i, (seq, _) in enumerate(gap_seqs)}
    gaps = {
        f"seq{i}": numpy.array(gaps, dtype=numpy.int32)
        for i, (_, gaps) in enumerate(gap_seqs)
    }
    ad = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
        seqs={**seqs},
        gaps=gaps,
        alphabet=dna_alphabet,
    )
    got = ad.get_seq_str(seqid=seqid)
    assert got == seqs[seqid]
    assert numpy.array_equal(ad.get_gaps(seqid=seqid), gaps[seqid])


@pytest.mark.parametrize(
    "kwargs",
    [
        {"offset": {"s4": 1}},
        {"gaps": {"s4": numpy.array([[0, 1]])}},
        {"ungapped_seqs": {"s4": numpy.array([1, 2, 3])}},
    ],
)
def test_aligned_seqs_data_init_check_raises(dna_alphabet, kwargs):
    raw = (
        "A---CTG-C",
        "-GTAC----",
        "---A--T--",
    )
    gapped = numpy.array([dna_alphabet.to_indices(seq) for seq in raw])
    names = "s1", "s2", "s3"
    with pytest.raises(ValueError):
        c3_seq_storage.AlignedSeqsData(
            gapped_seqs=gapped,
            names=names,
            alphabet=dna_alphabet,
            **kwargs,
        )


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4", "seq5"])
@pytest.mark.parametrize("data_type", [str, numpy.array, bytes])
def test_aligned_seqs_data_init_gapped(
    gapped_seqs_dict,
    seqid,
    data_type,
    dna_alphabet,
    dna_moltype,
):
    """AlignedSeqsData should handle data from gapped sequences correctly,
    including edge cases (all gaps, no gaps, etc)"""

    typed_data = {
        name: make_typed(seq, data_type=data_type, moltype=dna_moltype)
        for name, seq in gapped_seqs_dict.items()
    }

    seq_data = {
        name: c3_seq_storage.decompose_gapped_seq(seq, alphabet=dna_alphabet)[0]
        for name, seq in typed_data.items()
    }
    gap_data = {
        name: c3_seq_storage.decompose_gapped_seq(seq, alphabet=dna_alphabet)[1]
        for name, seq in typed_data.items()
    }
    asd = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
        seqs=seq_data,
        gaps=gap_data,
        alphabet=dna_alphabet,
    )
    assert asd.align_len == 6
    assert asd.get_gapped_seq_str(seqid=seqid) == gapped_seqs_dict[seqid]


@pytest.mark.parametrize("data_type", [str, numpy.array, bytes])
def test_aligned_seqs_data_unequal_seqlens_raises(data_type, dna_alphabet, dna_moltype):
    """from_seqs for AlignedSeqsData should raise an error if sequences are of unequal length"""
    data = {
        "seq1": make_typed("A-A", data_type=data_type, moltype=dna_moltype),
        "seq2": make_typed("AAAAAAA--", data_type=data_type, moltype=dna_moltype),
    }
    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    # directly creating an AlignedSeqsData object should also raise an error
    seq_data = {
        name: c3_seq_storage.decompose_gapped_seq(seq, alphabet=dna_alphabet)[0]
        for name, seq in data.items()
    }
    gap_data = {
        name: c3_seq_storage.decompose_gapped_seq(seq, alphabet=dna_alphabet)[1]
        for name, seq in data.items()
    }
    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
            seqs=seq_data,
            gaps=gap_data,
            alphabet=dna_alphabet,
        )


def test_from_seqs_and_gaps(dna_alphabet):
    # AlignedSeqsData should be able to be constructed from sequences and gap maps
    seqs = {"seq1": "ACCTA", "seq2": ""}
    gaps = {"seq1": numpy.array([[0, 1]]), "seq2": numpy.array([[0, 6]])}
    asd = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
        seqs=seqs,
        gaps=gaps,
        alphabet=dna_alphabet,
    )
    assert asd.get_seq_str(seqid="seq1") == "ACCTA"
    assert asd.get_gapped_seq_str(seqid="seq1") == "-ACCTA"
    assert asd.get_seq_str(seqid="seq2") == ""
    assert asd.get_gapped_seq_str(seqid="seq2") == "------"


def test_from_seqs_and_gaps_diff_seq_lens_raises(dna_alphabet):
    seqs = {"seq1": "ACCTA", "seq2": "A"}
    gaps = {"seq1": numpy.array([[0, 1]]), "seq2": numpy.array([[0, 1]])}
    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
            seqs=seqs,
            gaps=gaps,
            alphabet=dna_alphabet,
        )


def test_from_seqs_and_gaps_diff_keys_raises(dna_alphabet):
    seqs = {"seq1": "ACCTA", "seq2": "A"}
    gaps = {"seq1": numpy.array([[0, 1]]), "seq3": numpy.array([[0, 1]])}
    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
            seqs=seqs,
            gaps=gaps,
            alphabet=dna_alphabet,
        )


@pytest.mark.parametrize(("seqid", "i"), [("seq1", 0), ("seq2", 1), ("seq3", 2)])
def test_from_names_and_array(dna_alphabet, seqid, i):
    names = ["seq1", "seq2", "seq3"]
    data = numpy.array([[0, 1, 2, 3], [3, 2, 1, 0], [4, 4, 4, 4]])
    asd = c3_seq_storage.AlignedSeqsData.from_names_and_array(
        names=names,
        data=data,
        alphabet=dna_alphabet,
    )
    assert asd.names == ("seq1", "seq2", "seq3")
    got = asd.get_gapped_seq_array(seqid=seqid)
    expect = data[i]
    assert numpy.array_equal(got, expect)


def test_from_names_and_array_empty_raises(dna_alphabet):
    names = []
    data = numpy.array([]).reshape(0, 0)

    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_names_and_array(
            names=names,
            data=data,
            alphabet=dna_alphabet,
        )


def test_from_names_and_array_mismatched_length(dna_alphabet):
    names = ["seq1", "seq2"]
    data = numpy.array([[1, 0, 1], [0, 1, 0], [1, 1, 1]])

    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_names_and_array(
            names=names,
            data=data,
            alphabet=dna_alphabet,
        )


def test_aligned_seqs_data_diff_keys_raises(dna_alphabet):
    """AlignedSeqsData expect identical keys in seqs and gaps"""
    seqs = {"seq1": numpy.array([2, 1]), "seq2": numpy.array([2, 0, 3, 1])}
    gaps = {
        "seq1": numpy.array([[1, 3]], dtype=numpy.int32),
        "seq3": numpy.array([[0, 1]], dtype=numpy.int32),
    }

    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
            seqs=seqs,
            gaps=gaps,
            alphabet=dna_alphabet,
        )
    # assert that it would work if we indeed had the same keys
    gaps["seq2"] = gaps.pop("seq3")
    asd = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
        seqs=seqs,
        gaps=gaps,
        alphabet=dna_alphabet,
    )
    got = asd.get_seq_str(seqid="seq1")
    assert got == "AC"


def test_aligned_seqs_data_omit_seqs_gaps_raises(dna_alphabet):
    with pytest.raises(ValueError):
        _ = c3_seq_storage.AlignedSeqsData.from_seqs_and_gaps(
            seqs={},
            gaps={},
            alphabet=dna_alphabet,
        )


def test_aligned_seqs_data_names(aligned_dict, dna_alphabet):
    got = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    assert isinstance(got, c3_seq_storage.AlignedSeqsData)
    assert got.names == ("seq1", "seq2", "seq3", "seq4")


def test_aligned_seqs_data_len(aligned_dict, dna_alphabet):
    got = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    assert len(got) == len(aligned_dict["seq1"])
    assert got.align_len == len(aligned_dict["seq1"])


@pytest.mark.parametrize(
    ("seqid", "index"),
    [("seq1", 0), ("seq2", 1), ("seq3", 2), ("seq4", 3)],
)
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_getitem(seqid, index, aligned_array_dict, moltype, request):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got_with_seqid = numpy.array(ad[seqid])
    got_with_index = numpy.array(ad[index])

    expect = aligned_array_dict[seqid]

    assert numpy.array_equal(got_with_seqid, expect)
    assert numpy.array_equal(got_with_index, expect)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_get_seq_array(aligned_array_dict, seqid, moltype, request):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got = ad.get_seq_array(seqid=seqid)
    expect = aligned_array_dict[seqid]  # get original data
    expect = expect[expect != 4]  # remove gaps
    assert numpy.array_equal(got, expect)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_get_gapped_seq_array(
    aligned_array_dict,
    seqid,
    moltype,
    request,
):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got = ad.get_gapped_seq_array(seqid=seqid)  # get original data
    expect = aligned_array_dict[seqid]
    assert numpy.array_equal(got, expect)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_view_cast(
    aligned_array_dict,
    seqid,
    moltype,
    request,
):
    moltype = request.getfixturevalue(moltype)
    alpha = moltype.degen_gapped_alphabet
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=alpha,
    )
    got = ad[seqid]
    # the default conversion by array, str or bytes is of the gapped sequence
    expect_array = aligned_array_dict[seqid]
    assert numpy.array_equal(numpy.array(got), expect_array)
    expect_str = alpha.from_indices(expect_array)
    assert str(got) == expect_str
    assert bytes(got) == expect_str.encode("utf-8")


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_get_seq_str(aligned_array_dict, seqid, moltype, request):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got = ad.get_seq_str(seqid=seqid)
    expect = moltype.degen_gapped_alphabet.from_indices(aligned_array_dict[seqid])
    expect = expect.replace("-", "")  # remove gaps
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_get_gapped_seq_str(
    aligned_array_dict,
    seqid,
    moltype,
    request,
):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got = ad.get_gapped_seq_str(seqid=seqid)
    expect = moltype.degen_gapped_alphabet.from_indices(aligned_array_dict[seqid])
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_get_seq_bytes(aligned_array_dict, seqid, moltype, request):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got = ad.get_seq_bytes(seqid=seqid)
    raw = aligned_array_dict[seqid]
    raw = raw[raw != 4]
    expect = moltype.degen_gapped_alphabet.array_to_bytes(raw)
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
@pytest.mark.parametrize("moltype", ["dna_moltype", "rna_moltype"])
def test_aligned_seqs_data_get_gapped_seq_bytes(
    aligned_array_dict,
    seqid,
    moltype,
    request,
):
    moltype = request.getfixturevalue(moltype)
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=moltype.degen_gapped_alphabet,
    )
    got = ad.get_gapped_seq_bytes(seqid=seqid)
    raw = aligned_array_dict[seqid]
    expect = moltype.degen_gapped_alphabet.array_to_bytes(raw)
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_seqs_data_get_seq_length(seqid, aligned_dict, dna_alphabet):
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    raw = aligned_dict[seqid].replace("-", "")
    assert ad.get_seq_length(seqid) == len(raw)


def test_aligned_seqs_data_add_seqs(dna_alphabet):
    data = {"seq1": "ACGT-", "seq2": "ACG-T", "seq3": "A---T"}
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    new_data = {"seq4": "ACGTT", "seq5": "ACG--", "seq6": "-----"}
    new_ad = ad.add_seqs(new_data)
    assert new_ad.names == ("seq1", "seq2", "seq3", "seq4", "seq5", "seq6")


def test_aligned_seqs_data_add_seqs_keeps_reversed(dna_alphabet):
    data = {"seq1": "ACGT-", "seq2": "ACG-T"}
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=data, alphabet=dna_alphabet, reversed_seqs={"seq1"}
    )
    new_ad = ad.add_seqs({"seq3": "A---T"})
    assert new_ad.reversed_seqs == frozenset({"seq1"})


@pytest.mark.parametrize(
    ("old_alphabet", "new_alphabet"),
    [
        (c3_moltype.DNA.degen_gapped_alphabet, c3_moltype.RNA.degen_gapped_alphabet),
        (c3_moltype.ASCII.alphabet, c3_moltype.DNA.degen_gapped_alphabet),
    ],
)
def test_aligned_seqs_data_to_alphabet_keeps_reversed(old_alphabet, new_alphabet):
    data = {"seq1": "ACGT-", "seq2": "ACG-T"}
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=data, alphabet=old_alphabet, reversed_seqs={"seq1"}
    )
    got = ad.to_alphabet(new_alphabet)
    assert got.reversed_seqs == frozenset({"seq1"})


def test_alignment_to_moltype_keeps_strand_of_reversed_seq():
    seq = c3_moltype.DNA.make_seq(seq="AAACCCGGGT", name="a")
    aln = c3_alignment.make_aligned_seqs(
        {"a": seq.rc(), "b": "TTTTTTTTTT"}, moltype="dna"
    )
    got = aln.to_moltype("rna")
    assert got.get_seq("a").parent_coordinates() == ("a", 0, 10, -1)


def test_alignment_add_seqs_keeps_strand_of_reversed_seq():
    seq = c3_moltype.DNA.make_seq(seq="AAACCCGGGT", name="a")
    seq.add_feature(biotype="gene", name="g1", spans=[(0, 4)])
    aln = c3_alignment.make_aligned_seqs(
        {"a": seq.rc(), "b": "TTTTTTTTTT"}, moltype="dna"
    )
    got = aln.add_seqs({"z": "GGGGGGGGGG"})
    assert got.get_seq("a").parent_coordinates() == ("a", 0, 10, -1)
    (feature,) = got.get_seq("a").get_features(name="g1")
    assert str(feature.get_slice()) == "AAAC"


def test_aligned_seqs_data_add_seqs_diff_lengths_raises(dna_alphabet):
    """adding sequences of different lengths should raise an error"""

    data = {"seq1": "ACGT-", "seq2": "ACG-T"}
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    new_data = {"seq3": "AC", "seq4": "A-"}
    with pytest.raises(ValueError):
        _ = ad.add_seqs(new_data)

    new_data = {"seq3": "AAA", "seq4": "A-"}
    with pytest.raises(ValueError):
        _ = ad.add_seqs(new_data)


def test_aligned_seqs_data_add_seqs_diff_moltype_raises(dna_alphabet):
    """adding sequences of different moltype should raise an error"""
    data = {"seq1": "ACGT-", "seq2": "ACG-T"}  # DNA
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    new_data = {"seq3": "ACGU-", "seq4": "ACG-U"}  # RNA
    with pytest.raises(c3_alphabet.AlphabetError):
        _ = ad.add_seqs(new_data)


def test_aligned_seqs_data_add_seqs_duplicate_keys_raises(dna_alphabet):
    """AlignedSeqsData.add_seqs should raise an error if their are duplicated
    sequence names"""
    data = {"seq1": "ACGT-", "seq2": "ACG-T"}
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    new_data = {"seq2": "ACGT-", "seq3": "ACT-T"}  # seq2 is duplicated
    with pytest.raises(ValueError):
        _ = ad.add_seqs(new_data)

    # if we set force_unique_keys=False, it should not raise an error
    new_ad = ad.add_seqs(new_data, force_unique_keys=False)
    assert new_ad.names == ("seq1", "seq2", "seq3")


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_seqs_data_get_aligned_view(aligned_dict, seqid, dna_alphabet):
    # str on an ADV should return the gapped sequence
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    got = ad.get_view(seqid)
    assert got.parent == ad
    assert got.parent_len == ad.align_len
    assert str(got) == aligned_dict[seqid]


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_data_view_array(aligned_array_dict, dna_alphabet, seqid):
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=dna_alphabet,
    )
    view = ad.get_view(seqid)
    got = numpy.array(view)
    expect = aligned_array_dict[seqid]
    assert numpy.array_equal(got, expect)

    # directly accessing .gapped_array_value property should return the same result
    got = view.gapped_array_value
    assert numpy.array_equal(got, expect)
    # checking ungapped variant
    assert numpy.array_equal(
        view.array_value, expect[aligned_array_dict[seqid] != 4]
    )  # remove gaps


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_data_view_str(aligned_dict, dna_alphabet, seqid):
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    view = ad.get_view(seqid)
    got = str(view)
    expect = aligned_dict[seqid]
    assert got == expect

    # directly accessing .gapped_str_value property should return the same result
    got = view.gapped_str_value
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_aligned_data_view_bytes(aligned_array_dict, dna_alphabet, seqid):
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_array_dict,
        alphabet=dna_alphabet,
    )
    view = ad[seqid]
    got = bytes(view)
    expect = aligned_array_dict[seqid]
    expect = dna_alphabet.array_to_bytes(expect)  # convert to bytes
    assert got == expect

    # directly accessing .gapped_bytes_value property should return the same result
    got = view.gapped_bytes_value
    assert got == expect
    got = view.bytes_value
    assert got == expect.replace(b"-", b"")


@pytest.fixture
def simple_aln():
    return c3_alignment.make_aligned_seqs(
        {"a": "T-C", "b": "---", "c": "AAA"},
        moltype="dna",
    )


def test_alignment_array_seqs(simple_aln):
    got = simple_aln.array_seqs
    expect = numpy.array([[0, 4, 1], [4, 4, 4], [2, 2, 2]])
    assert numpy.array_equal(got, expect)


def test_alignment_array_seqs_renamed(simple_aln):
    # if the attribute ._array_seqs has been created (which happens when the
    # property .array_seqs is accessed), it should not be recreated when the
    # alignment is renamed
    orig_arr_seqs = simple_aln.array_seqs
    renamed = simple_aln.renamed_seqs(renamer=lambda x: x.upper())
    assert renamed.array_seqs is orig_arr_seqs


def test_alignment_array_seqs_take_seqs(simple_aln):
    """an alignment which has been subset should return the correct array_seqs"""
    subset = simple_aln.take_seqs(["a", "c"])
    got = subset.array_seqs
    expect = numpy.array([[0, 4, 1], [2, 2, 2]])
    assert numpy.array_equal(got, expect)


def test_alignment_array_seqs_sliced(simple_aln):
    """an alignment which has been sliced should be reflected in the array_seqs"""
    # T-C
    # ---
    # AAA
    # **

    sliced = simple_aln[:2]
    got = sliced.array_seqs
    expect = numpy.array([[0, 4], [4, 4], [2, 2]])
    assert numpy.array_equal(got, expect)

    # T-C
    # ---
    # AAA
    # * *
    sliced = simple_aln[::2]
    got = sliced.array_seqs
    expect = numpy.array([[0, 1], [4, 4], [2, 2]])
    assert numpy.array_equal(got, expect)


def test_alignment_array_seqs_reverse_complement(simple_aln):
    """reverse complementing an alignment should be reflected in the array_seqs"""
    rc = simple_aln.rc()
    got = rc.array_seqs
    # grab the raw array data and reverse complement it
    raw = simple_aln.to_dict(as_array=True)
    expect = numpy.array([rc.moltype.complement(seq[::-1]) for seq in raw.values()])
    assert numpy.array_equal(got, expect)


def test_alignment_array_positions(simple_aln):
    got = simple_aln.array_positions
    expect = numpy.array([[0, 4, 2], [4, 4, 2], [1, 4, 2]])
    assert numpy.array_equal(got, expect)


@pytest.mark.parametrize("pos_type", [list, tuple, numpy.array])
def test_alignment_array_positions_take_positions(simple_aln, pos_type):
    """an alignment which has been subset should return the correct array_positions"""
    subset = simple_aln.take_positions(pos_type([0]))
    got = subset.array_positions
    expect = numpy.array([[0, 4, 2]])
    assert numpy.array_equal(got, expect)


def test_alignment_array_positions_sliced(simple_aln):
    """an alignment which has been sliced should be reflected in the array_positions"""
    sliced = simple_aln[:2]
    got = sliced.array_positions
    expect = numpy.array([[0, 4, 2], [4, 4, 2]])
    assert numpy.array_equal(got, expect)

    sliced = simple_aln[::2]
    expect = numpy.array([[0, 4, 2], [1, 4, 2]])
    got = sliced.array_positions
    assert numpy.array_equal(got, expect)


def test_array_positions_reverse_complement(simple_aln):
    # orig:
    # T-C   041
    # ---   444
    # AAA   222

    # rc:
    # G-A   342
    # ---   444
    # TTT   000

    # iter columns should iter over columns in rc

    sliced = simple_aln[::-1]
    got = sliced.array_positions
    expect = numpy.array([[3, 4, 0], [4, 4, 0], [2, 4, 0]])
    assert numpy.array_equal(got, expect)


def test_alignment_init(aligned_dict, dna_moltype, dna_alphabet):
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    aln = c3_alignment.Alignment(seqs_data=ad, moltype=dna_moltype)
    assert aln.moltype == dna_moltype


def test_make_aligned_seqs_dict(aligned_dict):
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    assert isinstance(aln, c3_alignment.Alignment)
    # if we index a seq, it should be an Aligned instance
    assert isinstance(aln.seqs["seq1"], c3_alignment.Aligned)
    # if we use .get_seq, it should be a Sequence instance
    assert isinstance(aln.get_seq("seq1"), c3_sequence.Sequence)
    assert aln.names == ("seq1", "seq2", "seq3", "seq4")
    assert aln.to_dict() == aligned_dict


def test_make_aligned_seqs_aligned_seqs_data(aligned_dict, dna_alphabet):
    aligned_seqs_data = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    aln = c3_alignment.make_aligned_seqs(aligned_seqs_data, moltype="dna")
    assert isinstance(aln, c3_alignment.Alignment)
    assert aln.moltype.label == "dna"
    assert aln.names == ("seq1", "seq2", "seq3", "seq4")
    assert aligned_dict == aln.to_dict()


def test_make_aligned_seqs_incompatible_moltype(aligned_dict, dna_alphabet):
    ad = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=dna_alphabet,
    )
    with pytest.raises(ValueError):
        _ = c3_alignment.make_aligned_seqs(ad, moltype="rna")


def test_make_aligned_seqs_incompatible_type():
    with pytest.raises(NotImplementedError):
        _ = c3_alignment.make_aligned_seqs("TGCA", moltype="dna")


def test_alignment_get_gapped_seq():
    """Alignment.get_gapped_seq should return seq, with gaps"""
    aln = c3_alignment.make_aligned_seqs(
        {"seq1": "--TTT?", "seq2": "GATC??"},
        moltype="dna",
    )
    got = aln.get_gapped_seq(seqname="seq1")
    expect = "--TTT?"
    assert got == expect


def test_alignment_iter_positions():
    data = {"a": "AAAAAA", "b": "AAA---", "c": "AAAA--"}
    r = c3_alignment.make_aligned_seqs({k: data[k] for k in "cb"}, moltype="dna")
    assert list(r.iter_positions(pos_order=[5, 1, 3])) == list(
        map(list, ["--", "AA", "A-"]),
    )
    # reorder names
    r = c3_alignment.make_aligned_seqs(data, moltype="dna")
    cols = list(r.iter_positions())
    assert cols == list(map(list, ["AAA", "AAA", "AAA", "A-A", "A--", "A--"]))


def test_alignment_to_dict(gapped_seqs_dict):
    aln = c3_alignment.make_aligned_seqs(gapped_seqs_dict, moltype="protein")
    assert aln.to_dict() == gapped_seqs_dict


def test_alignment_get_lengths(gapped_seqs_dict):
    aln = c3_alignment.make_aligned_seqs(gapped_seqs_dict, moltype="dna")
    got = aln.get_lengths()
    expect = {name: len(seq.replace("-", "")) for name, seq in gapped_seqs_dict.items()}
    assert got == expect


@pytest.mark.parametrize(
    "moltype",
    ["rna", "dna", "protein"],
)
def test_upac_consensus_allow_gaps(moltype):
    aln = c3_alignment.make_aligned_seqs(
        {"s1": "ACGG", "s2": "ACGG", "s3": "-CGG"},
        moltype=moltype,
    )
    # default behaviour
    iupac = aln.iupac_consensus()
    assert iupac == "?CGG"

    # allow_gaps
    iupac = aln.iupac_consensus(allow_gap=False)
    assert iupac == "ACGG"


def test_alignment_to_pretty():
    """produce correct pretty print formatted text"""
    seqs = {"seq1": "ACGAANGA", "seq2": "-CGAACGA", "seq3": "ATGAACGA"}
    expect = ["seq1    ACGAANGA", "seq2    -....C..", "seq3    .T...C.."]

    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    got = aln.to_pretty(name_order=["seq1", "seq2", "seq3"])
    assert got == "\n".join(expect)

    got = aln.to_pretty(name_order=["seq1", "seq2", "seq3"], wrap=4)
    expect = [
        "seq1    ACGA",
        "seq2    -...",
        "seq3    .T..",
        "",
        "seq1    ANGA",
        "seq2    .C..",
        "seq3    .C..",
    ]
    assert got == "\n".join(expect)


def test_alignment_to_html():
    """produce correct html formatted text"""
    seqs = {"seq1": "ACG", "seq2": "-CT"}

    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    got = aln.to_html(ref_name="longest")  # name_order=['seq1', 'seq2'])
    # ensure balanced tags are in the txt
    for tag in ["<style>", "</style>", "<div", "</div>", "<table>", "</table>"]:
        assert tag in got

    ref_row = (
        '<tr><td class="label">seq1</td>'
        '<td><span class="A_dna">A</span>'
        '<span class="C_dna">C</span>'
        '<span class="G_dna">G</span></td></tr>'
    )
    other_row = (
        '<tr><td class="label">seq2</td>'
        '<td><span class="ambig_dna">-</span>'
        '<span class="C_dna">.</span>'
        '<span class="T_dna">T</span></td></tr>'
    )

    assert ref_row in got
    assert other_row in got
    assert got.find(ref_row) < got.find(other_row)

    # using different ref sequence
    ref_row = (
        '<tr><td class="label">seq2</td>'
        '<td><span class="terminal_ambig_dna">-</span>'
        '<span class="C_dna">C</span>'
        '<span class="T_dna">T</span></td></tr>'
    )
    other_row = (
        '<tr><td class="label">seq1</td>'
        '<td><span class="A_dna">A</span>'
        '<span class="C_dna">.</span>'
        '<span class="G_dna">G</span></td></tr>'
    )
    got = aln.to_html(ref_name="seq2")
    # order now changes
    assert got.find(ref_row) < got.find(other_row)


def test_alignment_to_html_text_moltype():
    """exercising producing html for text moltype"""
    seqs = {"seq1": "ACG", "seq2": "-CT"}

    aln = c3_alignment.make_aligned_seqs(seqs, moltype="text")
    got = aln.to_html(ref_name="longest")
    ref_row = (
        '<tr><td class="label">seq1</td>'
        '<td><span class="A_text">A</span>'
        '<span class="C_text">C</span>'
        '<span class="G_text">G</span></td></tr>'
    )
    other_row = (
        '<tr><td class="label">seq2</td>'
        '<td><span class="ambig_text">-</span>'
        '<span class="C_text">.</span>'
        '<span class="T_text">T</span></td></tr>'
    )

    assert ref_row in got
    assert other_row in got


def test_alignment_to_html_bytes_moltype():
    """exercising producing html for text moltype"""
    seqs = {"seq1": "ACG", "seq2": "-CT"}

    aln = c3_alignment.make_aligned_seqs(seqs, moltype="bytes")
    got = aln.to_html(ref_name="longest")
    assert isinstance(got, str)


@pytest.mark.parametrize(
    ("data", "moltype", "expect"),
    [
        (
            {
                "ENSMUSG00000056468": "GCCAGGGGGAAAA",
                "ENSMUSG00000039616": "GCCCTTCAAATTT",
            },
            "dna",
            "2 x 13 dna alignment: ENSMUSG00000056468[GCCAGGGGGAAAA], ENSMUSG00000039616[GCCCTTCAAATTT]",
        ),
        (
            {
                "ENSMUSG00000039616": "GCCCTTCAAATTT",
                "ENSMUSG00000056468": "GCCAGGGGGAAAA",
            },
            "dna",
            "2 x 13 dna alignment: ENSMUSG00000039616[GCCCTTCAAATTT], ENSMUSG00000056468[GCCAGGGGGAAAA]",
        ),
        ({"a": "TCGAT"}, "dna", "1 x 5 dna alignment: a[TCGAT]"),
        ({"a": "TCGAT" * 2}, "dna", "1 x 10 dna alignment: a[TCGATTCGAT]"),
        (
            {c.lower(): c * 11 for c in "ABCDE"},
            "text",
            "5 x 11 text alignment: a[AAAAAAAAAAA], b[BBBBBBBBBBB], c[CCCCCCCCCCC], ...",
        ),
    ],
)
def test_alignment_repr(data, moltype, expect):
    seqs = c3_alignment.make_aligned_seqs(data, moltype=moltype)
    assert repr(seqs) == expect


def test_alignment_repr_truncates_at_num_pos():
    aln = c3_alignment.make_aligned_seqs(
        {"a": "ACGT" * 30, "b": "TTTT" * 30},
        moltype="dna",
    )
    assert repr(aln) == f"2 x 120 dna alignment: a[{'ACGT' * 15}...], b[{'T' * 60}...]"


def test_alignment_repr_uses_policy():
    aln = c3_alignment.make_aligned_seqs(
        {"a": "ACGTACGT", "b": "TTTTTTTT"},
        moltype="dna",
    )
    aln.set_repr_policy(num_pos=4)
    assert repr(aln) == "2 x 8 dna alignment: a[ACGT...], b[TTTT...]"


def test_alignment_repr_uses_environ(monkeypatch):
    monkeypatch.setenv("COGENT3_ALIGNMENT_REPR_POLICY", "num_pos=4")
    aln = c3_alignment.make_aligned_seqs(
        {"a": "ACGTACGT", "b": "TTTTTTTT"},
        moltype="dna",
    )
    assert repr(aln) == "2 x 8 dna alignment: a[ACGT...], b[TTTT...]"


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_seqcoll_counts_per_seq(mk_cls):
    data = {"a": "", "b": ""}
    coll = mk_cls(data, moltype="dna")
    got = coll.counts_per_seq()
    assert numpy.allclose(got, 0)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_seqcoll_repr_html(mk_cls):
    data = {"a": "", "b": ""}
    coll = mk_cls(data, moltype="dna")
    got = coll.to_html()
    assert isinstance(got, str)


@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_alignment_getitem_slice(aligned_dict, seqid):
    """slicing an alignment should propogate the slice to aligned instances"""
    start = 1
    stop = 5
    step = 3
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    sliced_aln = aln[start:stop:step]
    got = sliced_aln.get_seq(seqid)
    expect = aligned_dict[seqid][start:stop:step].replace("-", "")
    assert got == expect


@pytest.mark.parametrize("index", [0, 1, 2, 3])
@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_alignment_getitem_int(aligned_dict, index, seqid):
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    got = aln[index].get_gapped_seq(seqid)
    expect = aligned_dict[seqid][index]
    assert got == expect


def test_alignment_getitem_raises(aligned_dict):
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    with pytest.raises(NotImplementedError):
        _ = aln[1.0]


@pytest.mark.parametrize("start", range(6))
@pytest.mark.parametrize("stop", range(6))
@pytest.mark.parametrize("step", range(1, 3))
@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_alignment_slice_pos_step_gapped(aligned_dict, start, stop, step, seqid):
    """slicing an alignment should propogate the slice to aligned instances"""
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    sliced_aln = aln[start:stop:step]
    got = sliced_aln.seqs[seqid].gapped_seq
    expect = aligned_dict[seqid][start:stop:step]
    assert got == expect


@pytest.mark.parametrize("start", range(6))
@pytest.mark.parametrize("stop", range(6))
@pytest.mark.parametrize("step", range(1, 3))
@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_alignment_slice_pos_step_ungapped(aligned_dict, start, stop, step, seqid):
    """slicing an alignment should propogate the slice to aligned instances"""
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    sliced_aln = aln[start:stop:step]
    got = sliced_aln.seqs[seqid].seq
    expect = aligned_dict[seqid][start:stop:step].replace("-", "")
    assert got == expect


@pytest.mark.parametrize("start", range(6))
@pytest.mark.parametrize("stop", range(6))
@pytest.mark.parametrize("step", range(-3, 0))
@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_alignment_slice_neg_step_gapped(aligned_dict, start, stop, step, seqid):
    """slicing an alignment should propogate the slice to aligned instances"""
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    sliced_aln = aln[start:stop:step]
    got = sliced_aln.seqs[seqid].data.gapped_str_value
    expect = aligned_dict[seqid][start:stop:step]
    assert got == expect


@pytest.mark.parametrize("start", range(6))
@pytest.mark.parametrize("stop", range(6))
@pytest.mark.parametrize("step", range(-3, 0))
@pytest.mark.parametrize("seqid", ["seq1", "seq2", "seq3", "seq4"])
def test_alignment_slice_neg_step_ungapped(aligned_dict, start, stop, step, seqid):
    """slicing an alignment should propogate the slice to aligned instances"""
    aln = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    dna = aln.moltype
    sliced_aln = aln[start:stop:step]
    got = sliced_aln.seqs[seqid].seq
    expect = dna.complement(aligned_dict[seqid][start:stop:step].replace("-", ""))
    assert got == expect


def test_slice_align():
    """slicing alignment should work correctly"""
    data = {"seq1": "ACGACGACG", "seq2": "ACGACGACG", "seq3": "ACGACGACG"}
    alignment = c3_alignment.make_aligned_seqs(data, moltype="dna")
    sub_align = alignment[2:5]
    assert isinstance(sub_align, c3_alignment.Alignment)
    expect = {"seq1": "GAC", "seq2": "GAC", "seq3": "GAC"}
    assert sub_align.to_dict() == expect
    # slice third positions
    sub_align = alignment[2::3]
    expect = {"seq1": "GGG", "seq2": "GGG", "seq3": "GGG"}
    assert sub_align.to_dict() == expect


def test_slice_align_metadata():
    """slicing alignment preserves metadata"""
    data = {"seq1": "ACGACGACG", "seq2": "ACGACGACG", "seq3": "ACGACGACG"}
    alignment = c3_alignment.make_aligned_seqs(
        data,
        metadata={"key": "value"},
        moltype="dna",
    )
    sub_align = alignment[2:5]
    assert len(sub_align) == 3
    assert sub_align.metadata["key"] == "value"


@pytest.mark.parametrize("method", ["ic_score", "cogent3_score", "sp_score"])
def test_alignment_quality_methods(method):
    data = {
        "DogFaced": "TG----AATATGT------GAAAGAG",
        "FreeTaile": "TTGAAGAATATGT------GAAAGAG",
        "LittleBro": "CTGAAGAACCTGTGAAAGTGAAAGAG",
    }
    expected_score = {
        "cogent3_score": -123.0,
        "ic_score": 32.93032499,
        "sp_score": -25.25687109,
    }[method]
    aln = c3_alignment.make_aligned_seqs(
        data,
        moltype="dna",
        metadata={"align_params": {"lnL": -123.0}},
    )
    app = get_app(method)
    score = app(aln)
    assert numpy.allclose(score, expected_score)


def test_alignment_quality():
    """check alignment method correctly invokes underlying app"""
    aln = c3_alignment.make_aligned_seqs(
        ["AAAC", "ACGC", "AGCC", "A-TC"],
        moltype="dna",
    )
    got = aln.alignment_quality(equifreq_mprobs=False)
    expect = (
        2 * numpy.log2(1 / 0.4)
        + numpy.log2(1 / (4 * 0.4))
        + (1 / 2) * numpy.log2(1 / (8 / 15))
        + (1 / 4) * numpy.log2(1 / (4 / 15))
    )
    assert numpy.all(got == expect)


def test_variable_positions():
    """correctly identify variable positions"""
    new_seqs = {"A": "-CG-C", "B": "ACAA?", "C": "GCGAC"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    assert aln.variable_positions(include_gap_motif=True) == (0, 2, 3, 4)
    assert aln.variable_positions(include_gap_motif=False) == (0, 2)
    new_seqs = {"A": "GCGAC", "B": "GCGAC", "C": "GCGAC"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    assert aln.variable_positions(include_gap_motif=True) == ()
    assert aln.variable_positions(include_gap_motif=False) == ()
    new_seqs = {"A": "-CG?C-", "B": "ACAAYA", "C": "GCGACA"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    assert aln.variable_positions(include_gap_motif=False, include_ambiguity=True) == (
        0,
        2,
        3,
        4,
    )
    assert aln.variable_positions(include_gap_motif=True, include_ambiguity=True) == (
        0,
        2,
        3,
        4,
        5,
    )


def test_variable_positions_motif_length():
    """correctly identify variable positions"""
    #                 *  - ?
    new_seqs = {"A": "-CG-CA", "B": "ACGACA", "C": "GCGACY"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    # only the first dinucleotide is variable if gaps and ambigs disallowed
    assert aln.variable_positions(
        motif_length=2,
        include_gap_motif=False,
        include_ambiguity=False,
    ) == (0, 1)
    # if gaps are allowed, the second dinucleotide is also variable
    assert aln.variable_positions(
        motif_length=2,
        include_gap_motif=True,
        include_ambiguity=False,
    ) == (0, 1, 2, 3)
    # if no gaps but ambig allowed, the third dinucleotide is also variable
    assert aln.variable_positions(
        motif_length=2,
        include_gap_motif=False,
        include_ambiguity=True,
    ) == (0, 1, 4, 5)
    # if gaps and ambig allowed all are variable
    assert aln.variable_positions(
        motif_length=2,
        include_gap_motif=True,
        include_ambiguity=True,
    ) == (0, 1, 2, 3, 4, 5)
    # variable remains modulo motif_length
    new_seqs = {"A": "-CG-CAA", "B": "ACGACAC", "C": "GCGACYG"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    assert aln.variable_positions(
        motif_length=2,
        include_gap_motif=True,
        include_ambiguity=True,
    ) == (0, 1, 2, 3, 4, 5)


def test_alignment_counts_per_pos():
    """correctly count motifs"""
    exp = numpy.array(
        [
            [1, 1, 1, 0],
            [0, 2, 0, 1],
            [0, 0, 3, 0],
            [1, 1, 0, 1],
            [0, 0, 3, 0],
            [1, 1, 0, 1],
        ],
    )

    exp_gap = numpy.array(
        [
            [1, 1, 0, 1, 0],
            [0, 2, 0, 0, 1],
            [0, 0, 3, 0, 0],
            [0, 2, 0, 1, 0],
            [0, 1, 2, 0, 0],
            [0, 2, 0, 1, 0],
        ],
    )

    aln = c3_alignment.make_aligned_seqs(
        {"s1": "TCAGAG", "s2": "CCACAC", "s3": "AGATAT"},
        moltype="dna",
    )
    obs = aln.counts_per_pos()
    assert numpy.array_equal(obs.array, exp)
    assert numpy.array_equal(obs.motifs, tuple(aln.moltype.alphabet))
    obs = aln.counts_per_pos(motif_length=2)
    assert numpy.array_equal(obs[0, "TC"], 1)
    assert numpy.array_equal(obs[1, "AC"], 1)
    assert numpy.array_equal(obs[2, "AC"], 1)
    aln = c3_alignment.make_aligned_seqs(
        {"s1": "TCAGAG", "s2": "CCACAC", "s4": "G-ACCC"},
        moltype="dna",
    )
    obs = aln.counts_per_pos(allow_gap=True)
    assert numpy.array_equal(obs.array, exp_gap)
    aln = c3_alignment.make_aligned_seqs(
        {"s1": "-RAT", "s2": "ACCT", "s3": "GTGT"},
        moltype="dna",
    )
    c = aln.counts_per_pos(include_ambiguity=False, allow_gap=True)
    assert numpy.array_equal(set(c.motifs), set("ACGT-"))


def test_variable_positions_rc():
    """correctly identify variable positions"""
    #                      *
    new_seqs = {"A": "ACGACAC", "B": "ACGACGC", "C": "ACGACAC"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    # only the first dinucleotide is variable if gaps and ambigs disallowed
    assert aln.variable_positions() == (5,)
    # rc
    rc = aln.rc()
    assert rc.variable_positions() == (1,)

    assert aln.variable_positions(motif_length=2) == (4, 5)
    assert rc.variable_positions(motif_length=2) == (0, 1)


def test_variable_positions_motif_length_sliced():
    """correctly identify variable positions"""
    #                 *  - ?
    new_seqs = {"A": "-CG-CAC", "B": "ACGACAC", "C": "GCGACYC"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    aln = aln[1:]
    # only the first dinucleotide is variable if gaps and ambigs disallowed
    assert (
        aln.variable_positions(
            motif_length=2,
            include_gap_motif=False,
            include_ambiguity=False,
        )
        == ()
    )
    # if gaps are allowed, the second dinucleotide is also variable
    got = aln.variable_positions(
        motif_length=2,
        include_gap_motif=True,
        include_ambiguity=False,
    )
    assert got == (2, 3)
    got = aln.variable_positions(
        motif_length=2,
        include_gap_motif=False,
        include_ambiguity=True,
    )
    assert got == (4, 5)


def test_variable_positions_motif_length_sliced_rc():
    """correctly identify variable positions"""
    #                 *  - ?
    new_seqs = {"A": "-CG-CAC", "B": "ACGACAC", "C": "GCGACYC"}
    aln = c3_alignment.make_aligned_seqs(new_seqs, moltype="dna")
    aln = aln[1:].rc()
    # only the first dinucleotide is variable if gaps and ambigs disallowed
    assert (
        aln.variable_positions(
            motif_length=2,
            include_gap_motif=False,
            include_ambiguity=False,
        )
        == ()
    )
    # if gaps are allowed, the second dinucleotide is also variable
    got = aln.variable_positions(
        motif_length=2,
        include_gap_motif=True,
        include_ambiguity=False,
    )
    assert got == (2, 3)
    got = aln.variable_positions(
        motif_length=2,
        include_gap_motif=False,
        include_ambiguity=True,
    )
    assert got == (0, 1)


def test_get_position_indices():
    """get_position_indices should return names of cols where f(col)"""

    def gap_1st(x):
        return x[0] == "-"

    def gap_2nd(x):
        return x[1] == "-"

    def gap_3rd(x):
        return x[2] == "-"

    def is_list(x):
        return isinstance(x, list)

    gaps = c3_alignment.make_aligned_seqs(
        {"a": "AAAAAAA", "b": "A--A-AA", "c": "AA-----"},
        moltype="dna",
    )

    assert gaps.get_position_indices(gap_1st) == []
    assert gaps.get_position_indices(gap_2nd) == [1, 2, 4]
    assert gaps.get_position_indices(gap_3rd) == [2, 3, 4, 5, 6]
    assert gaps.get_position_indices(is_list) == [0, 1, 2, 3, 4, 5, 6]
    # should be able to negate
    assert gaps.get_position_indices(gap_2nd, negate=True) == [0, 3, 5, 6]
    assert gaps.get_position_indices(gap_1st, negate=True) == [0, 1, 2, 3, 4, 5, 6]
    assert gaps.get_position_indices(is_list, negate=True) == []


def test_iupac_consensus_rna():
    """Alignment iupac_consensus should use RNA IUPAC symbols correctly"""
    aln = c3_alignment.make_aligned_seqs(
        {
            "seq1": "UCAGN-UCAGN-UCAGN-UCAGAGCAUN-",
            "seq2": "UUCCAAGGNN--UUCCAAGGNNAGCAG--",
            "seq3": "UUCCAAGGNN--UUCCAAGGNNAGCUA--",
            "seq4": "UUUUCCCCAAAAGGGGNNNN--AGCUA--",
            "seq5": "UUUUCCCCAAAAGGGGNNNN--AGCUA--",
        },
        moltype="rna",
    )

    # following IUPAC consensus calculated by hand
    assert aln.iupac_consensus() == "UYHBN?BSNN??KBVSN?NN??AGCWD?-"


def test_iupac_consensus_dna():
    """Alignment iupac_consensus should use DNA IUPAC symbols correctly"""
    aln = c3_alignment.make_aligned_seqs(
        {
            "seq1": "TCAGN-TCAGN-TCAGN-TCAGAGCATN-",
            "seq2": "TTCCAAGGNN--TTCCAAGGNNAGCAG--",
            "seq3": "TTCCAAGGNN--TTCCAAGGNNAGCTA--",
            "seq4": "TTTTCCCCAAAAGGGGNNNN--AGCTA--",
            "seq5": "TTTTCCCCAAAAGGGGNNNN--AGCTA--",
        },
        moltype="dna",
    )
    # following IUPAC consensus calculated by hand
    assert aln.iupac_consensus() == "TYHBN?BSNN??KBVSN?NN??AGCWD?-"


def test_iupac_consensus_protein():
    """Alignment iupac_consensus should use protein IUPAC symbols correctly"""
    aln = c3_alignment.make_aligned_seqs(
        {
            "seq1": "ACDEFGHIKLMNPQRSTUVWY-",
            "seq2": "ACDEFGHIKLMNPQRSUUVWF-",
            "seq3": "ACDEFGHIKLMNPERSKUVWC-",
            "seq4": "ACNEFGHIKLMNPQRS-UVWP-",
        },
        moltype="protein",
    )
    # following IUPAC consensus calculated by hand
    # Test all uppper
    assert aln.iupac_consensus() == "ACBEFGHIKLMNPZRS?UVWX-"


def test_majority_consensus():
    """Alignment.majority_consensus should return commonest symbol per column"""
    # Check the exact strings expected from string transform
    aln = c3_alignment.make_aligned_seqs(
        {
            "seq1": "ACG",
            "seq2": "ACG",
            "seq3": "TTT",
        },
        moltype="dna",
    )
    assert aln.majority_consensus() == "ACG"


def test_probs_per_pos():
    """Alignment.probs_per_pos should find Pr(symbol) in each
    column"""
    # 4 seqs (easy to calculate probabilities)
    align = c3_alignment.make_aligned_seqs(
        {"seq1": "AAA", "seq2": "ACA", "seq3": "GGG", "seq4": "GUC"},
        moltype="rna",
    )
    got = align.probs_per_pos()
    # check that the column probs match the counts we expect
    expect = [
        {"A": 0.5, "G": 0.5},
        {"A": 0.25, "C": 0.25, "G": 0.25, "U": 0.25},
        {"A": 0.5, "G": 0.25, "C": 0.25},
    ]
    for pos, probs in enumerate(expect):
        for char, prob in probs.items():
            assert numpy.allclose(got[pos, char], prob)


def test_entropy_per_pos():
    """SequenceCollection.entropy_per_pos should match hand-calculated values"""
    aln = c3_alignment.make_aligned_seqs({"seq1": "ATA", "seq2": "AAA"}, moltype="dna")
    obs = aln.entropy_per_pos()
    assert numpy.allclose(obs, [0, 1, 0])
    # check what happens with only one input sequence
    aln = c3_alignment.make_aligned_seqs({"seq1": "TGC"}, moltype="dna")
    obs = aln.entropy_per_pos()
    assert numpy.allclose(obs, [0, 0, 0])


@pytest.mark.parametrize(
    "coll_maker",
    [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs],
)
def test_entropy_excluding_unobserved(coll_maker):
    """omitting unobserved motifs should not affect entropy calculation"""
    a = coll_maker({"a": "ACAGGG", "b": "AGACCC", "c": "GGCCTA"}, moltype="dna")
    entropy_excluded = a.entropy_per_seq(exclude_unobserved=True)
    entropy_unexcluded = a.entropy_per_seq(exclude_unobserved=False)
    assert numpy.allclose(entropy_excluded, entropy_unexcluded)


def test_seq_entropy_just_gaps():
    """get_seq_entropy should get entropy of each seq"""
    aln = c3_alignment.make_aligned_seqs({"a": "A---", "b": "----"}, moltype="dna")
    got = aln.entropy_per_seq()
    expect = numpy.array([0, numpy.nan], dtype=numpy.float64)

    assert numpy.allclose(got, expect, equal_nan=True)

    aln = c3_alignment.make_aligned_seqs({"a": "----", "b": "----"}, moltype="dna")
    entropy = aln.entropy_per_seq()
    assert entropy is None


def test_get_gap_array():
    aln = c3_alignment.make_aligned_seqs(
        {"seq1": "A-GN", "seq2": "TG--", "seq3": "----"},
        moltype="dna",
    )
    got = aln.get_gap_array()
    expect = numpy.array(
        [
            [False, True, False, False],
            [False, False, True, True],
            [True, True, True, True],
        ],
    )
    assert numpy.allclose(got, expect)

    got = aln.get_gap_array(include_ambiguity=False)
    expect = numpy.array(
        [
            [False, True, False, False],
            [False, False, True, True],
            [True, True, True, True],
        ],
    )


def test_alignment_get_gap_array():
    data = {
        "DogFaced": "TG-",
        "FreeTaile": "T-G",
        "LittleBro": "---",
        "BigBro": "GTT",
        "MiddleBro": "-T-",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    got = aln.get_gap_array()
    expect = numpy.array(
        [
            [False, False, True],
            [False, True, False],
            [True, True, True],
            [False, False, False],
            [True, False, True],
        ],
        dtype=bool,
    )
    assert numpy.allclose(got, expect)

    # if we slice the alignment, the gap array should reflect the slice
    sliced = aln[:2]
    got = sliced.get_gap_array()
    expect = expect[:, :2]
    assert numpy.allclose(got, expect)


def test_count_gaps_per_pos():
    """correctly compute the number of gaps"""
    data = {"a": "AAAA---GGT", "b": "CCC--GG?GT"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    # per position
    got = aln.count_gaps_per_pos(include_ambiguity=False)
    assert numpy.array_equal(got.array, [0, 0, 0, 1, 2, 1, 1, 0, 0, 0])
    got = aln.count_gaps_per_pos(include_ambiguity=True)
    assert numpy.array_equal(got.array, [0, 0, 0, 1, 2, 1, 1, 1, 0, 0])


def test_count_gaps_per_seq():
    """correctly compute the number of gaps"""
    data = {"a": "AAAA---GGT", "b": "CCC--GG?GT"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    got = aln.count_gaps_per_seq(include_ambiguity=False)
    assert numpy.array_equal(got.array, [3, 2])
    assert numpy.array_equal(got["b"], 2)
    got = aln.count_gaps_per_seq(include_ambiguity=True)
    assert numpy.array_equal(got.array, [3, 3])
    assert numpy.array_equal(got["b"], 3)
    # per seq, unique
    got = aln.count_gaps_per_seq(include_ambiguity=False, unique=True)
    assert numpy.array_equal(got.array, [1, 2])
    got = aln.count_gaps_per_seq(include_ambiguity=True, unique=True)
    assert numpy.array_equal(got.array, [2, 2])

    data = {"a": "AAAGGG", "b": "------", "c": "------"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    got = aln.count_gaps_per_seq(include_ambiguity=False, unique=True)
    assert numpy.array_equal(got.array, [6, 0, 0])
    assert numpy.array_equal(got["a"], 6)
    assert numpy.array_equal(got["b"], 0)

    # per_seq, induced_by
    data = {"a": "--ACGT---GTAC", "b": "--ACGTA--GT--", "c": "--ACGTA-AGT--"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    got = aln.count_gaps_per_seq(unique=False, induced_by=True)
    assert numpy.array_equal(got.array, [2, 1, 2])
    assert numpy.array_equal(got["b"], 1)


def test_omit_bad_seqs():
    """omit_bad_seqs should return alignment w/o seqs causing most gaps"""
    data = {
        "s1": "---ACC---TT-",
        "s2": "---ACC---TT-",
        "s3": "---ACC---TT-",
        "s4": "--AACCG-GTT-",
        "s5": "--AACCGGGTTT",
        "s6": "AGAACCGGGTT-",
    }

    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    # with defaults, excludes s6
    expect = data.copy()
    del expect["s6"]
    result = aln.omit_bad_seqs()
    assert result.to_dict() == expect
    # with quantile 0.5, just s1, s2, s3
    expect = data.copy()
    for key in ("s6", "s5"):
        del expect[key]
    result = aln.omit_bad_seqs(0.5)
    assert result.to_dict() == expect


def test_matching_ref():
    """Alignment.matching_ref returns new aln with well-aln to temp"""
    data = {
        "s1": "UC-----CU---C",
        "s2": "UC------U---C",
        "s3": "UUCCUUCUU-UUC",
        "s4": "UU-UUUU-UUUUC",
        "s5": "-------------",
    }

    aln = c3_alignment.make_aligned_seqs(data, moltype="rna")
    result = aln.matching_ref("s3", 0.9, 5)
    assert result.to_dict() == {"s3": "UUCCUUCUU-UUC", "s4": "UU-UUUU-UUUUC"}
    result2 = aln.matching_ref("s4", 0.9, 4)
    assert result2.to_dict() == {"s3": "UUCCUUCUU-UUC", "s4": "UU-UUUU-UUUUC"}
    result3 = aln.matching_ref("s1", 0.9, 4)
    assert result3.to_dict() == {
        "s2": "UC------U---C",
        "s1": "UC-----CU---C",
        "s5": "-------------",
    }

    result4 = aln.matching_ref("s3", 0.5, 13)
    assert result4.to_dict() == {"s3": "UUCCUUCUU-UUC", "s4": "UU-UUUU-UUUUC"}


def test_sliding_windows():
    """sliding_windows should return slices of alignments."""
    alignment = c3_alignment.make_aligned_seqs(
        {"seq1": "ACGTACGT", "seq2": "ACGTACGT", "seq3": "ACGTACGT"},
        moltype="dna",
    )
    result = []

    for bit in alignment.sliding_windows(5, 2):
        result += [bit]
    assert result[0].to_dict() == {"seq3": "ACGTA", "seq2": "ACGTA", "seq1": "ACGTA"}
    assert result[1].to_dict() == {"seq3": "GTACG", "seq2": "GTACG", "seq1": "GTACG"}

    result = []
    for bit in alignment.sliding_windows(5, 1):
        result += [bit]
    assert result[0].to_dict() == {"seq3": "ACGTA", "seq2": "ACGTA", "seq1": "ACGTA"}
    assert result[1].to_dict() == {"seq3": "CGTAC", "seq2": "CGTAC", "seq1": "CGTAC"}
    assert result[2].to_dict() == {"seq3": "GTACG", "seq2": "GTACG", "seq1": "GTACG"}
    assert result[3].to_dict() == {"seq3": "TACGT", "seq2": "TACGT", "seq1": "TACGT"}


def test_alignment_get_feature():
    aln = c3_alignment.make_aligned_seqs(
        {"x": "-AAAAAAAAA", "y": "TTTT--CCCT"},
        moltype="dna",
    )

    db = aln.annotation_db
    db.add_feature(seqid="y", biotype="exon", name="A", spans=[(5, 8)])
    feat = next(iter(aln.get_features(seqid="y", biotype="exon", on_alignment=False)))
    assert feat.get_slice().to_dict() == {"x": "AAA", "y": "CCT"}
    close_dbs(aln, db)


def test_alignment_distance_matrix():
    """Alignment distance_matrix should produce correct scores"""
    data = {"s1": "ACGTACGTA", "s2": "GTGTACGTA"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    dists = aln.distance_matrix(calc="hamming")
    assert dists == {("s1", "s2"): 2.0, ("s2", "s1"): 2.0}
    # and for protein
    aa = aln.get_translation()
    dists = aa.distance_matrix(calc="hamming")
    assert dists == {("s1", "s2"): 1.0, ("s2", "s1"): 1.0}

    # when there are invalid data
    data = {
        "seq1": "AGGGGGGGGGGCCCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGCGGTTTTTTTTTTTTTTTTTT",
        "seq2": "TAAAAAAAAAAGGGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCC",
        "seq3": "TACAAAAAAAAGGGGCGGGGGGGGGGGGGTTTTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCC",
    }

    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    with pytest.raises(ArithmeticError):
        # default settings cause an exception
        _ = aln.distance_matrix(calc="paralinear")
    # but setting drop_invalid=True drops seq1, the only invalid sequence
    dists = aln.distance_matrix(calc="paralinear", drop_invalid=True)
    assert list(dists.names) == ["seq2", "seq3"]


def test_alignment_sample_with_replacement():
    # test with replacement -- just verify that it rnus
    alignment = c3_alignment.make_aligned_seqs(
        {"seq1": "GATC", "seq2": "GATC"},
        moltype="dna",
    )
    sample = alignment.sample(n=100, with_replacement=True)
    assert len(sample) == 100
    # ensure that sampling with replacement works on single col alignment
    alignment1 = c3_alignment.make_aligned_seqs(
        {"seq1": "A", "seq2": "A"},
        moltype="dna",
    )
    result = alignment1.sample(with_replacement=True)
    assert len(result) == 1


def test_alignment_sample_without_replacement():
    # test with replacement -- just verify that it rnus
    alignment = c3_alignment.make_aligned_seqs(
        {"seq1": "GATC", "seq2": "GATC"},
        moltype="dna",
    )
    with pytest.raises(ValueError):
        alignment.sample(n=100, with_replacement=False)


def test_alignment_sample_tuples():
    ##### test with motif size != 1 #####
    aln = c3_alignment.make_aligned_seqs(
        {
            "seq1": "AACCDDEEFFGGHHIIKKLLMMNNPP",
            "seq2": "AACCDDEEFFGGHHIIKKLLMMNNPP",
        },
        moltype="protein",
    )
    # ensure length correct
    sample = aln.sample(n=10, motif_length=2)
    assert len(sample), 20
    # test columns alignment preserved
    seqs = list(sample.to_dict().values())
    assert seqs[0] == seqs[1]
    # ensure each char occurs twice as sampling dinucs without replacement
    for char in seqs[0]:
        assert seqs[0].count(char) == 2

    assert all(len(set(seqs[0][i : i + 2])) == 1 for i in range(0, len(seqs[0]), 2))


def test_alignment_sample_sliced():
    """sample should only return characters from current view"""
    # not a deterministic test, but has a small false positive rate of 1/1001
    data = {"seq1": "A" * 1000 + "C"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    sliced = aln[-1:]
    got = sliced.sample(n=1)
    assert got.to_dict() == {"seq1": "C"}

    rc = aln.rc()
    sliced = rc[:1]
    got = sliced.sample(n=1)
    assert got.to_dict() == {"seq1": "G"}


def test_alignment_take_positions():
    """SequenceCollection take_positions should return new alignment w/ specified pos"""
    gaps = c3_alignment.make_aligned_seqs(
        {"a": "AAAAAAA", "b": "A--A-AA", "c": "AA-----"},
        moltype="dna",
    )
    assert gaps.take_positions([5, 4, 0]).to_dict() == {
        "a": "AAA",
        "b": "A-A",
        "c": "--A",
    }

    # should be able to negate
    assert gaps.take_positions([5, 4, 0], negate=True).to_dict() == {
        "a": "AAAA",
        "b": "--AA",
        "c": "A---",
    }


def test_alignment_take_positions_sliced():
    #       012345
    #       -TAA--
    #       TTAGGG
    # slice: ***
    # pos:    **

    data = {
        "seq1": "-TAA--",
        "seq2": "TTAGGG",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    sliced = aln[1:4]
    got = sliced.take_positions([1, 2]).to_dict()
    expect = {"seq1": "AA", "seq2": "AG"}
    assert got == expect

    rev = aln.rc()
    got = rev.take_positions([1, 2]).to_dict()
    expect = {"seq1": "-T", "seq2": "CC"}
    assert got == expect


def test_alignment_take_positions_metadata():
    aln = c3_alignment.make_aligned_seqs(
        {"a": "AAAAAAA", "b": "A--A-AA", "c": "AA-----"},
        moltype="dna",
        metadata={"key": "value"},
    )
    tps = aln.take_positions([5, 4, 0])
    assert tps.metadata["key"] == "value"


def test_take_positions_if():
    """take_positions_if should return cols where f(col) is True"""

    gaps = c3_alignment.make_aligned_seqs(
        {"a": "AAAAAAA", "b": "A--A-AA", "c": "AA-----"},
        moltype="dna",
    )

    def gap_1st(x):
        return x[0] == "-"

    def gap_2nd(x):
        return x[1] == "-"

    def gap_3rd(x):
        return x[2] == "-"

    def is_list(x):
        return isinstance(x, list)

    got = gaps.take_positions_if(gap_1st).to_dict()
    assert got == {"a": "", "b": "", "c": ""}

    got = gaps.take_positions_if(gap_2nd).to_dict()
    assert got == {"a": "AAA", "b": "---", "c": "A--"}

    got = gaps.take_positions_if(gap_3rd).to_dict()
    assert got == {"a": "AAAAA", "b": "-A-AA", "c": "-----"}

    got = gaps.take_positions_if(is_list).to_dict()
    assert got == gaps.to_dict()

    # should be able to negate
    got = gaps.take_positions_if(gap_2nd, negate=True).to_dict()
    assert got == {"a": "AAAA", "b": "AAAA", "c": "A---"}

    got = gaps.take_positions_if(gap_3rd, negate=True).to_dict()
    assert got == {"a": "AA", "b": "A-", "c": "AA"}


def _make_and_filter(raw, expected, motif_length, drop_remainder):
    # a simple filter func
    aln = c3_alignment.make_aligned_seqs(raw, moltype="dna", metadata={"key": "value"})

    def func(x):
        return "-" not in "".join([str(s) for s in x])

    result = aln.filtered(
        func,
        motif_length=motif_length,
        warn=False,
        drop_remainder=drop_remainder,
    )
    assert result.to_dict() == expected
    assert result.metadata["key"] == "value"


def test_filtered():
    """filtered should return new alignment with positions consistent with
    provided callback function"""
    # a simple filter option
    raw = {"a": "ACGACGACG", "b": "CCC---CCC", "c": "AAAA--AAA"}
    _make_and_filter(raw, {"a": "ACGACG", "b": "CCCCCC", "c": "AAAAAA"}, 1, True)
    # check with motif_length = 2
    _make_and_filter(raw, {"a": "ACAC", "b": "CCCC", "c": "AAAA"}, 2, True)
    # check with motif_length = 3
    _make_and_filter(raw, {"a": "ACGACG", "b": "CCCCCC", "c": "AAAAAA"}, 3, True)


def test_filtered_drop_remainder():
    """filter allows dropping"""
    raw = {"a": "ACGACGACG", "b": "CCC---CCC", "c": "AAAA--AAA"}
    aln = c3_alignment.make_aligned_seqs(raw, moltype="dna")

    def func(x):
        return "-" not in "".join([str(s) for s in x])

    got = aln.filtered(func, motif_length=1, warn=False)
    assert len(got) == 6
    # raises an assertion if the length is not modulo

    with pytest.raises(ValueError):
        # because alignment not modulo 2
        got = aln.filtered(func, motif_length=2, drop_remainder=False)
    got = aln.filtered(func, motif_length=2, drop_remainder=True, warn=False)
    assert len(got) == 4


@pytest.mark.parametrize("renamed", [True, False])
def test_no_degenerates(renamed):
    """no_degenerates correctly excludes columns containing IUPAC ambiguity codes"""
    data = {
        "s1": "AAA CCC GGG TTT".replace(" ", ""),
        "s2": "CCC GGG T-T AAA".replace(" ", ""),
        "s3": "GGR YTT AAA CCC".replace(" ", ""),
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    aln = aln.renamed_seqs(lambda x: x.upper()) if renamed else aln
    # motif length of 1, defaults - no gaps allowed
    result = aln.no_degenerates().to_dict()
    expect = {
        "s1": "AA CC GG TTT".replace(" ", ""),
        "s2": "CC GG TT AAA".replace(" ", ""),
        "s3": "GG TT AA CCC".replace(" ", ""),
    }
    expect = {k.upper(): v for k, v in expect.items()} if renamed else expect
    assert result == expect

    # allow gaps
    result = aln.no_degenerates(allow_gap=True).to_dict()
    expect = {
        "s1": "AA CC GGG TTT".replace(" ", ""),
        "s2": "CC GG T-T AAA".replace(" ", ""),
        "s3": "GG TT AAA CCC".replace(" ", ""),
    }
    expect = {k.upper(): v for k, v in expect.items()} if renamed else expect
    assert result == expect

    # motif length of 3, defaults - no gaps allowed
    result = aln.no_degenerates(motif_length=3, allow_gap=False).to_dict()
    expect = {
        "s1": "TTT".replace(" ", ""),
        "s2": "AAA".replace(" ", ""),
        "s3": "CCC".replace(" ", ""),
    }
    expect = {k.upper(): v for k, v in expect.items()} if renamed else expect
    assert result == expect

    # allow gaps
    result = aln.no_degenerates(motif_length=3, allow_gap=True).to_dict()
    expect = {
        "s1": "GGG TTT".replace(" ", ""),
        "s2": "T-T AAA".replace(" ", ""),
        "s3": "AAA CCC".replace(" ", ""),
    }
    expect = {k.upper(): v for k, v in expect.items()} if renamed else expect
    assert result == expect


@pytest.mark.parametrize("renamed", [True, False])
def test_no_degenerates_non_divisible_length(renamed):
    # for length non-divisible by motif_length
    data = {
        "s1": "AAA CCC GGG TTT T".replace(" ", ""),
        "s2": "CCC GGG T-T AAA A".replace(" ", ""),
        "s3": "GGR YTT AAA CCC C".replace(" ", ""),
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    aln = aln.renamed_seqs(lambda x: x.upper()) if renamed else aln
    result = aln.no_degenerates(motif_length=3, allow_gap=False).to_dict()
    expect = {
        "s1": "TTT".replace(" ", ""),
        "s2": "AAA".replace(" ", ""),
        "s3": "CCC".replace(" ", ""),
    }
    expect = {k.upper(): v for k, v in expect.items()} if renamed else expect
    assert result == expect


def test_no_degenerates_bad_moltype_raises():
    """no_degenerates should raise an error if moltype has no degenerate symbols"""
    aln = c3_alignment.make_aligned_seqs({"s1": "ACGT", "s2": "ACGT"}, moltype="text")
    with pytest.raises(c3_moltype.MolTypeError):
        _ = aln.no_degenerates()


@pytest.mark.parametrize("renamed", [True, False])
def test_omit_gap_pos_motif_length(renamed):
    """consistency with different motif_length values"""
    data = {
        "seq1": "CAGGTCGACCTCGGC---------CACGAC",
        "seq2": "CAGATCGACCTCGGC---------CACGAC",
        "seq3": "CAGATCGACCTCGGT---------CACGAT",
        "seq4": "CAGATCGACCTCGGCGAACACGGCCATGAT",
        "seq5": "CCGATCGACATGGGC---------CACGAT",
        "seq6": "GCC---------------------------",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    aln = aln.renamed_seqs(lambda x: x.upper()) if renamed else aln
    got1 = aln.omit_gap_pos(motif_length=1)
    got3 = aln.omit_gap_pos(motif_length=3)
    assert len(got3) == len(got1)
    assert got3.to_dict() == got1.to_dict()


def test_omit_gap_pos():
    """Alignment omit_gap_pos should return alignment w/o positions of gaps"""
    aln = c3_alignment.make_aligned_seqs(
        {"a": "--A-BC-", "b": "-CB-A--", "c": "--D-EF-"},
        moltype="protein",
    )
    # first, check behavior when we're just acting on the cols (and not
    # trying to delete the naughty seqs).

    # default should strip out cols that are 100% gaps
    result = aln.omit_gap_pos()
    assert result.to_dict() == {"a": "-ABC", "b": "CBA-", "c": "-DEF"}
    # if allowed_gap_frac is 1, shouldn't delete anything
    assert aln.omit_gap_pos(1).to_dict() == {
        "a": "--A-BC-",
        "b": "-CB-A--",
        "c": "--D-EF-",
    }

    # if allowed_gap_frac is 0, should strip out any cols containing gaps
    assert aln.omit_gap_pos(0).to_dict() == {"a": "AB", "b": "BA", "c": "DE"}
    # intermediate numbers should work as expected
    assert aln.omit_gap_pos(0.4).to_dict() == {"a": "ABC", "b": "BA-", "c": "DEF"}
    assert aln.omit_gap_pos(0.7).to_dict() == {"a": "-ABC", "b": "CBA-", "c": "-DEF"}

    # when we increase the number of sequences to 6, more differences
    # start to appear.
    new_aln = aln.add_seqs({"d": "-------", "e": "XYZXYZX", "f": "AB-CDEF"})

    # if no gaps are allowed, we get None
    got = new_aln.omit_gap_pos(0)
    assert not len(got)


def test_omit_gap_pos_no_gap_moltype():
    """if moltype does not support gap, returns an unchanged copy"""
    aln = c3_alignment.make_aligned_seqs(
        {"a": "--A-BC-", "b": "-CB-A--", "c": "--D-EF-"},
        moltype="bytes",
    )
    got = aln.omit_gap_pos()
    assert got is not aln
    assert got == aln


@pytest.fixture(scope="session")
def brca1_data():
    return load_aligned_seqs("data/brca1.fasta", moltype="dna").to_dict()


@pytest.mark.parametrize("calc", ["hamming", None])
@pytest.mark.parametrize("use_hook", ["cogent3", None])
def test_alignment_quick_tree(calc, brca1_data, use_hook):
    """quick tree method returns tree"""
    aln = c3_alignment.make_aligned_seqs(brca1_data, moltype="dna")[:100]
    aln = aln.take_seqs(["Human", "Rhesus", "HowlerMon", "Galago", "Mouse"])
    kwargs = {"use_hook": use_hook}
    kwargs = {**kwargs, "calc": calc} if calc else kwargs
    tree = aln.quick_tree(**kwargs)
    assert set(tree.get_tip_names()) == set(aln.names)


def test_alignment_quick_tree_missing_hook(brca1_data):
    aln = c3_alignment.make_aligned_seqs(brca1_data, moltype="dna")[:100]
    aln = aln.take_seqs(["Human", "Rhesus", "HowlerMon", "Galago", "Mouse"])
    with pytest.raises(ValueError):
        aln.quick_tree(use_hook="missing_hook")


def test_alignment_quick_tree_forwards_calculator_options(brca1_data):
    aln = c3_alignment.make_aligned_seqs(brca1_data, moltype="dna")[:300]
    aln = aln.take_seqs(["Human", "Rhesus", "HowlerMon", "Galago", "Mouse"])
    names = aln.names
    default = aln.quick_tree(calc="logdet", use_hook="cogent3")
    not_tk = aln.quick_tree(calc="logdet", use_tk_adjustment=False, use_hook="cogent3")
    expect = aln.distance_matrix(calc="logdet", use_tk_adjustment=False).quick_tree(
        use_hook="cogent3"
    )
    got_dists = not_tk.tip_to_tip_distances().take_dists(names).array
    expect_dists = expect.tip_to_tip_distances().take_dists(names).array
    default_dists = default.tip_to_tip_distances().take_dists(names).array
    assert numpy.allclose(got_dists, expect_dists)
    assert not numpy.allclose(got_dists, default_dists)


@pytest.mark.skipif(not has_piqtree, reason="piqtree not installed")
def test_alignment_quick_tree_third_party_hook():
    """use piqtree as a third party hook"""
    import cogent3

    aln = cogent3.get_dataset("brca1")[:100]
    aln = aln.take_seqs(["Human", "Rhesus", "HowlerMon", "Galago", "Mouse"])
    tree = aln.quick_tree(calc="JC69", use_hook="piqtree")
    assert set(tree.get_tip_names()) == set(aln.names)


@pytest.fixture
def alignment():
    data = {
        "seq1": "A-GT",
        #         012
        "seq2": "-GGT",
    }
    return c3_alignment.make_aligned_seqs(data, moltype="dna")


def test_aligned_view_parent_coords(alignment):
    seqid = "seq2"
    a1 = alignment.seqs[seqid]
    got = a1.parent_coordinates()
    assert got == (seqid, 0, 4, 1)

    a2 = alignment[2:]
    a1_2 = a2.seqs[seqid]
    assert a1_2.parent_coordinates() == (seqid, 2, 4, 1)

    # now getting the sequence coordinates
    s2 = a2.get_seq(seqid)
    expect = s2.parent_coordinates()
    got = a1_2.parent_coordinates(seq_coords=True)
    assert got == expect


def test_aligned_view_parent_coords_reversed(alignment):
    seqid = "seq2"
    a2 = alignment[2:].rc()
    a1_2 = a2.seqs[seqid]
    assert a1_2.parent_coordinates() == (seqid, 2, 4, -1)

    s2 = a2.get_seq(seqid)
    expect = s2.parent_coordinates()
    got = a1_2.parent_coordinates(seq_coords=True)
    assert got == expect


@pytest.mark.parametrize("seq_coords", [True, False])
def test_aligned_parent_coords_seq_coords(seq_coords):
    data = {"s1": "GTTGAAGTAGTA", "s2": "GTG------GTA", "s3": "GCTGAAGTAGTG"}
    s2_len = len(data["s2"].replace("-", "")) if seq_coords else len(data["s2"])
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    coords = {
        aln.seqs[n].parent_coordinates(seq_coords=seq_coords)
        for n in ["s1", "s2", "s3"]
    }
    assert coords == {("s2", 0, s2_len, 1), ("s3", 0, 12, 1), ("s1", 0, 12, 1)}


@pytest.mark.parametrize("rced", [True, False])
def test_get_seq_from_slice(alignment, rced):
    seqid = "seq2"
    raw = str(alignment.seqs[seqid])
    dna = alignment.moltype
    expect = dna.rc(raw[2:]) if rced else raw[2:]

    a2 = alignment[2:].rc() if rced else alignment[2:]
    seq = a2.get_seq(seqid)
    got = str(seq)
    assert got == expect


@pytest.mark.parametrize("seqid", ["seq1", "seq2"])
def test_alignment_indexing_string(alignment, seqid):
    # when indexing with a string, should return an Aligned instance
    got = alignment.seqs[seqid]
    assert isinstance(got, c3_alignment.Aligned)
    assert str(got) == alignment.to_dict()[seqid]


@pytest.mark.parametrize("rc", [True, False])
@pytest.mark.parametrize(
    "func",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_alignment_offset_propagation(aligned_dict, func, rc):
    # providing an offset should set the offset on precisely the specified seq
    aln = func(aligned_dict, moltype="dna", offset={"seq1": 10})
    s1 = aln.get_seq("seq1").rc() if rc else aln.get_seq("seq1")
    assert s1._seq.offset == 0
    assert s1.annotation_offset == 10

    s2 = aln.get_seq("seq2").rc() if rc else aln.get_seq("seq2")
    assert s2._seq.offset == 0
    assert s2.annotation_offset == 0


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_parent_coords_apply_offset(mk_cls):
    # providing an offset should set the offset on precisely the specified seq
    seqid = "s1"
    data = {"s1": "GTTGAAGTAGTA", "s2": "GTG------GTA", "s3": "GCTGAAGTAGTG"}
    ungapped_length = len(data[seqid])
    coll = mk_cls(data, moltype="dna", offset={seqid: 10})
    seq = coll.seqs[seqid]
    got = seq.parent_coordinates(apply_offset=False, seq_coords=True)
    expect = (seqid, 0, ungapped_length, 1)
    assert got == expect


def test_alignment_offset_sliced(aligned_dict):
    aln = c3_alignment.make_aligned_seqs(
        aligned_dict,
        moltype="dna",
        offset={"seq1": 10},
    )
    sliced = aln[2:]
    seq = sliced.get_seq("seq1")
    assert seq._seq.offset == 0
    assert seq.annotation_offset == 12


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
def test_get_seq_with_sliced_aln(name):
    seqs = {
        "s1": "GTTGAAGTAGTAGAAGTTCCAAATAATGAA",
        "s2": "GTG------GTAGAAGTTCCAAATAATGAA",
        "s3": "GCTGAAGTAGTGGAAGTTGCAAAT---GAA",
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    start, stop = 1, 5
    a1 = aln[start:stop]

    seq = a1.get_seq(name)
    assert isinstance(seq, c3_sequence.Sequence), seq

    got = str(seq)
    expect = seqs[name][start:stop].replace("-", "")
    assert got == expect, (got, expect)


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
def test_get_seq_with_sliced_rced_aln(name):
    seqs = {
        "s1": "GTTGAAGTAGTAGAAGTTCCAAATAATGAA",
        "s2": "GTG------GTAGAAGTTCCAAATAATGAA",
        "s3": "GCTGAAGTAGTGGAAGTTGCAAAT---GAA",
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    start, stop = 1, 5
    a1 = aln[start:stop]
    a1 = a1.rc()
    got = str(a1.get_seq(name))

    dna = c3_moltype.get_moltype("dna")
    expect = dna.complement(seqs[name][start:stop].replace("-", ""))[::-1]
    assert got == expect, (got, expect)


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
def test_get_seq_with_sliced_aln_multiple_spans(name):
    seqs = {  # the sliced seq has:
        "s1": "GTTGA--TAGTAGAAGTTCCAAATAATGAA",  # span gap span
        "s2": "G----TT------AAGTTCCAAATAATGAA",  # gap span gap
        "s3": "G--GA--TA--GGAAGTTGCAAAT---GAA",  # gap span gap span gap
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    start, stop = 1, 10
    a1 = aln[start:stop]
    seq = a1.get_seq(name)
    assert isinstance(seq, c3_sequence.Sequence), seq

    expect = seqs[name][start:stop].replace("-", "")
    got = str(seq)
    assert got == expect, (got, expect)


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
def test_get_seq_with_sliced_rced_aln_multiple_spans(name):
    seqs = {  # the sliced seq has:
        "s1": "GTTGA--TAGTAGAAGTTCCAAATAATGAA",  # span gap span
        "s2": "G----TT------AAGTTCCAAATAATGAA",  # gap span gap
        "s3": "G--GA--TA--GGAAGTTGCAAAT---GAA",  # gap span gap span gap
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    start, stop = 1, 10
    a1 = aln[start:stop]
    a1 = a1.rc()
    got = str(a1.get_seq(name))
    dna = c3_moltype.get_moltype("dna")
    expect = dna.complement(seqs[name][start:stop].replace("-", ""))[::-1]
    assert got == expect, (got, expect)


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
def test_get_gapped_seq_with_sliced_aln(name):
    seqs = {
        "s1": "G-TG---TAGTAGAAGTTCCAAATAATGAA",
        "s2": "GTG------GTAGAAGTTCCAAATAATGAA",
        "s3": "GC--AAGTAGTGGAAGTTGCAAAT---GAA",
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    start, stop = 1, 10
    a1 = aln[start:stop]

    seq = a1.get_gapped_seq(name)
    assert isinstance(seq, c3_sequence.Sequence), seq

    got = str(seq)
    expect = seqs[name][start:stop]
    assert got == expect, (got, expect)


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
@pytest.mark.parametrize("moltype", ["dna", "protein"])
def test_get_gapped_seq_recode_gaps(name, moltype):
    mt = c3_moltype.get_moltype(moltype)
    degen = mt.degenerate_from_seq(list(mt))
    seqs = {
        "s1": "G-TG--?TAGTAGAAGTTCCAAATAATGAA",
        "s2": "GTG??----GTAGAAGTTCCAAATAATGAA",
        "s3": "GC--AAGTAGTGGAAGTTGCAAAT--?GAA",
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype=moltype)

    start, stop = 1, 10
    a1 = aln[start:stop]

    seq = a1.get_gapped_seq(name, recode_gaps=True)
    got = str(seq)
    expect = seqs[name][start:stop].replace("?", degen).replace("-", degen)
    assert got == expect, (got, expect)


@pytest.mark.parametrize("name", ["s1", "s2", "s3"])
def test_aln_rev_slice(name):
    seqs = {
        "s1": "AAGGTTCC",
        "s2": "AAGGTTCC",
        "s3": "AAGGTTCC",
    }

    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    got = aln[5:1]
    assert not got

    seq = got.get_gapped_seq(name)
    assert not str(seq)

    seq = got.get_seq(name)
    assert not str(seq)


## Tests of _IndexableSeqs


@pytest.fixture
def names_seqs():
    names = ["seq1", "seq2", "seq3"]
    seqs = ["GGGTAC", "GTTTGC", "ACGTAC"]
    return names, seqs


@pytest.mark.parametrize(
    "func",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize("index", [True, False])
def test_indexing_seqs_prop(names_seqs, func, index):
    names, seqs = names_seqs
    raw = dict(zip(names, seqs, strict=False))
    obj = func(raw, moltype="dna")
    got = obj.seqs[0 if index else "seq1"]
    assert str(got) == raw["seq1"]


def test_sequence_collection_indexing_seqs_repr(names_seqs):
    names, seqs = names_seqs
    raw = dict(zip(names, seqs, strict=False))
    obj = c3_alignment.make_unaligned_seqs(raw, moltype="dna")
    got = repr(obj.seqs)
    class_name = obj.seqs[0].__class__.__name__
    expect = f"({class_name}({seqs[0]}), + {len(names) - 1} seqs)"
    assert got == expect


def test_alignment_indexing_seqs_repr(names_seqs):
    names, seqs = names_seqs
    raw = dict(zip(names, seqs, strict=False))
    obj = c3_alignment.make_aligned_seqs(raw, moltype="dna")
    got = repr(obj.seqs)
    class_name = "Aligned"
    expect = f"({class_name}(name={names[0]!r}, seq={seqs[0]!r}, moltype={obj.moltype.name!r}), + {len(names) - 1} seqs)"
    assert got == expect


def test_aligned_repr():
    seqs = {
        "s1": "G-TG---TAGTAGAAGTTCCAAATAATGAA",
        "s2": "GTG------GTAGAAGTTCCAAATAATGAA",
        "s3": "GC--AAGTAGTGGAAGTTGCAAAT---GAA",
    }
    aln = c3_alignment.make_aligned_seqs(seqs, moltype="dna")
    got = repr(aln.seqs["s1"])
    expect = f"Aligned(name='s1', seq='G-TG---... {len(seqs['s1'])}', moltype='dna')"
    assert got == expect


@pytest.mark.parametrize(
    "func",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_indexing_seqs_iter(names_seqs, func):
    names, seqs = names_seqs
    raw = dict(zip(names, seqs, strict=False))
    obj = func(raw, moltype="dna")
    # exercise __iter__
    got = list(map(str, obj.seqs))
    expect = list(seqs)
    assert got == expect


@pytest.mark.parametrize(
    "gapped_seq",
    [
        "ACGGCTA",  # No gaps
        "AC--GT-AGC",  # With gaps
        "------",  # All gaps
        # Edge cases
        "-A-C-G-T",
        "A-C-G-T-",
    ],
)
def test_gapped_seq_round_trip(gapped_seq):
    gapped_seq = c3_moltype.DNA.gapped_alphabet.to_indices(gapped_seq)
    # split into components
    ungapped_seq, gaps = c3_seq_storage.decompose_gapped_seq_array(gapped_seq, 4)

    # Recreate the gapped sequence from the ungapped sequence and gaps
    recreated_gapped_seq = c3_seq_storage.compose_gapped_seq(ungapped_seq, gaps, 4)

    # Test the output of gapped_seq_from_components against the original sequence
    numpy.testing.assert_array_equal(recreated_gapped_seq, gapped_seq)


def test_asd_get_gapped_seq(aligned_dict, dna_alphabet):
    a_slice = slice(None, 4, 2)
    seqid = "seq4"
    orig_seq = aligned_dict[seqid][a_slice]
    orig_array = dna_alphabet.to_indices(orig_seq)
    orig_revd = orig_array[::-1]

    asd = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=aligned_dict,
        alphabet=c3_moltype.DNA.most_degen_alphabet(),
    )
    view = asd.get_view(seqid)
    fwd = view[a_slice]
    rev = fwd[::-1]
    fwd_gapped = fwd.gapped_array_value
    numpy.testing.assert_array_equal(fwd_gapped, orig_array)
    rev_gapped = rev.gapped_array_value
    numpy.testing.assert_array_equal(rev_gapped, orig_revd)


def test_make_gap_filter():
    """make_gap_filter returns f(seq) -> True if aligned ok w/ query"""
    RNA = c3_moltype.get_moltype("rna")
    s1 = RNA.make_seq(seq="UC-----CU---C")
    s3 = RNA.make_seq(seq="UUCCUUCUU-UUC")
    s4 = RNA.make_seq(seq="UU-UUUU-UUUUC")
    # check that the behavior is ok for gap runs
    f1 = c3_alignment.make_gap_filter(s1, 0.9, 5)
    f3 = c3_alignment.make_gap_filter(s3, 0.9, 5)
    # Should return False since s1 has gap run >= 5 with respect to s3
    assert f3(s1) is False
    # Should return False since s3 has an insertion run >= 5 to s1
    assert f1(s3) is False
    # Should retun True since s4 does not have a long enough gap or ins run
    assert f3(s4) is True
    f3 = c3_alignment.make_gap_filter(s3, 0.9, 6)
    assert f3(s1) is True

    # Check that behavior is ok for gap_fractions
    f1 = c3_alignment.make_gap_filter(s1, 0.5, 6)
    f3 = c3_alignment.make_gap_filter(s3, 0.5, 6)
    # Should return False since 0.53% of positions are diff for gaps
    assert f3(s1) is False
    assert f1(s3) is False
    assert f3(s4) is True


@pytest.fixture(scope="session")
def codon_and_aa_alns():
    data = {"s1": "ATG --- --- GAT --- AAA", "s2": "ATG CAA TCG AAT GAA ATA"}
    dna = c3_alignment.make_aligned_seqs(
        {n: s.replace(" ", "") for n, s in data.items()},
        moltype="dna",
    )
    aa = dna.get_translation()
    return dna, aa


def test_alignment_apply_scaled_gaps_aa_to_codon(codon_and_aa_alns):
    codon, aa = codon_and_aa_alns
    ungapped = codon.degap()
    scaled = aa.apply_scaled_gaps(ungapped, aa_to_codon=True)
    assert scaled.to_dict() == codon.to_dict()
    assert not codon.has_annotation_db()
    assert not aa.has_annotation_db()
    assert not scaled.has_annotation_db()


def test_alignment_apply_scaled_gaps_codon_to_aa(codon_and_aa_alns):
    codon, aa = codon_and_aa_alns
    ungapped = aa.degap()
    scaled = codon.apply_scaled_gaps(ungapped, aa_to_codon=False)
    assert scaled.to_dict() == aa.to_dict()


def test_alignment_apply_scaled_gaps_invalid_seqlen(codon_and_aa_alns):
    codon, aa = codon_and_aa_alns
    codon = codon[:-2]
    ungapped = codon.degap()
    with pytest.raises(ValueError):
        aa.apply_scaled_gaps(ungapped, aa_to_codon=True)


def test_alignment_apply_scaled_gaps_aa2codon_invalid_moltype(codon_and_aa_alns):
    codon, aa = codon_and_aa_alns
    codon = codon.to_moltype("text")
    ungapped = codon.degap()
    with pytest.raises(ValueError):
        aa.apply_scaled_gaps(ungapped, aa_to_codon=True)


def test_alignment_apply_scaled_gaps_codon2aa_invalid_moltype(codon_and_aa_alns):
    codon, aa = codon_and_aa_alns
    ungapped = aa.degap()
    codon = codon.to_moltype("text")
    with pytest.raises(ValueError):
        codon.apply_scaled_gaps(ungapped, aa_to_codon=False)


def test_alignment_copy(simple_aln):
    got = simple_aln.copy(copy_annotations=True)
    # mutable data structures should be different IDs
    assert got.name_map is not simple_aln.name_map
    assert got.metadata is not simple_aln.metadata
    assert got.annotation_db is not simple_aln.annotation_db
    # immutable data structures should be the same object
    assert got._slice_record is simple_aln._slice_record
    assert got._seqs_data is simple_aln._seqs_data
    # sliced data should have same underlying length
    sl = simple_aln[:2].copy()
    assert sl._seqs_data.align_len == simple_aln._seqs_data.align_len

    # renamed seqs should be propagated
    renamed = simple_aln.renamed_seqs(renamer=lambda x: x.upper())
    copied = renamed.copy()
    assert set(renamed.names) != set(simple_aln.names)
    assert set(copied.names) == set(renamed.names)
    # and can get a sequence with a new name
    assert str(copied.seqs["A"]) == str(renamed.seqs["A"])
    close_dbs(simple_aln, got)


def test_alignment_copy_rc(simple_aln):
    rc = simple_aln.rc()
    got = rc.copy()
    assert got.to_dict() == rc.to_dict()
    assert got._slice_record is rc._slice_record


def test_alignment_deepcopy(simple_aln):
    got = simple_aln.deepcopy()
    # all data structures should be different IDs
    assert got.name_map is not simple_aln.name_map
    assert got.metadata is not simple_aln.metadata
    assert got._slice_record is not simple_aln._slice_record
    assert got._seqs_data is not simple_aln._seqs_data

    # sliced data should have different underlying data length
    sl = simple_aln[:2].deepcopy()
    assert sl._seqs_data.align_len == 2 != simple_aln._seqs_data.align_len

    # renamed seqs should be propagated
    renamed = simple_aln.renamed_seqs(renamer=lambda x: x.upper())
    copied = renamed.deepcopy()
    assert set(renamed.names) != set(simple_aln.names)
    assert set(copied.names) == set(renamed.names)
    # and can get a sequence with a new name
    assert str(copied.seqs["A"]) == str(renamed.seqs["A"])


def test_alignment_deepcopy_rc(simple_aln):
    rc = simple_aln.rc()
    got = rc.deepcopy()
    assert got.to_dict() == rc.to_dict()
    assert got._slice_record is not simple_aln._slice_record


@pytest.mark.parametrize(
    "mk_cls",
    [
        c3_alignment.make_unaligned_seqs,
        c3_alignment.make_aligned_seqs,
    ],
)
def test_collections_equal(aligned_dict, mk_cls):
    coll1 = mk_cls(aligned_dict, moltype="dna")
    coll2 = mk_cls(aligned_dict, moltype="dna")
    assert coll1 is not coll2
    assert coll1 == coll2


@pytest.mark.parametrize(
    "mk_cls",
    [
        c3_alignment.make_unaligned_seqs,
        c3_alignment.make_aligned_seqs,
    ],
)
@pytest.mark.parametrize(
    "kwargs",
    [{"moltype": "protein"}, {"name_map": {"A": "a"}}, {}],
)
def test_collections_not_equal(aligned_dict, mk_cls, kwargs):
    coll1 = mk_cls(aligned_dict, moltype="dna")
    aligned_dict = aligned_dict if kwargs else {**aligned_dict, "seq1": "TTTTTT"}
    kwargs = {"moltype": "dna", **kwargs}
    coll2 = mk_cls(aligned_dict, **kwargs)
    assert coll1 != coll2


def test_alignment_not_equal_sliced(aligned_dict):
    coll1 = c3_alignment.make_aligned_seqs(aligned_dict, moltype="dna")
    coll2 = coll1[:2]
    assert coll1 != coll2


@pytest.mark.parametrize(
    ("type1", "type2"),
    [
        (c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs),
        (c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs),
    ],
)
def test_alignment_not_equal_types(aligned_dict, type1, type2):
    coll1 = type1(aligned_dict, moltype="dna")
    coll2 = type2(aligned_dict, moltype="dna")
    assert coll1 != coll2


def test_alignment_to_rich_dict_sliced():
    # slices are realised
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    sliced = aln[1:]
    assert sliced._slice_record.parent_len == 3
    rd = sliced.to_rich_dict()
    got = deserialise_object(rd)
    assert got.to_dict() == {"seq1": "TG", "seq2": "GA"}
    assert got._slice_record.parent_len == 2


def test_alignment_to_rich_dict_round_trip():
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    rd = aln.to_rich_dict()
    got = deserialise_object(rd)
    assert isinstance(got, c3_alignment.Alignment)
    assert got.to_dict() == aln.to_dict()
    assert got is not aln


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_alignment_to_rich_dict_round_trip_rc(mk_cls):
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    aln = mk_cls(data, moltype="dna").rc()
    rd = aln.to_rich_dict()
    got = deserialise_object(rd)
    assert got.to_dict() == aln.to_dict()


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_alignment_to_rich_dict_round_trip_renamed(mk_cls):
    # name_map is preserved
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    aln = mk_cls(data, moltype="dna")
    renamed_aln = aln.renamed_seqs(renamer=lambda x: x.upper())
    rd = renamed_aln.to_rich_dict()
    got = deserialise_object(rd)
    assert dict(got.name_map) == {"SEQ1": "seq1", "SEQ2": "seq2"}
    assert got.to_dict() == renamed_aln.to_dict()
    assert got is not renamed_aln


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_alignment_to_rich_dict_round_trip_offset(mk_cls):
    # offset is not preserved
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    offsets = {"seq1": 10, "seq2": 20}
    aln = mk_cls(data, moltype="dna", offset=offsets)
    rd = aln.to_rich_dict()
    got = deserialise_object(rd).storage.offset
    expect = {"seq1": 0, "seq2": 0}
    assert {k: got[k] for k in expect} == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_alignment_to_rich_dict_round_trip_metadata(mk_cls):
    # metadata is preserved
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    aln = mk_cls(data, moltype="dna", metadata={"key": "value"})
    rd = aln.to_rich_dict()
    got = deserialise_object(rd)
    assert got.metadata["key"] == "value"
    assert got.to_dict() == aln.to_dict()
    assert got is not aln


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_alignment_to_rich_dict_round_trip_annotation_db(gff_db, mk_cls):
    # serialisation will drop the annotation_db
    data = {
        "seq1": "ATG",
        "seq2": "TGA",
    }
    aln = mk_cls(data, moltype="dna")
    aln.annotation_db = gff_db
    assert len(aln.annotation_db) > 0
    rd = aln.to_rich_dict()
    got = deserialise_object(rd)
    assert len(got.annotation_db) == 0
    close_dbs(aln, got)


def test_deserialise_alignment():
    data = {
        "init_args": {
            "moltype": "dna",
            "name_map": {"new_seq1": "seq1", "new_seq2": "seq2"},
            "info": {},
        },
        "type": "cogent3.core.c3_alignment.Alignment",
        "version": "2023.10",
        "seqs": {"seq1": "ATCG", "seq2": "TAGC"},
    }

    aln = deserialise_object(data)

    assert isinstance(aln, c3_alignment.Alignment)
    assert aln.names == ("new_seq1", "new_seq2")
    assert str(aln.get_seq("new_seq1")) == "ATCG"
    assert str(aln.get_seq("new_seq2")) == "TAGC"


@pytest.fixture
def home_seqs(DATA_DIR) -> str:
    """makes a temporary directory with file"""
    import tempfile

    HOME = pathlib.Path("~").expanduser()
    fn = "brca1.fasta"
    contents = (DATA_DIR / fn).read_text()
    with tempfile.TemporaryDirectory(dir=HOME) as dn:
        dn = pathlib.Path(dn)
        outpath = HOME / dn.name / fn
        outpath.expanduser().write_text(contents)
        yield f"~/{dn.name}/{fn}"


@pytest.mark.parametrize("mk_cls", [load_aligned_seqs, load_unaligned_seqs])
def test_load_with_pathlib(mk_cls, home_seqs):
    path = home_seqs
    got = mk_cls(path, moltype="dna")
    assert "Human" in got.names


@pytest.mark.internet
def test_load_from_url():
    import cogent3

    aln = cogent3.load_aligned_seqs(
        "https://github.com/user-attachments/files/20328517/long_testseqs.fasta.gz",
        moltype="dna",
    )
    assert isinstance(aln, c3_alignment.Alignment)


def test_slice_preserves_selected_names(DATA_DIR):
    aln = load_aligned_seqs(
        DATA_DIR / "brca1.fasta",
        moltype="dna",
    )
    seqnames = ["Chimpanzee", "Rhesus", "Orangutan", "Human"]
    aln = aln.take_seqs(seqnames)
    aln = aln[:1000]
    assert set(aln.names) == set(seqnames)


def test_aligned_from_indel_map_and_seqs():
    dna = c3_moltype.get_moltype("dna")
    seq = dna.make_seq(seq="AC--GTC", name="s1")
    im, s = seq.parse_out_gaps()
    al = c3_alignment.Aligned.from_map_and_seq(im, s)
    assert al.name == "s1"
    assert str(al) == str(seq)


def test_aligned_from_indel_map_and_aligned_seq_view():
    aln = c3_alignment.make_aligned_seqs({"s1": "AC--GTC"}, moltype="dna")
    al = aln.seqs["s1"]
    new_map = type(al.data.map)(
        cum_gap_lengths=numpy.array([3, 5], dtype=numpy.int32),
        gap_pos=numpy.array([0, 2], dtype=numpy.int32),
        parent_length=4,
    )
    new_al = c3_alignment.Aligned.from_map_and_aligned_data_view(new_map, al.data)
    assert str(new_al) == "---AC--GTC"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
@pytest.mark.parametrize(("moltype", "seq"), [("dna", "AUGC"), ("rna", "ATGC")])
def test_coerce_moltype(mk_cls, moltype, seq):
    coll = mk_cls({"s1": seq}, moltype=moltype)
    assert coll.moltype.name == moltype
    expect = "ATGC" if moltype == "dna" else "AUGC"
    assert str(coll.get_seq("s1")) == expect


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_coerce_moltype_obj(mk_cls):
    data = {"s1": "ACGTA", "s2": "ACGTC", "s3": "ACGTT", "s4": "ACGAT"}
    coll = mk_cls(data, moltype="text")
    coll = coll.to_moltype("rna")


@pytest.mark.parametrize(
    "mk_cls",
    [load_aligned_seqs, load_unaligned_seqs],
)
def test_source_propagates(mk_cls, DATA_DIR):
    fn = DATA_DIR / "brca1.fasta"
    coll = mk_cls(fn, moltype="dna")
    assert coll.source == str(fn)
    subcoll = coll.take_seqs(["Human", "Chimpanzee"])
    assert subcoll.source == str(fn)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_make_with_mixed_rc(mk_cls, dna_moltype):
    raw_seq = "AATATAAATGCC"
    plus = dna_moltype.make_seq(seq=raw_seq, name="plus")
    minus = dna_moltype.make_seq(seq=dna_moltype.rc(raw_seq), name="minus").rc()
    seqs = mk_cls({"plus": plus, "minus": minus}, moltype=dna_moltype)
    assert str(seqs.seqs["minus"]) == str(minus)
    assert str(seqs.seqs["plus"]) == raw_seq


def test_make_with_mixed_rc_plus_gaps(dna_moltype):
    raw_plus = "AATATAAATGCC"
    raw_minus = "AA---AAATGCC"
    minus = dna_moltype.make_seq(seq=raw_minus, name="minus")
    data = {"plus": raw_plus, "minus": raw_minus}
    asd = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=data,
        alphabet=dna_moltype.most_degen_alphabet(),
        reversed_seqs={"minus"},
    )
    minus = asd["minus"]
    assert str(minus.gapped_str_value) == raw_minus
    assert str(minus.str_value) == raw_minus.replace("-", "")


def test_make_asd_revd(dna_alphabet):
    data = {
        "a": dna_alphabet.to_indices("T--CA"),
        "b": dna_alphabet.to_indices("TAAC-"),
        "c": dna_alphabet.to_indices("TA-CA"),
    }
    array_seqs = numpy.array([data[n] for n in "abc"], dtype=numpy.uint8)
    names = list("abc")
    asd = c3_seq_storage.AlignedSeqsData(
        gapped_seqs=array_seqs,
        names=names,
        alphabet=dna_alphabet,
        reversed_seqs={"a"},
    )
    # the gapped sequences should be as input
    assert (asd.get_gapped_seq_array(seqid="a") == data["a"]).all()
    # the ungapped sequence should be too
    expect = dna_alphabet.to_indices("TCA")
    got = asd.get_seq_array(seqid="a")
    assert (got == expect).all()
    # this should work on a data view too
    view = asd.get_view("a")
    got = view.array_value
    assert (got == expect).all()
    # with the gapped seq as before
    got = view.gapped_array_value
    assert (got == data["a"]).all()
    # getting the seqview should behave consistently
    sv = view.get_seq_view()
    assert (sv.array_value == expect).all()


@pytest.mark.parametrize("aligned", [False, True])
def test_roundtrip_rc_mixed_strand(dna_moltype, aligned):
    plus = {"s1": "GTTGAAGTAGTA", "s2": "---GAG---GTA", "s3": "GCTGAAGTAGTG"}
    asd = c3_seq_storage.AlignedSeqsData.from_seqs(
        data=plus,
        alphabet=dna_moltype.most_degen_alphabet(),
        reversed_seqs={"s2"},
    )
    aln = c3_alignment.make_aligned_seqs(asd, moltype="dna")
    seqcoll = aln if aligned else aln.degap()

    plus = plus if aligned else {n: s.replace("-", "") for n, s in plus.items()}
    minus = {n: dna_moltype.rc(s) for n, s in plus.items()}
    assert seqcoll.to_dict() == plus
    rced = seqcoll.rc()
    assert rced.to_dict() == minus
    restored = rced.rc()
    assert restored.to_dict() == plus


def test_mixed_strand_degap():
    plus = {"s1": "GTTGAAGTAGTA", "s2": "---GAG---GTA", "s3": "GCTGAAGTAGTG"}
    aln = c3_alignment.make_aligned_seqs(plus, moltype="dna", reversed_seqs={"s2"})
    seqcoll = aln.degap()
    s2 = seqcoll.seqs["s2"]
    assert s2.parent_coordinates() == ("s2", 0, 6, -1)
    s1 = seqcoll.seqs["s1"]
    assert s1.parent_coordinates() == ("s1", 0, 12, 1)


def test_aln_mixed_strand_rced_seq():
    plus = {"s1": "GTTGAAGTAGTA", "s2": "---GAG---GTA", "s3": "GCTGAAGTAGTG"}
    aln = c3_alignment.make_aligned_seqs(plus, moltype="dna", reversed_seqs={"s2"})
    as2 = aln.seqs["s2"]
    s2 = as2.seq
    assert s2 == "GAGGTA"
    s2rc = s2.rc()
    assert s2rc == "TACCTC"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_seqcoll_storage(mk_cls):
    data = {
        "seq1": "ATCG",
        "seq2": "TAGC",
    }
    seqcoll = mk_cls(data, moltype="dna")
    expect_class = (
        c3_seq_storage.SeqsData
        if mk_cls is c3_alignment.make_unaligned_seqs
        else c3_seq_storage.AlignedSeqsData
    )
    assert isinstance(seqcoll.storage, expect_class)


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_seqcoll_storage_immutable(mk_cls):
    data = {
        "seq1": "ATCG",
        "seq2": "TAGC",
    }
    seqcoll = mk_cls(data, moltype="dna")
    with pytest.raises(TypeError):
        seqcoll.storage = "new_storage"


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_invalid_storage_backend(mk_cls):
    data = {
        "seq1": "ATCG",
        "seq2": "TAGC",
    }
    with pytest.raises(ValueError):
        mk_cls(data, moltype="dna", storage_backend="invalid_backend")


@pytest.mark.skipif(not has_hf_seqs, reason="hdf5 seqs plugin not available")
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_coll_storage_select_driver(mk_cls):
    data = {
        "seq1": "ATCG",
        "seq2": "TAGC",
    }
    storage_backend = (
        "h5seqs_unaligned"
        if mk_cls == c3_alignment.make_unaligned_seqs
        else "h5seqs_aligned"
    )
    seqcoll = mk_cls(data, moltype="dna", storage_backend=storage_backend)
    builtin = (
        c3_seq_storage.SeqsData
        if mk_cls is c3_alignment.make_unaligned_seqs
        else c3_seq_storage.AlignedSeqsData
    )
    assert not isinstance(seqcoll.storage, builtin)
    seqcoll = mk_cls(data, moltype="dna", storage_backend=None)
    assert isinstance(seqcoll.storage, builtin)


@pytest.mark.skipif(not has_hf_seqs, reason="hdf5 seqs plugin not available")
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_coll_storage_set_default_driver(mk_cls):
    data = {
        "seq1": "ATCG",
        "seq2": "TAGC",
    }
    aligned = mk_cls == c3_alignment.make_aligned_seqs
    storage_backend = "h5seqs_aligned" if aligned else "h5seqs_unaligned"
    defaults_arg = "aligned_seqs" if aligned else "unaligned_seqs"
    set_storage_defaults(**{defaults_arg: storage_backend})
    seqcoll = mk_cls(data, moltype="dna")
    builtin = (
        c3_seq_storage.SeqsData
        if mk_cls is c3_alignment.make_unaligned_seqs
        else c3_seq_storage.AlignedSeqsData
    )
    assert not isinstance(seqcoll.storage, builtin)
    # resetting to defaults restores builtin's
    set_storage_defaults(reset=True)
    seqcoll = mk_cls(data, moltype="dna")
    assert isinstance(seqcoll.storage, builtin)


@pytest.mark.skipif(not has_hf_seqs, reason="hdf5 seqs plugin not available")
@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_coll_storage_degap_explicit(mk_cls):
    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
    }
    aligned = mk_cls == c3_alignment.make_aligned_seqs
    seqcoll = mk_cls(
        data,
        moltype="dna",
    )
    builtin = c3_seq_storage.AlignedSeqsData if aligned else c3_seq_storage.SeqsData
    assert isinstance(seqcoll.storage, builtin)
    # we use the storage specified by the command
    dg = seqcoll.degap(storage_backend="h5seqs_unaligned")
    assert not isinstance(dg.storage, builtin)


@pytest.mark.skipif(not has_hf_seqs, reason="hdf5 seqs plugin not available")
def test_coll_storage_degap_propagates_type():
    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
    }
    seqcoll = c3_alignment.make_unaligned_seqs(
        data,
        moltype="dna",
        storage_backend="h5seqs_unaligned",
    )
    builtin = c3_seq_storage.SeqsData
    assert not isinstance(seqcoll.storage, builtin)
    dg = seqcoll.degap(storage_backend="h5seqs_unaligned")
    assert not isinstance(dg.storage, builtin)
    assert isinstance(dg.storage, seqcoll.storage.__class__)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_duplicated_seqs_duplicates(mk_cls):
    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
        "seq1-1": "ATC-G",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = [set(v) for v in seqcoll.duplicated_seqs()]
    assert got == [{"seq1", "seq1-1"}]

    # all seqs length=0
    data = {
        "seq1": "",
        "seq2": "",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = [set(v) for v in seqcoll.duplicated_seqs()]
    assert got == [{"seq1", "seq2"}]

    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
        "seq1-1": "ATC-G",
        "seq2-1": "TAGCC",
        "seq2-2": "TAGCC",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = {frozenset(v) for v in seqcoll.duplicated_seqs()}
    assert got == {
        frozenset({"seq1", "seq1-1"}),
        frozenset({"seq2", "seq2-1", "seq2-2"}),
    }


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_duplicated_seqs_duplicates_error(mk_cls):
    # funky test designed to trigger exception
    seqs = ["ATC-G", "TAGCC", "ATC-G"]
    data = {f"s{i}": s for i, s in enumerate(seqs)}
    seqcoll1 = mk_cls(data, moltype="dna")
    data = {f"s{i + 5}": s for i, s in enumerate(seqs)}
    seqcoll2 = mk_cls(data, moltype="dna")
    # we need to access private data to force the error
    seqcoll1._seqs_data = seqcoll2._seqs_data
    with pytest.raises(RuntimeError):
        seqcoll1.duplicated_seqs()


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_duplicated_seqs_no_duplicates(mk_cls):
    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = [set(v) for v in seqcoll.duplicated_seqs()]
    assert got == []


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_drop_duplicated_seqs(mk_cls):
    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
        "seq1-1": "ATC-G",
        "seq2-1": "TAGCC",
        "seq2-2": "TAGCC",
        "seq2-3": "TAGCC",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = seqcoll.drop_duplicated_seqs()
    names = set(got.names)
    assert len(names & {"seq1", "seq1-1"}) == 1
    assert len(names & {"seq2", "seq2-1", "seq2-2", "seq2-3"}) == 1

    # on a collection with zero length seqs
    data = {
        "seq1": "",
        "seq2": "",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = seqcoll.drop_duplicated_seqs()


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_aligned_seqs, c3_alignment.make_unaligned_seqs]
)
def test_drop_duplicated_seqs_no_dupes(mk_cls):
    data = {
        "seq1": "ATC-G",
        "seq2": "TAGCC",
        "seq3": "T-GCC",
    }
    seqcoll = mk_cls(data, moltype="dna")
    got = seqcoll.drop_duplicated_seqs()
    assert got is not seqcoll
    assert got == seqcoll


@pytest.fixture
def renamed_aln():
    data = {
        "seq1": "ATCTGA",
        "seq2": "TCGCCC",
        "seq3": "TCGCCC",
    }
    coll = c3_alignment.make_aligned_seqs(data, moltype="dna")
    return coll.renamed_seqs(renamer=lambda x: x.upper()), data


@pytest.fixture(params=[True, False])
def renamed_seqs(request, renamed_aln):
    coll, data = renamed_aln
    aligned = request.param
    coll = coll if aligned else coll.degap()
    return coll, data


def test_renamed_trim_stop_codons(renamed_seqs):
    coll, data = renamed_seqs
    rn = coll.renamed_seqs(renamer=lambda x: x.upper())
    tr = rn.trim_stop_codons()
    assert set(tr.storage.names) == set(rn.storage.names)
    assert set(tr.names) == {k.upper() for k in data}


def test_renamed_take_seqs(renamed_seqs):
    coll, data = renamed_seqs
    names = ["SEQ1", "SEQ3"]
    got = coll.take_seqs(names)
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == set(names)


def test_renamed_degap(renamed_seqs):
    coll, data = renamed_seqs
    got = coll.degap()
    assert not got.has_annotation_db()
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


def test_renamed_to_moltype(renamed_seqs):
    coll, data = renamed_seqs
    got = coll.to_moltype("rna")
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


def test_renamed_rc(renamed_seqs):
    coll, data = renamed_seqs
    got = coll.rc()
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


def test_renamed_get_translation(renamed_seqs):
    coll, data = renamed_seqs
    got = coll.get_translation()
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


def test_renamed_pad_seqs(renamed_seqs):
    coll, data = renamed_seqs
    got = coll.pad_seqs(pad_length=10)
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


def test_renamed_take_positions(renamed_aln):
    coll, data = renamed_aln
    got = coll.take_positions([0, 1, 2])
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


def test_renamed_deepcopy(renamed_aln):
    coll, data = renamed_aln
    got = coll.deepcopy()
    assert set(got.storage.names) == {k.lower() for k in data}
    assert set(got.names) == {k.upper() for k in data}


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_pickling_seqcoll(mk_cls):
    import pickle

    raw = {"s1": "ACG-T", "s2": "ACGGT"}
    coll = mk_cls(raw, moltype="dna")
    pickled = pickle.dumps(coll)
    unpickled = pickle.loads(pickled)
    assert set(unpickled.names) == {k.lower() for k in raw}
    assert unpickled.to_dict() == raw


def test_alignment_copy_handling_annot_db():
    """Test that copying an alignment works correctly."""
    data = {
        "seq1": "ATCG",
        "seq2": "TAGC",
    }
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    orig_db = aln.annotation_db
    copied_aln = aln.copy(copy_annotations=True)
    assert orig_db is not copied_aln.annotation_db
    close_dbs(copied_aln)

    copied_aln = aln.copy(copy_annotations=False)
    assert copied_aln.annotation_db is orig_db
    close_dbs(aln, copied_aln, orig_db)


def test_empty_aln_to_pretty():
    data = {"a": "", "b": ""}
    coll = c3_alignment.make_aligned_seqs(data, moltype="dna")
    got = coll.to_pretty(wrap=60)
    assert isinstance(got, str)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_seqcoll_modified_take_seqs(mk_cls):
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    coll = mk_cls(data, moltype="dna")
    assert not coll.modified
    sub = coll.take_seqs(["s1", "s2"])
    assert sub.modified


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_seqcoll_modified_rc(mk_cls):
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    coll = mk_cls(data, moltype="dna")
    coll2 = coll.rc()
    assert coll2.modified


def test_seqcoll_modified_sliced():
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    coll = c3_alignment.make_aligned_seqs(data, moltype="dna")
    coll2 = coll[::]
    assert not coll2.modified
    coll2 = coll[::3]
    assert coll2.modified
    coll2 = coll[::-1]
    assert coll2.modified
    coll2 = coll[:-1]
    assert coll2.modified
    coll2 = coll[1:]
    assert coll2.modified


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_seqcoll_modified_renamed_seqs(mk_cls):
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    coll = mk_cls(data, moltype="dna")
    sub = coll.renamed_seqs(lambda x: x.upper())
    assert sub.modified


_SWAP_NAMES = {"s1": "s2", "s2": "s1", "s3": "s3"}


def _reorder(coll):
    return coll.take_seqs(["s3", "s2", "s1"])


def _swap_names(coll):
    return coll.renamed_seqs(_SWAP_NAMES.get)


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
@pytest.mark.parametrize("change", [_reorder, _swap_names])
def test_seqcoll_modified_order_or_swap(mk_cls, change):
    data = {"s1": "ATCTGA", "s2": "TCGCCC", "s3": "TCGCCA"}
    coll = mk_cls(data, moltype="dna")
    assert change(coll).modified


@pytest.mark.parametrize(
    "mk_cls", [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs]
)
def test_seqcoll_not_modified_take_all_in_order(mk_cls):
    data = {"s1": "ATCTGA", "s2": "TCGCCC", "s3": "TCGCCA"}
    coll = mk_cls(data, moltype="dna")
    assert not coll.take_seqs(["s1", "s2", "s3"]).modified


@pytest.mark.parametrize("suffix", ["c3h5a", "c3h5s"])
@pytest.mark.parametrize("change", [_reorder, _swap_names])
def test_h5seqs_write_keeps_order_and_names(tmp_path, suffix, change):
    pytest.importorskip("cogent3_h5seqs")
    data = {"s1": "ATCTGA", "s2": "TCGCCC", "s3": "TCGCCA"}
    c3_alignment.make_aligned_seqs(data, moltype="dna").write(tmp_path / f"a.{suffix}")
    changed = change(load_aligned_seqs(tmp_path / f"a.{suffix}", moltype="dna"))
    changed.write(tmp_path / f"b.{suffix}")
    got = load_aligned_seqs(tmp_path / f"b.{suffix}", moltype="dna")
    assert got.names == changed.names
    assert got.to_dict() == changed.to_dict()


@pytest.mark.parametrize(("start", "stop", "step"), [(0, 4, 1), (1, 8, 2)])
def test_asd_get_pos_range(dna_alphabet, start, stop, step):
    alpha = dna_alphabet
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    asd = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    expect = numpy.array(
        [alpha.to_indices(data[n][start:stop:step]) for n in asd.names],
        dtype=numpy.uint8,
    )
    got = asd.get_pos_range(asd.names, start=start, stop=stop, step=step)
    assert numpy.allclose(got, expect)


@pytest.mark.parametrize("positions", [[0, 1, 3], [0, 3, 2]])
def test_asd_get_positions(dna_alphabet, positions):
    alpha = dna_alphabet
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    asd = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)

    expect = {
        n: dna_alphabet.from_indices(dna_alphabet.to_indices(s)[positions])
        for n, s in data.items()
    }
    expect = numpy.array(
        [alpha.to_indices(expect[n]) for n in asd.names],
        dtype=numpy.uint8,
    )
    got = asd.get_positions(asd.names, positions)
    assert numpy.allclose(got, expect)


@pytest.mark.parametrize("bas_pos", [[-1, 0, 1], [0, 3, 20], [-1, 0, 20]])
def test_asd_get_positions_err(dna_alphabet, bas_pos):
    data = {
        "s1": "ATCTGA",
        "s2": "TCGCCC",
        "s3": "TCGCCC",
    }
    asd = c3_seq_storage.AlignedSeqsData.from_seqs(data=data, alphabet=dna_alphabet)
    with pytest.raises(IndexError):
        _ = asd.get_positions(asd.names, bas_pos)


@pytest.mark.parametrize("k", [1, 2])
@pytest.mark.parametrize(
    "data",
    [["ATCGATCGA", "TAGCTAGC"], ["ATCGATCGA", "NNN"], ["ATCGATCGA", ""], ["", ""]],
)
def test_coll_count_kmers(k, data):
    coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    expect = numpy.array([seq.count_kmers(k=k) for seq in coll.seqs])
    got = coll.count_kmers(k=k)
    assert numpy.allclose(got, expect)


@pytest.mark.parametrize(
    ("mk_cls"),
    [
        c3_alignment.make_aligned_seqs,
        c3_alignment.make_unaligned_seqs,
    ],
)
def test_get_hash(mk_cls, dna_alphabet):
    """SequenceCollection and Alignment constructor functions should convert names
    using label_to_name function if provided"""

    # for data as a dict
    data = {"a": "AGGCCC", "b": "AGAAAA"}
    expect_hashes = {
        n: c3_seq_storage.array_hash64(dna_alphabet.to_indices(s))
        for n, s in data.items()
    }
    storage = mk_cls(data, moltype="dna").storage
    got_hashes = {n: storage.get_hash(n) for n in storage.names}
    assert got_hashes == expect_hashes
    assert storage.get_hash("nonexistent") is None


@pytest.fixture
def mock_storage():
    class MockStorage:
        def __init__(self) -> None:
            # seq1 and 2 are the same
            self.hash_map: dict[str, str] = {"seq1": "a", "seq2": "a", "seq3": "c"}

        def get_hash(self, name: str) -> str | None:
            return self.hash_map.get(name)

    return MockStorage()


@pytest.fixture
def data_three_seq_two_hash():
    common_seq = "ACGT"
    return {"seq1": common_seq, "seq2": "GTCA", "seq3": common_seq}


@pytest.fixture(params=[True, False])
def three_seq_two_hash(request, data_three_seq_two_hash):
    aligned = request.param
    mk = c3_alignment.make_aligned_seqs if aligned else c3_alignment.make_unaligned_seqs
    return mk(data_three_seq_two_hash, moltype="dna")


def test_coll_uses_storage_get_hash(three_seq_two_hash, mock_storage):
    coll = three_seq_two_hash
    original = coll.duplicated_seqs()
    assert len(original) == 1
    assert set(original[0]) == {"seq1", "seq3"}
    # replace the storage with our mock to check the collection
    # method is using the storage get_hash method
    # we have to use the private attribute here
    coll._seqs_data = mock_storage
    got = coll.duplicated_seqs()
    assert len(got) == 1
    # expected value under mock differs from original, so we know
    # the storage method was used
    assert set(got[0]) == {"seq1", "seq2"}


@pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)
def test_non_unique_storage_names(mk_cls):
    seqcoll = mk_cls({"s1": "ACGGT"}, moltype="dna")
    s1 = seqcoll.seqs["s1"]
    s2 = seqcoll.renamed_seqs(lambda x: "s2").seqs["s2"]
    with pytest.raises(ValueError):
        mk_cls([s1, s2], moltype="dna")


def test_toplevel_getattr_invalid():
    import cogent3

    # should fail with attribute error
    with pytest.raises(AttributeError):
        _ = cogent3.non_existent_attribute


def test_toplevel_getattr_valid():
    import cogent3

    submods = {n for n in dir(cogent3) if not n.startswith("_")}
    key = {"util", "phylo", "app", "align", "evolve", "core", "draw"}
    assert len(submods & key) == len(key)


def test_load_unaligned_glob(DATA_DIR):
    seqcoll = load_unaligned_seqs(
        DATA_DIR / "*.fasta", moltype="dna", show_progress=False
    )
    assert isinstance(seqcoll, c3_alignment.SequenceCollection)
    assert len(seqcoll.names) > 1
    assert not seqcoll.has_annotation_db()


def test_load_unaligned_seqs_from_json(tmp_path):
    data = {"a": "ACGT", "b": "TTTT"}
    coll = c3_alignment.make_unaligned_seqs(data, moltype="dna")
    path = tmp_path / "unaligned_from_json.json"
    coll.write(str(path))
    got = load_unaligned_seqs(path)
    assert isinstance(got, c3_alignment.SequenceCollection)
    assert got.to_dict() == data


def test_load_aligned_seqs_from_json(tmp_path):
    data = {"a": "ACGT", "b": "TT-T"}
    aln = c3_alignment.make_aligned_seqs(data, moltype="dna")
    path = tmp_path / "aligned_from_json.json"
    aln.write(str(path))
    got = load_aligned_seqs(path)
    assert isinstance(got, c3_alignment.Alignment)
    assert got.to_dict() == data


def test_load_unaligned_seqs_no_format_raises(tmp_path):
    # path with no suffix and no format_name should be rejected
    path = tmp_path / "noext_unaligned_seqs"
    path.write_text("irrelevant")
    with pytest.raises(ValueError):
        load_unaligned_seqs(path)


class _StorageParserStub:
    accepts_converter = False
    result_is_storage = True

    def __init__(self, storage) -> None:
        self._storage = storage

    def loader(self, *, path, **kwargs):
        return self._storage


def test_load_unaligned_seqs_result_is_storage_branch(monkeypatch, tmp_path):
    mt = c3_moltype.get_moltype("dna")
    storage = c3_seq_storage.SeqsData.from_seqs(
        data={"a": "ACGT"},
        alphabet=mt.most_degen_alphabet(),
    )
    stub = _StorageParserStub(storage)
    monkeypatch.setattr(
        "cogent3._plugin.get_seq_format_parser_plugin",
        lambda **_: stub,
    )
    path = tmp_path / "unaligned_storage.fasta"
    path.write_text("dummy")
    got = load_unaligned_seqs(path, moltype="dna")
    assert isinstance(got, c3_alignment.SequenceCollection)
    assert got.names == ("a",)


def test_load_aligned_seqs_result_is_storage_branch(monkeypatch, tmp_path):
    mt = c3_moltype.get_moltype("dna")
    storage = c3_seq_storage.AlignedSeqsData.from_seqs(
        data={"a": "ACGT", "b": "TT-T"},
        alphabet=mt.most_degen_alphabet(),
    )
    stub = _StorageParserStub(storage)
    monkeypatch.setattr(
        "cogent3._plugin.get_seq_format_parser_plugin",
        lambda **_: stub,
    )
    path = tmp_path / "aligned_storage.fasta"
    path.write_text("dummy")
    got = load_aligned_seqs(path, moltype="dna")
    assert isinstance(got, c3_alignment.Alignment)
    assert got.names == ("a", "b")


class _StoredMetadataMixin:
    """storage reporting the metadata and path set on the instance only

    Stores derived with cls(...) report no metadata, as new storage does.
    """

    __slots__ = ()

    @property
    def metadata(self) -> Mapping[str, Any]:
        return getattr(self, "_md_view", _NO_METADATA)

    @property
    def path(self) -> pathlib.Path | None:
        return getattr(self, "_md_path", None)

    def set_metadata(
        self, metadata: Mapping[str, Any], path: pathlib.Path | None = None
    ) -> None:
        self._md = dict(metadata)
        self._md_view = types.MappingProxyType(self._md)
        self._md_path = path

    def __getstate__(self) -> dict[str, Any]:
        names = {
            name
            for klass in type(self).__mro__
            for name in getattr(klass, "__slots__", ())
        }
        names.discard("_md_view")
        return {name: getattr(self, name) for name in names if hasattr(self, name)}

    def __setstate__(self, state: dict[str, Any]) -> None:
        for name, value in state.items():
            object.__setattr__(self, name, value)
        if "_md" in state:
            self._md_view = types.MappingProxyType(self._md)


class _MetadataSeqsData(_StoredMetadataMixin, c3_seq_storage.SeqsData):
    __slots__ = ("_md", "_md_path", "_md_view")


class _MetadataAlignedSeqsData(_StoredMetadataMixin, c3_seq_storage.AlignedSeqsData):
    __slots__ = ("_md", "_md_path", "_md_view")


_CODON_SEQS = {"a": "ATGAAA", "b": "ATGCCC"}

_makers = pytest.mark.parametrize(
    "mk_cls",
    [c3_alignment.make_unaligned_seqs, c3_alignment.make_aligned_seqs],
)


@pytest.fixture(params=[True, False], ids=["unaligned", "aligned"])
def unaligned(request):
    return request.param


def _make_stored_metadata_coll(unaligned, metadata, path=None, **kwargs):
    klass = _MetadataSeqsData if unaligned else _MetadataAlignedSeqsData
    store = klass.from_seqs(
        data=_CODON_SEQS,
        alphabet=c3_moltype.get_moltype("dna").most_degen_alphabet(),
    )
    store.set_metadata(metadata, path)
    maker = (
        c3_alignment.make_unaligned_seqs
        if unaligned
        else c3_alignment.make_aligned_seqs
    )
    return maker(store, moltype="dna", **kwargs)


def _info_warning_files(record):
    return [w.filename for w in record if "info" in str(w.message)]


def test_metadata_reads_stored_layer(unaligned):
    coll = _make_stored_metadata_coll(unaligned, {"status": "draft"})
    assert coll._metadata is None
    assert coll.metadata["status"] == "draft"
    assert coll.metadata._stored is coll.storage.metadata


@_makers
def test_metadata_not_built_for_views(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna")
    assert coll._metadata is None
    assert coll.take_seqs(["a"])._metadata is None


@_makers
def test_collections_differing_in_metadata_are_equal(mk_cls):
    one = mk_cls(_CODON_SEQS, moltype="dna", metadata={"k": 1})
    two = mk_cls(_CODON_SEQS, moltype="dna", metadata={"k": 2})
    assert one == two


@_makers
def test_view_metadata_edit_leaves_parent(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={"k": 0})
    view = coll.take_seqs(["a"])
    assert view.metadata.to_dict() == {"k": 0}
    view.metadata["k"] = 1
    assert coll.metadata.to_dict() == {"k": 0}


def test_slice_metadata_edit_leaves_parent():
    aln = c3_alignment.make_aligned_seqs(_CODON_SEQS, moltype="dna", metadata={"k": 0})
    sliced = aln[2:5]
    sliced.metadata["k"] = 1
    assert aln.metadata["k"] == 0


@_makers
@pytest.mark.parametrize("method", ["degap", "get_translation", "add_seqs"])
def test_derived_metadata_edit_leaves_parent(mk_cls, method):
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={"k": 0, "p": {"m": 1}})
    args = ({"c": "ATGTTT"},) if method == "add_seqs" else ()
    got = getattr(coll, method)(*args)
    assert got.metadata.to_dict() == {"k": 0, "p": {"m": 1}}
    got.metadata["k"] = 1
    got.metadata["p"]["m"] = 2
    assert coll.metadata.to_dict() == {"k": 0, "p": {"m": 1}}


@_makers
def test_metadata_argument_is_not_changed(mk_cls):
    metadata = {"source": "x.fa", "p": {"m": 1}}
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata=metadata)
    coll.metadata["p"]["m"] = 2
    assert metadata == {"source": "x.fa", "p": {"m": 1}}


def test_metadata_argument_on_other_storage_is_connected(unaligned):
    parent = _make_stored_metadata_coll(unaligned, {"status": "draft"})
    maker = (
        c3_alignment.make_unaligned_seqs
        if unaligned
        else c3_alignment.make_aligned_seqs
    )
    got = maker(_CODON_SEQS, moltype="dna", metadata=parent.metadata)
    assert got.metadata["status"] == "draft"
    assert got.metadata.modified
    got.metadata["status"] = "final"
    assert parent.metadata["status"] == "draft"


@_makers
def test_empty_metadata_argument_builds_nothing(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={})
    assert coll._metadata is None


def test_same_storage_metadata_without_changes_builds_nothing(unaligned):
    coll = _make_stored_metadata_coll(unaligned, {"status": "draft"})
    coll.metadata  # noqa: B018
    assert coll.take_seqs(["a"])._metadata is None


def test_unbound_metadata_argument_is_not_changed():
    unbound = pickle.loads(pickle.dumps(MetaData(local={"k": 1})))
    stored = unbound._stored
    coll = c3_alignment.make_aligned_seqs(_CODON_SEQS, moltype="dna", metadata=unbound)
    assert unbound._stored is stored
    assert coll.metadata.to_dict() == {"k": 1}


@_makers
def test_invalid_metadata_raises_cleanly(mk_cls, monkeypatch):
    import gc
    import sys

    unraisable = []
    monkeypatch.setattr(sys, "unraisablehook", unraisable.append)
    with pytest.raises(TypeError):
        mk_cls(_CODON_SEQS, moltype="dna", metadata={1: 2})
    gc.collect()
    assert unraisable == []


def test_select_translatable_leaves_input_metadata():
    aln = c3_alignment.make_aligned_seqs(_CODON_SEQS, moltype="dna", metadata={"k": 1})
    got = get_app("select_translatable")(aln)
    assert "translation_errors" in got.metadata
    assert aln.metadata.to_dict() == {"k": 1}


@_makers
def test_info_argument_warns_at_caller(mk_cls):
    with pytest.warns(DeprecationWarning, match="info") as record:
        coll = mk_cls(_CODON_SEQS, moltype="dna", info={"k": 1})
    assert _info_warning_files(record) == [__file__]
    assert coll.metadata["k"] == 1


@pytest.mark.parametrize(
    ("cls", "store_cls"),
    [
        (c3_alignment.SequenceCollection, c3_seq_storage.SeqsData),
        (c3_alignment.Alignment, c3_seq_storage.AlignedSeqsData),
    ],
)
def test_constructor_info_argument_warns_at_caller(cls, store_cls):
    mt = c3_moltype.get_moltype("dna")
    store = store_cls.from_seqs(data=_CODON_SEQS, alphabet=mt.most_degen_alphabet())
    with pytest.warns(DeprecationWarning, match="info") as record:
        coll = cls(seqs_data=store, moltype=mt, info={"k": 1})
    assert _info_warning_files(record) == [__file__]
    assert coll.metadata["k"] == 1


@_makers
def test_info_is_deprecated_alias(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={"k": 1})
    with pytest.warns(DeprecationWarning, match="info") as record:
        got = coll.info
    assert _info_warning_files(record) == [__file__]
    assert got is coll.metadata


def test_info_setter_replaces_contents(unaligned):
    coll = _make_stored_metadata_coll(unaligned, {"status": "draft"})
    with pytest.warns(DeprecationWarning, match="info"):
        coll.info = {"k": 2}
    assert isinstance(coll.metadata, MetaData)
    assert coll.metadata.to_dict() == {"k": 2}


def test_legacy_pickle_state_loads(unaligned):
    mt = c3_moltype.get_moltype("dna")
    alphabet = mt.most_degen_alphabet()
    state = {
        "moltype": mt,
        "name_map": {"a": "a", "b": "b"},
        "info": Info({"k": 1}),
        "annotation_db": None,
        "source": "x",
    }
    if unaligned:
        cls = c3_alignment.SequenceCollection
        state["seqs_data"] = c3_seq_storage.SeqsData.from_seqs(
            data=_CODON_SEQS, alphabet=alphabet
        )
        state["is_reversed"] = False
    else:
        cls = c3_alignment.Alignment
        state["seqs_data"] = c3_seq_storage.AlignedSeqsData.from_seqs(
            data=_CODON_SEQS, alphabet=alphabet
        )
        state["slice_record"] = SliceRecord(parent_len=6)
    coll = cls.__new__(cls)
    coll.__setstate__(state)
    assert coll.metadata["k"] == 1
    assert "Refs" not in coll.metadata
    assert coll.source == "x"
    assert coll.to_dict() == _CODON_SEQS


def test_pickle_keeps_stored_and_local_metadata(unaligned):
    coll = _make_stored_metadata_coll(
        unaligned, {"status": "draft", "p": {"m": 1, "x": 2}}
    )
    coll.metadata["p"]["m"] = 3
    got = pickle.loads(pickle.dumps(coll))
    assert got.metadata.to_dict() == {"status": "draft", "p": {"m": 3, "x": 2}}
    assert got.metadata._stored is got.storage.metadata


@_makers
def test_rich_dict_round_trip_keeps_metadata(mk_cls):
    metadata = {"k": 1, "p": {"m": "HKY85"}}
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata=metadata)
    rd = coll.to_rich_dict()
    assert "info" not in rd["init_args"]
    assert rd["init_args"]["metadata"] == metadata
    got = deserialise_object(coll.to_json())
    assert got.metadata.to_dict() == metadata


def test_rich_dict_includes_stored_metadata(unaligned):
    coll = _make_stored_metadata_coll(unaligned, {"status": "draft"})
    rd = coll.to_rich_dict()
    assert rd["init_args"]["metadata"] == {"status": "draft"}
    assert coll._metadata is None


@_makers
def test_rich_dict_legacy_info_key_loads_without_warning(mk_cls):
    rd = json.loads(mk_cls(_CODON_SEQS, moltype="dna").to_json())
    rd["init_args"].pop("metadata", None)
    rd["init_args"]["info"] = {"k": 1}
    with catch_warnings(record=True) as record:
        simplefilter("always")
        got = deserialise_object(rd)
    assert _info_warning_files(record) == []
    assert got.metadata["k"] == 1


_loaders = pytest.mark.parametrize("loader", [load_unaligned_seqs, load_aligned_seqs])


@_loaders
def test_loader_metadata_argument(loader, DATA_DIR):
    metadata = {"k": 1}
    got = loader(DATA_DIR / "brca1.fasta", moltype="dna", metadata=metadata)
    assert got.metadata["k"] == 1
    assert metadata == {"k": 1}


@_loaders
def test_loader_info_argument_warns_at_caller(loader, DATA_DIR):
    with pytest.warns(DeprecationWarning, match="info") as record:
        got = loader(DATA_DIR / "brca1.fasta", moltype="dna", info={"k": 1})
    assert _info_warning_files(record) == [__file__]
    assert got.metadata["k"] == 1


@_loaders
def test_loader_without_info_does_not_warn(loader, DATA_DIR):
    with catch_warnings(record=True) as record:
        simplefilter("always")
        loader(DATA_DIR / "brca1.fasta", moltype="dna")
    assert _info_warning_files(record) == []


def test_load_unaligned_glob_metadata_argument(DATA_DIR):
    got = load_unaligned_seqs(DATA_DIR / "brca1.fa*", moltype="dna", metadata={"k": 1})
    assert got.metadata["k"] == 1


@pytest.fixture
def two_fasta_files(tmp_path):
    (tmp_path / "a.fasta").write_text(">a\nACGT\n")
    (tmp_path / "b.fasta").write_text(">b\nACGG\n")
    return tmp_path / "*.fasta"


def test_load_unaligned_glob_passes_kwargs(two_fasta_files):
    got = load_unaligned_seqs(two_fasta_files, moltype="dna", is_reversed=True)
    assert got._is_reversed
    assert got.to_dict() == {"a": "ACGT", "b": "CCGT"}


def test_load_unaligned_glob_label_to_name_applied_once(two_fasta_files):
    got = load_unaligned_seqs(two_fasta_files, moltype="dna", label_to_name=_add_x)
    assert sorted(got.names) == ["a_x", "b_x"]


def test_load_unaligned_glob_repeated_label_raises(tmp_path):
    (tmp_path / "x.fasta").write_text(">a\nAAAA\n")
    (tmp_path / "y.fasta").write_text(">a\nCCCC\n")
    with pytest.raises(ValueError, match=re.escape("'a' from labels 'a', 'a'")):
        load_unaligned_seqs(tmp_path / "*.fasta", moltype="dna")


def test_load_unaligned_glob_rejects_unknown_kwarg(two_fasta_files):
    with pytest.raises(TypeError, match="no_such_arg"):
        load_unaligned_seqs(two_fasta_files, moltype="dna", no_such_arg=1)


def test_load_seq_metadata_argument(DATA_DIR):
    path = DATA_DIR / "brca1.fasta"
    metadata = {"k": 1}
    with catch_warnings(record=True) as record:
        simplefilter("always")
        got = load_seq(path, moltype="dna", metadata=metadata)
    assert _info_warning_files(record) == []
    assert metadata == {"k": 1}
    assert got.metadata.to_dict() == {"k": 1, "source": str(path)}


def test_load_seq_info_argument_warns_at_caller(DATA_DIR):
    with pytest.warns(DeprecationWarning, match="info") as record:
        got = load_seq(DATA_DIR / "brca1.fasta", moltype="dna", info={"k": 1})
    assert _info_warning_files(record) == [__file__]
    assert got.metadata["k"] == 1


@pytest.mark.parametrize(
    ("mk_cls", "loader"),
    [
        (c3_alignment.make_unaligned_seqs, load_unaligned_seqs),
        (c3_alignment.make_aligned_seqs, load_aligned_seqs),
    ],
)
def test_loader_json_keeps_recorded_source(mk_cls, loader, tmp_path):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    path = tmp_path / "coll.json"
    coll.write(path)
    got = loader(path, moltype="dna")
    assert got.source == "orig.fa"


@_makers
def test_source_absent_is_none(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna")
    assert coll.source is None
    assert "source" not in coll.metadata
    assert "source" not in coll.to_rich_dict()["init_args"]["metadata"]


@_makers
def test_source_is_metadata_source(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source=pathlib.Path("orig.fa"))
    assert coll.source == "orig.fa"
    assert coll.metadata["source"] == "orig.fa"
    coll.metadata["source"] = "other.fa"
    assert coll.source == "other.fa"


@_makers
def test_source_setter(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    coll.source = pathlib.Path("other.fa")
    assert coll.metadata["source"] == "other.fa"
    coll.source = None
    assert "source" not in coll.metadata
    coll.source = None
    assert coll.source is None


@_makers
def test_source_argument_wins_over_metadata_source(mk_cls):
    metadata = MetaData(local={"source": "a.fa"})
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata=metadata, source="b.fa")
    assert coll.source == "b.fa"
    assert metadata["source"] == "a.fa"
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={"source": "a.fa"})
    assert coll.source == "a.fa"


@_makers
def test_source_in_plain_metadata_is_str(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={"source": pathlib.Path("a.fa")})
    assert coll.source == "a.fa"
    assert json.loads(coll.to_json())["init_args"]["metadata"]["source"] == "a.fa"


@pytest.mark.parametrize(
    ("cls", "store_cls"),
    [
        (c3_alignment.SequenceCollection, c3_seq_storage.SeqsData),
        (c3_alignment.Alignment, c3_seq_storage.AlignedSeqsData),
    ],
)
@pytest.mark.filterwarnings("error::pytest.PytestUnraisableExceptionWarning")
def test_constructor_takes_no_source(cls, store_cls):
    mt = c3_moltype.get_moltype("dna")
    store = store_cls.from_seqs(data=_CODON_SEQS, alphabet=mt.most_degen_alphabet())
    with pytest.raises(TypeError):
        cls(seqs_data=store, moltype=mt, source="x.fa")


@_makers
def test_init_kwargs_exclude_source(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    assert "source" not in coll._get_init_kwargs()


@_makers
@pytest.mark.parametrize(
    "derive",
    [
        lambda c: c.degap(),
        lambda c: c.take_seqs(["a"]),
        lambda c: c.rc(),
        lambda c: c.renamed_seqs(str.upper),
        lambda c: c.get_translation(),
    ],
)
def test_derived_collections_keep_source(mk_cls, derive):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    assert derive(coll).source == "orig.fa"


@_makers
@pytest.mark.parametrize("source", [None, "unknown"])
def test_legacy_rich_dict_unknown_source_dropped(mk_cls, source):
    rd = json.loads(mk_cls(_CODON_SEQS, moltype="dna").to_json())
    rd["init_args"]["source"] = source
    got = deserialise_object(rd)
    assert got.source is None
    assert "source" not in got.metadata


@_makers
def test_legacy_rich_dict_source_kept(mk_cls):
    rd = json.loads(mk_cls(_CODON_SEQS, moltype="dna").to_json())
    rd["init_args"]["source"] = "x.fa"
    got = deserialise_object(rd)
    assert got.source == "x.fa"


@pytest.mark.parametrize(("legacy", "expect"), [("x.fa", "x.fa"), ("unknown", None)])
def test_legacy_pickle_state_source(unaligned, legacy, expect):
    coll = _make_stored_metadata_coll(unaligned, {})
    state = coll.__getstate__()
    state["source"] = legacy
    state["info"] = Info({"k": 1})
    state.pop("metadata")
    got = type(coll).__new__(type(coll))
    got.__setstate__(state)
    assert got.source == expect
    assert got.metadata["k"] == 1


def _stored_source_coll(unaligned, tmp_path, stored, source):
    path = tmp_path / "x.c3h5"
    return _make_stored_metadata_coll(unaligned, stored, path=path, source=source)


@pytest.mark.parametrize(
    "as_source",
    [str, lambda p: p.name],
    ids=["absolute", "file_name"],
)
def test_metadata_to_save_exact_copy(unaligned, tmp_path, as_source):
    source = as_source(tmp_path / "x.c3h5")
    coll = _stored_source_coll(
        unaligned, tmp_path, {"source": "orig.fa", "k": 1}, source
    )
    assert coll.metadata_to_save() == {"source": "orig.fa", "k": 1}
    assert coll.to_rich_dict()["init_args"]["metadata"]["source"] == "orig.fa"
    assert coll.source == source


def test_metadata_to_save_relative_source(unaligned, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path.parent)
    source = f"{tmp_path.name}/x.c3h5"
    coll = _stored_source_coll(unaligned, tmp_path, {"source": "orig.fa"}, source)
    assert coll.metadata_to_save()["source"] == "orig.fa"


def test_metadata_to_save_exact_copy_without_recorded_source(unaligned, tmp_path):
    path = tmp_path / "x.c3h5"
    coll = _stored_source_coll(unaligned, tmp_path, {}, str(path))
    assert coll.metadata_to_save()["source"] == str(path)


@pytest.mark.parametrize(
    "derive",
    [
        lambda c: c.take_seqs(["a"]),
        lambda c: c.rc(),
        lambda c: c.to_moltype("rna"),
        lambda c: c.renamed_seqs(str.upper),
    ],
    ids=["take_seqs", "rc", "to_moltype", "renamed_seqs"],
)
def test_metadata_to_save_changed_collection(unaligned, tmp_path, derive):
    path = tmp_path / "x.c3h5"
    coll = _stored_source_coll(unaligned, tmp_path, {"source": "orig.fa"}, str(path))
    assert derive(coll).metadata_to_save()["source"] == str(path)


def test_metadata_to_save_other_source(unaligned, tmp_path):
    coll = _stored_source_coll(
        unaligned, tmp_path, {"source": "orig.fa"}, "https://x.org/x.c3h5"
    )
    assert coll.metadata_to_save()["source"] == "https://x.org/x.c3h5"


def test_metadata_to_save_unresolvable_source(unaligned, tmp_path):
    coll = _stored_source_coll(unaligned, tmp_path, {"source": "orig.fa"}, "a/\0b")
    assert coll.metadata_to_save()["source"] == "a/\0b"


def test_metadata_to_save_non_str_source(unaligned, tmp_path):
    coll = _stored_source_coll(unaligned, tmp_path, {"source": "orig.fa"}, None)
    coll.metadata["source"] = 5
    assert coll.metadata_to_save()["source"] == 5


@_makers
def test_metadata_to_save_builtin_storage(mk_cls):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    assert coll.metadata_to_save() == {"source": "orig.fa"}


_PATH_SOURCE = pathlib.Path("a.fa")


def _builtin_coll(unaligned, metadata=None):
    mt = c3_moltype.get_moltype("dna")
    if unaligned:
        cls, store_cls = c3_alignment.SequenceCollection, c3_seq_storage.SeqsData
    else:
        cls, store_cls = c3_alignment.Alignment, c3_seq_storage.AlignedSeqsData
    store = store_cls.from_seqs(data=_CODON_SEQS, alphabet=mt.most_degen_alphabet())
    return cls(seqs_data=store, moltype=mt, metadata=metadata)


def _path_source_via_maker_metadata(unaligned):
    maker = (
        c3_alignment.make_unaligned_seqs
        if unaligned
        else c3_alignment.make_aligned_seqs
    )
    metadata = MetaData(local={"source": _PATH_SOURCE})
    return maker(_CODON_SEQS, moltype="dna", metadata=metadata)


def _path_source_via_constructor_dict(unaligned):
    return _builtin_coll(unaligned, {"source": _PATH_SOURCE})


def _path_source_via_constructor_metadata(unaligned):
    return _builtin_coll(unaligned, MetaData(local={"source": _PATH_SOURCE}))


def _path_source_via_setitem(unaligned):
    coll = _builtin_coll(unaligned)
    coll.metadata["source"] = _PATH_SOURCE
    return coll


def _path_source_via_update(unaligned):
    coll = _builtin_coll(unaligned)
    coll.metadata.update({"source": _PATH_SOURCE})
    return coll


@pytest.mark.parametrize(
    "make_coll",
    [
        _path_source_via_maker_metadata,
        _path_source_via_constructor_dict,
        _path_source_via_constructor_metadata,
        _path_source_via_setitem,
        _path_source_via_update,
    ],
    ids=[
        "maker_metadata",
        "constructor_dict",
        "constructor_metadata",
        "setitem",
        "update",
    ],
)
def test_path_source_saved_as_str(unaligned, make_coll):
    coll = make_coll(unaligned)
    assert coll.metadata_to_save()["source"] == "a.fa"
    got = deserialise_object(coll.to_json())
    assert got.source == "a.fa"


class _BytesPathLike:
    def __fspath__(self):
        return b"a.fa"


def test_bytes_path_source_saved_as_str(unaligned):
    coll = _builtin_coll(unaligned)
    coll.metadata["source"] = _BytesPathLike()
    assert coll.metadata_to_save()["source"] == "a.fa"


def test_metadata_to_save_exact_copy_path_source(unaligned, tmp_path):
    coll = _stored_source_coll(unaligned, tmp_path, {"source": "orig.fa"}, None)
    coll.metadata["source"] = tmp_path / "x.c3h5"
    assert coll.metadata_to_save()["source"] == "orig.fa"


@_makers
def test_legacy_rich_dict_info_drops_empty_refs(mk_cls):
    rd = json.loads(mk_cls(_CODON_SEQS, moltype="dna").to_json())
    rd["init_args"].pop("metadata")
    rd["init_args"]["info"] = {"Refs": {}, "k": 1}
    got = deserialise_object(rd)
    assert got.metadata.to_dict() == {"k": 1}


@_makers
def test_legacy_rich_dict_info_keeps_refs_values(mk_cls):
    rd = json.loads(mk_cls(_CODON_SEQS, moltype="dna").to_json())
    rd["init_args"].pop("metadata")
    rd["init_args"]["info"] = {"Refs": {"GenBank": ["X1"]}, "k": 1}
    got = deserialise_object(rd)
    assert got.metadata.to_dict() == {"Refs": {"GenBank": ["X1"]}, "k": 1}


def _old_seq_record(name, seq):
    return {
        "name": name,
        "seq": {"init_args": {"seq": seq, "seqid": name, "step": 1}},
        "moltype": "dna",
        "info": None,
        "type": "cogent3.core.sequence.DnaSequence",
    }


def _old_seqcoll():
    return {
        "seqs": {n: _old_seq_record(n, s) for n, s in _CODON_SEQS.items()},
        "moltype": "dna",
        "info": {"Refs": {}, "source": "x.fa", "k": 1},
        "type": "cogent3.core.alignment.SequenceCollection",
        "version": "2025.5.8a9",
    }


def _old_array_alignment():
    data = _old_seqcoll()
    data["seqs"] = {n: {"seq": s} for n, s in _CODON_SEQS.items()}
    data["type"] = "cogent3.core.alignment.ArrayAlignment"
    return data


def _old_alignment():
    data = _old_seqcoll()
    data["seqs"] = {
        n: {
            "seq_init": _old_seq_record(n, s),
            "map_init": {
                "gap_pos": [],
                "cum_gap_lengths": [],
                "termini_unknown": False,
                "parent_length": len(s),
                "type": "cogent3.core.location.IndelMap",
                "version": "2025.5.8a9",
            },
        }
        for n, s in _CODON_SEQS.items()
    }
    data["type"] = "cogent3.core.alignment.Alignment"
    return data


@pytest.mark.parametrize(
    "make_old", [_old_seqcoll, _old_array_alignment, _old_alignment]
)
def test_legacy_deserialisers_normalise_info(make_old):
    data = make_old()
    got = deserialise_object(data)
    assert got.metadata.to_dict() == {"k": 1, "source": "x.fa"}
    assert got.source == "x.fa"
    assert data["info"] == {"Refs": {}, "source": "x.fa", "k": 1}


@pytest.mark.parametrize(
    "make_old", [_old_seqcoll, _old_array_alignment, _old_alignment]
)
def test_legacy_deserialisers_without_info(make_old):
    data = make_old()
    data["info"] = None
    got = deserialise_object(data)
    assert got.metadata.to_dict() == {}
    assert got.source is None


@pytest.mark.parametrize(
    "make_old", [_old_seqcoll, _old_array_alignment, _old_alignment]
)
def test_legacy_deserialisers_leave_input_unchanged(make_old):
    data = make_old()
    expected = copy.deepcopy(data)
    first = deserialise_object(data)
    assert data == expected
    second = deserialise_object(data)
    assert second.to_dict() == first.to_dict()


_NOTHING_TO_DO = {
    "to_moltype": lambda c: c.to_moltype(c.moltype.label),
    "drop_duplicated_seqs": lambda c: c.drop_duplicated_seqs(),
    "trim_stop_codons": lambda c: c.trim_stop_codons(),
}


@_makers
@pytest.mark.parametrize("method", list(_NOTHING_TO_DO))
def test_nothing_to_do_result_has_own_metadata(mk_cls, method):
    coll = mk_cls(_CODON_SEQS, moltype="dna", metadata={"p": {"m": 1}})
    got = _NOTHING_TO_DO[method](coll)
    assert got is not coll
    assert got.metadata.to_dict() == {"p": {"m": 1}}
    got.metadata["p"]["m"] = 2
    got.metadata["new"] = 1
    assert coll.metadata.to_dict() == {"p": {"m": 1}}


def test_omit_gap_pos_no_gap_result_has_own_metadata():
    aln = c3_alignment.make_aligned_seqs(
        {"a": "AB", "b": "BA"}, moltype="bytes", metadata={"p": {"m": 1}}
    )
    got = aln.omit_gap_pos()
    assert got is not aln
    got.metadata["p"]["m"] = 2
    assert aln.metadata.to_dict() == {"p": {"m": 1}}


def test_nothing_to_do_keeps_array_seqs_cache():
    aln = c3_alignment.make_aligned_seqs(_CODON_SEQS, moltype="dna")
    cached = aln.array_seqs
    assert aln.trim_stop_codons()._array_seqs is cached


def test_nothing_to_do_keeps_stored_metadata(unaligned):
    coll = _make_stored_metadata_coll(unaligned, {"status": "draft"})
    got = coll.trim_stop_codons()
    assert got is not coll
    assert got.metadata["status"] == "draft"
    got.metadata["status"] = "final"
    assert coll.metadata["status"] == "draft"


class _InPlaceMetadataSeqsData(_MetadataSeqsData):
    """grows itself in add_seqs and returns itself, as h5seqs stores do"""

    __slots__ = ()

    def add_seqs(self, seqs, **kwargs):
        grown = super().add_seqs(seqs, **kwargs)
        for name in ("_data", "_offset", "_reversed"):
            setattr(self, name, getattr(grown, name))
        return self


_STORED = {"status": "draft", "source": "x.fa"}
_STOP_SEQS = {"a": "ATGAAATAA", "b": "ATGCCCTAG"}


def _make_stop_coll(unaligned, metadata=_STORED):
    klass = _MetadataSeqsData if unaligned else _MetadataAlignedSeqsData
    store = klass.from_seqs(
        data=_STOP_SEQS,
        alphabet=c3_moltype.get_moltype("dna").most_degen_alphabet(),
    )
    store.set_metadata(metadata)
    maker = (
        c3_alignment.make_unaligned_seqs
        if unaligned
        else c3_alignment.make_aligned_seqs
    )
    return maker(store, moltype="dna")


def _scaled_gaps(c, **kw):
    return c.get_translation().apply_scaled_gaps(c.trim_stop_codons().degap(), **kw)


_BOTH_KINDS = {
    "add_seqs": lambda c, **kw: c.add_seqs({"c": "ATGTTTTAA"}, **kw),
    "to_moltype": lambda c, **kw: c.to_moltype("rna", **kw),
    "to_rna": lambda c, **kw: c.to_rna(**kw),
    "to_dna": lambda c, **kw: c.to_dna(**kw),
    "pad_seqs": lambda c, **kw: c.pad_seqs(12, **kw),
    "degap": lambda c, **kw: c.degap(**kw),
    "get_translation": lambda c, **kw: c.get_translation(**kw),
    "trim_stop_codons": lambda c, **kw: c.trim_stop_codons(**kw),
}
_ALIGNED_ONLY = {
    "take_positions": lambda c, **kw: c.take_positions([0, 1, 2], **kw),
    "take_positions_if": lambda c, **kw: c.take_positions_if(lambda col: True, **kw),
    "filtered": lambda c, **kw: c.filtered(lambda seqs: True, **kw),
    "sample": lambda c, **kw: c.sample(n=3, **kw),
    "get_degapped_relative_to": lambda c, **kw: c.get_degapped_relative_to("a", **kw),
    "gapped_by_map": lambda c, **kw: c.gapped_by_map(
        FeatureMap.from_locations(locations=[(0, 3)], parent_length=9), **kw
    ),
    "no_degenerates": lambda c, **kw: c.no_degenerates(**kw),
    "omit_gap_pos": lambda c, **kw: c.omit_gap_pos(**kw),
    "apply_scaled_gaps": _scaled_gaps,
    "deepcopy": lambda c, **kw: c.deepcopy(**kw),
    "with_masked_annotations": lambda c, **kw: c.with_masked_annotations(
        ["gene"], **kw
    ),
}
_REPLACING = [(True, name) for name in _BOTH_KINDS] + [
    (False, name) for name in _BOTH_KINDS | _ALIGNED_ONLY
]


def _replace(name, coll, **kwargs):
    method = _BOTH_KINDS.get(name) or _ALIGNED_ONLY[name]
    return method(coll, **kwargs)


@pytest.mark.parametrize(("unaligned", "name"), _REPLACING)
def test_storage_replacing_keeps_stored_metadata(unaligned, name):
    coll = _make_stop_coll(unaligned)
    got = _replace(name, coll)
    assert got.metadata.to_dict() == _STORED
    assert coll._metadata is None


@pytest.mark.parametrize(("unaligned", "name"), _REPLACING)
def test_storage_replacing_without_metadata(unaligned, name):
    coll = _make_stop_coll(unaligned)
    got = _replace(name, coll, with_metadata=False)
    assert got.metadata.to_dict() == {}
    assert got.source is None
    assert coll.metadata.to_dict() == _STORED


@pytest.mark.parametrize(("unaligned", "name"), _REPLACING)
def test_storage_replacing_carries_local_changes(unaligned, name):
    coll = _make_stop_coll(unaligned)
    coll.metadata["k"] = 1
    del coll.metadata["status"]
    got = _replace(name, coll)
    assert got.metadata.to_dict() == {"source": "x.fa", "k": 1}
    got.metadata["k"] = 2
    got.metadata["status"] = "final"
    assert coll.metadata.to_dict() == {"source": "x.fa", "k": 1}
    dropped = _replace(name, coll, with_metadata=False)
    assert dropped.metadata.to_dict() == {}


@pytest.mark.parametrize(("unaligned", "name"), _REPLACING)
def test_storage_replacing_child_pickles(unaligned, name):
    got = _replace(name, _make_stop_coll(unaligned))
    assert pickle.loads(pickle.dumps(got)).metadata.to_dict() == _STORED


def test_storage_replacing_chained(unaligned):
    coll = _make_stop_coll(unaligned)
    got = coll.trim_stop_codons().to_rna().get_translation()
    assert got.metadata.to_dict() == _STORED


def test_storage_replacing_chained_aligned():
    aln = _make_stop_coll(False)
    got = aln.omit_gap_pos().take_positions([0, 1, 2]).deepcopy()
    assert got.metadata.to_dict() == _STORED


def test_nothing_to_trim_without_metadata(unaligned):
    coll = _make_stored_metadata_coll(unaligned, _STORED)
    got = coll.trim_stop_codons(with_metadata=False)
    assert got is not coll
    assert got.metadata.to_dict() == {}
    assert coll.metadata.to_dict() == _STORED


def test_feature_map_slice_keeps_metadata():
    aln = _make_stop_coll(False)
    got = aln[FeatureMap.from_locations(locations=[(0, 3)], parent_length=9)]
    assert got.metadata.to_dict() == _STORED


@pytest.mark.parametrize("with_metadata", [True, False])
def test_add_seqs_in_place_storage(with_metadata):
    store = _InPlaceMetadataSeqsData.from_seqs(
        data=_STOP_SEQS,
        alphabet=c3_moltype.get_moltype("dna").most_degen_alphabet(),
    )
    store.set_metadata(_STORED)
    coll = c3_alignment.make_unaligned_seqs(store, moltype="dna")
    got = coll.add_seqs({"c": "ATGTTTTAA"}, with_metadata=with_metadata)
    assert got.storage is coll.storage
    assert got.names == ("a", "b", "c")
    expect = _STORED if with_metadata else {}
    assert got.metadata.to_dict() == expect
    assert coll.metadata.to_dict() == _STORED


class _FreshMappingSeqsData(_MetadataSeqsData):
    """returns a new mapping on every metadata access"""

    __slots__ = ()

    @property
    def metadata(self):
        return types.MappingProxyType(dict(getattr(self, "_md", {})))


def test_same_storage_result_not_connected():
    store = _FreshMappingSeqsData.from_seqs(
        data=_STOP_SEQS,
        alphabet=c3_moltype.get_moltype("dna").most_degen_alphabet(),
    )
    store.set_metadata(_STORED)
    coll = c3_alignment.make_unaligned_seqs(store, moltype="dna")
    got = coll.to_moltype("dna")
    assert got._metadata is None
    assert got.metadata_to_save() == _STORED


class _MetadataSavingWriter(FastaWriter):
    @property
    def saves_metadata(self) -> bool:
        return True


class _WriterWithoutSavesMetadata:
    name = "plain"

    def write(self, *, path, seqcoll, **kwargs):
        return path


def _unsaved_metadata_warnings(record):
    return [w for w in record if "metadata" in str(w.message)]


@_loaders
def test_write_warn_unsaved_metadata(loader, DATA_DIR, tmp_path):
    coll = loader(DATA_DIR / "brca1.fasta", moltype="dna")
    with catch_warnings(record=True) as record:
        simplefilter("always")
        coll.write(tmp_path / "out.fasta", warn_unsaved_metadata=True)
    got = _unsaved_metadata_warnings(record)
    assert len(got) == 1
    assert got[0].category is UserWarning
    assert "fasta" in str(got[0].message)
    assert "source" in str(got[0].message)
    assert got[0].filename == __file__


@_loaders
def test_write_unsaved_metadata_silent_by_default(loader, DATA_DIR, tmp_path):
    coll = loader(DATA_DIR / "brca1.fasta", moltype="dna")
    with catch_warnings():
        simplefilter("error")
        coll.write(tmp_path / "out.fasta")


@_loaders
def test_write_json_keeps_metadata_silently(loader, DATA_DIR, tmp_path):
    coll = loader(DATA_DIR / "brca1.fasta", moltype="dna")
    coll.metadata["k"] = {"n": 1}
    out = tmp_path / "out.json"
    with catch_warnings():
        simplefilter("error")
        coll.write(out, warn_unsaved_metadata=True)
    written = json.loads(out.read_text())["init_args"]["metadata"]
    assert written == {"source": str(DATA_DIR / "brca1.fasta"), "k": {"n": 1}}


@_makers
def test_write_empty_metadata_silent(mk_cls, tmp_path):
    coll = mk_cls(_CODON_SEQS, moltype="dna")
    assert coll.metadata_to_save() == {}
    with catch_warnings():
        simplefilter("error")
        coll.write(tmp_path / "out.fasta", warn_unsaved_metadata=True)


@_makers
def test_write_metadata_saving_writer_silent(mk_cls, tmp_path, monkeypatch):
    writer = _MetadataSavingWriter()
    monkeypatch.setattr(
        "cogent3._plugin.get_seq_format_writer_plugin", lambda **kwargs: writer
    )
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    with catch_warnings():
        simplefilter("error")
        coll.write(tmp_path / "out.fasta", warn_unsaved_metadata=True)


@_makers
def test_write_writer_without_saves_metadata_warns(mk_cls, tmp_path, monkeypatch):
    writer = _WriterWithoutSavesMetadata()
    monkeypatch.setattr(
        "cogent3._plugin.get_seq_format_writer_plugin", lambda **kwargs: writer
    )
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    with pytest.warns(UserWarning, match="plain"):
        coll.write(tmp_path / "out.plain", warn_unsaved_metadata=True)


@_makers
def test_write_warn_unsaved_metadata_is_keyword_only(mk_cls, tmp_path):
    coll = mk_cls(_CODON_SEQS, moltype="dna", source="orig.fa")
    with pytest.raises(TypeError):
        coll.write(tmp_path / "out.fasta", "fasta", True)


_REV_DATA = {"t": "A-CTG", "u": "ACGTG"}


@pytest.mark.parametrize("moltype", ["protein", "text"])
def test_reversed_not_nucleic_alignment_reads_reversed(moltype):
    aln = c3_alignment.make_aligned_seqs(_REV_DATA, moltype=moltype)[::-1]
    expect = {"t": "GTC-A", "u": "GTGCA"}
    assert aln.to_dict() == expect
    assert str(aln.seqs["t"]) == "GTC-A"
    assert str(aln.seqs["t"].gapped_seq) == "GTC-A"
    assert str(aln.seqs["t"].seq) == "GTCA"
    assert str(aln.get_gapped_seq("t")) == "GTC-A"
    assert str(aln.get_seq("t")) == "GTCA"
    assert aln.degap().to_dict() == {"t": "GTCA", "u": "GTGCA"}
    assert aln.positions[3] == ["-", "C"]
    assert deserialise_object(aln.to_json()).to_dict() == expect


@pytest.mark.parametrize("moltype", ["protein", "text"])
@pytest.mark.parametrize(
    ("index", "expect"),
    [
        (slice(None, None, -2), {"t": "GCA", "u": "GGA"}),
        ((slice(1, 4), slice(None, None, -1)), {"t": "TC-", "u": "TGC"}),
    ],
)
def test_reversed_not_nucleic_alignment_slices(moltype, index, expect):
    aln = c3_alignment.make_aligned_seqs(_REV_DATA, moltype=moltype)
    for sl in index if isinstance(index, tuple) else (index,):
        aln = aln[sl]
    assert aln.to_dict() == expect
    assert str(aln.seqs["t"]) == expect["t"]


@pytest.mark.parametrize("moltype", ["protein", "text"])
def test_reversed_not_nucleic_aligned_slice(moltype):
    aln = c3_alignment.make_aligned_seqs(_REV_DATA, moltype=moltype)[::-1]
    assert str(aln.seqs["t"][1:4]) == "TC-"


def test_reversed_protein_alignment_protein_letters():
    aln = c3_alignment.make_aligned_seqs(
        {"t": "MK*-WY", "u": "MKLVWY"}, moltype="protein_with_stop"
    )[::-1]
    assert aln.to_dict() == {"t": "YW-*KM", "u": "YWVLKM"}
    assert str(aln.get_seq("t")) == "YW*KM"


@_makers
@pytest.mark.parametrize("moltype", ["protein", "protein_with_stop", "text", "bytes"])
@pytest.mark.parametrize("method", ["rc", "reverse_complement"])
def test_rc_not_nucleic_raises(mk_cls, moltype, method):
    coll = mk_cls(_REV_DATA, moltype=moltype)
    with pytest.raises(c3_moltype.MolTypeError):
        getattr(coll, method)()


def _reversed_alignment_feature(moltype):
    aln = c3_alignment.make_aligned_seqs(
        {"t": "AC-TGA", "u": "ACGTGA"}, moltype=moltype
    )
    aln.add_feature(biotype="gene", name="g", spans=[(1, 4)], on_alignment=True)
    (feature,) = aln[::-1].get_features(name="g")
    return feature


def test_reversed_dna_alignment_feature_slice():
    feature = _reversed_alignment_feature("dna")
    assert feature.get_slice().to_dict() == {"t": "C-T", "u": "CGT"}


def test_reversed_protein_alignment_feature_slice_raises():
    feature = _reversed_alignment_feature("protein")
    with pytest.raises(c3_moltype.MolTypeError):
        feature.get_slice()


def test_reversed_dna_alignment_is_reverse_complement():
    aln = c3_alignment.make_aligned_seqs(_REV_DATA, moltype="dna")[::-1]
    assert aln.to_dict() == {"t": "CAG-T", "u": "CACGT"}
    assert str(aln.seqs["t"]) == "CAG-T"
    assert str(aln.seqs["t"].seq) == "CAGT"
    assert aln.degap().to_dict() == {"t": "CAGT", "u": "CACGT"}


@pytest.mark.parametrize(
    ("seqid", "expect_with_repeat"),
    [(None, "????CCCC????????"), ("no_repeat", "AAAACCCCGGGGTTTT")],
)
def test_strict_shadow_mask_masks_member_without_features(seqid, expect_with_repeat):
    aln = c3_alignment.make_aligned_seqs(
        {"with_repeat": "AAAACCCCGGGGTTTT", "no_repeat": "AAAACCCC--GGTTTT"},
        moltype="dna",
    )
    aln.add_feature(seqid="with_repeat", biotype="repeat", name="r1", spans=[(4, 8)])
    got = aln.with_masked_annotations(
        biotypes=["repeat"], shadow=True, seqid=seqid, strict_masking=True
    )
    assert got.to_dict() == {
        "with_repeat": expect_with_repeat,
        "no_repeat": "????????--??????",
    }
